"""One GPAW script, calc.py, put together from its parts: settings, functional, structure, shared functions, and the part that answers the question.

The functions that write that last part (gpaw.BODY) get the Script itself as their last argument and read from it what they need to know."""

from .. import fermi_surface
from .. import methods as M
from .. import structures as S
from ..grids import coarse
from ..kinds import hollow
from . import (
    gpaw_conduct,
    gpaw_dynamics,
    gpaw_excited,
    gpaw_fixed,
    gpaw_full,
    gpaw_inner,
    gpaw_own,
    gpaw_topology,
    import_lines,
)
from . import gpaw_pieces as pieces

HEAVY = {'Tl', 'Pb', 'Bi', 'Hg', 'Po', 'Au', 'Pt', 'Ir', 'Os', 'Re', 'W', 'Ta', 'Hf', 'Th', 'U'}
# questions that may use symmetries with a shift
SHIFTED = ('scf', 'bands', 'dos', 'relax', 'eos', 'converge')
RESPONSE = ('optics', 'tddft', 'plasmon')
# these write their structures themselves
OWN_CELLS = ('interface', 'magnetic', 'stability', 'facets', 'stm', 'adsorb')

# Functionals that ripples of a thin density leave alone, so that their jobs need no rules (thin.py): exchange without a slope or with a limit to what
# it does. TB09 and GLLB-SC are potentials that GPAW gets in another way
CALM = {
    *('LDA', 'PBE', 'revPBE', 'RPBE', 'PBE0', 'HSE06', 'HSE03', 'EXX', 'TB09', 'GLLBSC'),
    'GGA_X_PBE_SOL+GGA_C_PBE_SOL',
}
# van der Waals functionals that GPAW has no name for: (the one to start from, its exchange, the exchange to put there)
EXCHANGES = {
    'rev-vdW-DF2': ('vdW-DF2', 'GGA_X_RPW86', 'GGA_X_B86_R'),
    'optB86b-vdW': ('vdW-DF', 'GGA_X_PBE_R', 'GGA_X_OPTB86B_VDW'),
}


def datasets(xc, elements):
    """Name of the PAW datasets to use in place of the ones GPAW would look for, or None when those exist."""
    if xc.startswith('LDA_'):
        return 'LDA'
    if xc.startswith('GGA_') or (xc in ('revPBE', 'RPBE') and elements & M.LANTHANIDES):
        return 'PBE'
    if ('vdW' in xc or xc == 'mBEEF') and elements & M.LANTHANIDES:
        return 'PBE'
    return None


class Script:
    """calc.py of one job.

    f: the functional. xc: its name in GPAW. electrons: valence electrons in the cell. nsoc: empty bands that spin-orbit coupling may mix.
    settings: what GPAW gets besides the settings that every job has. nbands: bands that a response uses. converged: empty bands that must be converged
    like the filled ones, as GPAW counts them. plan: what the steps after this one need to know; the function that writes the last part fills it."""

    def __init__(self, job):
        p, s = job['params'], job['structure']
        self.job, self.goal, self.p = job, job['goal'], p
        self.options = dict(p.get('options') or {})
        self.structure = gpaw_topology.centred(s) if self.goal == 'topology' else s
        self.elements = {a[0] for a in s['atoms']}
        self.f = f = M.functional_of(p)
        self.hybrid, self.no_energy = bool(f.get('hybrid')), bool(f.get('no_energy'))
        self.soc = bool(p.get('soc')) and self.goal in ('scf', 'bands', 'dots')
        self.nsoc = 100 if self.elements & HEAVY else 30
        self.spin = bool(p.get('spin'))
        xc = '+'.join(M.custom_check(p.get('xc'))) if p['functional'] == 'libxc' else f['gpaw']
        self.exchange = EXCHANGES.get(xc)
        self.xc = self.exchange[0] if self.exchange else xc
        others = (job.get('extra') or {}).get('references') or {}  # elements that a defect took out or put in
        self.inner = gpaw_inner.chosen({*self.elements, *others}, f)
        known = gpaw_inner.valence(f)
        self.electrons = sum(known.get(a[0], 10) for a in s['atoms'])
        self.settings, self.nbands, self.converged, self.plan = {}, None, None, {}
        self._setups()
        self._mixing()
        # Off by default in GPAW. Its hybrid and response codes apply the rotation without the shift, so they must not see these.
        self.shifted = (
            self.goal in SHIFTED and not self.hybrid and S.shifted_symmetry(S.from_dict(self.structure))
        )
        if self.shifted:
            self.settings['symmetry'] = {'symmorphic': False}
        self._bands()

    # ------------------------------------------------------------ what GPAW is told

    def _setups(self):
        """Hubbard U and datasets with more electrons, for each element."""
        out = {}
        if self.p.get('U') and self.f.get('needs_U'):
            for e, u in self.p['U'].items():
                if e in self.elements:
                    out[e] = f':{M.HUBBARD_L[e]},{float(u):g}'
        for e, name in self.inner.items():
            out[e] = f'{name}{out.get(e, "")}'
        if out:
            self.settings['setups'] = out

    def _mixing(self):
        """The mixing of old and new densities, where GPAW's own does not suit."""
        careful = self.p.get('careful')
        if careful:  # GPAW starts from beta 0.05, weight 50 and stops after 333 steps
            self.settings['mixer'] = {'backend': 'pulay', 'beta': 0.02, 'nmaxold': 5, 'weight': 100}
            self.settings['maxiter'] = 700
        if self.f['id'] == 'TB09' and not self.spin:
            # GPAW's own mixing never settles for silicon at a third of the usual settings. This one does, and takes fewer steps in most crystals;
            # with two spins it is the other way round. Smaller steps: silicon 29 instead of 20, LiF 80 instead of 19; those above never end for LiF
            beta = 0.1 if careful else 0.25
            self.settings['mixer'] = {'backend': 'pulay', 'beta': beta, 'nmaxold': 3, 'weight': 1}

    def _bands(self):
        """How many bands there are, which of them are converged, and how the processes share the work."""
        g, o, atoms, use = self.goal, self.options, len(self.structure['atoms']), self.settings
        over_k = {'domain': 1, 'band': 1}  # the processes share out the k-points and nothing else
        if g == 'optics':
            asked, empty, every = int(o.get('nbands', 0)), max(20, 6 * atoms), o.get('all_bands')
            use['nbands'] = 'nao' if every else asked or -empty
            self.converged = 'all' if every else -max(2, empty // 10)
            self.nbands = asked or self.electrons // 2 + empty
        elif g in RESPONSE:
            self.nbands, spare = gpaw_excited.response_bands(self.structure, o, self.electrons)
            use['nbands'], self.converged = self.nbands + spare, self.nbands
        elif g == 'gw':
            use['nbands'], self.converged = -(int(o.get('nc') or 4) + 8), -4
            use['parallel'] = over_k
        elif g == 'transport':
            use['parallel'] = over_k
        elif g == 'topology':
            use['nbands'], self.converged = -self.nsoc, -6
        elif self.soc and g == 'scf':
            use['nbands'] = -self.nsoc
        if g in RESPONSE and gpaw_full.nonlocal_potential(self.f, self.p):
            use['parallel'] = over_k
            if self.hybrid:  # a few bands for the electron cycle; the empty ones follow
                del use['nbands']
                self.converged = None

    def convergence(self):
        """When the electron cycle may stop."""
        g, p = self.goal, self.p
        limits = {'density': 1e-5 if p['conv'] >= 1e-6 and g != 'magnetic' else 1e-6}
        if g in ('relax', 'eos', 'defect', 'barrier', 'dots'):
            # The error of the forces (eV/A) stays below 100 times this residual of the density: seen at every electron step of twelve solids, from Al
            # to NiO + U
            limits = {'density': min(1e-5, 1e-3 * float(p['fmax']))}
        elif g in ('phonons', 'heat', 'conduct'):
            limits = {'density': 3e-7}
        elif g == 'elastic':
            limits = {'density': 1e-6}
        elif g == 'ribbon':
            # arrangements of the moments differ by a few meV in all; the energy counts per electron
            limits = {'density': 1e-5, 'energy': 1e-6}
        elif g == 'dynamics':  # the learned forces are allowed larger errors than this
            limits = {'density': 1e-3, 'eigenstates': 1e-6, 'forces': 5e-3}
        if M.kinetic(p) and (g == 'facets' or hollow(S.from_dict(self.structure), g)):
            # around molecules and layers the residual of the waves stalls between 1e-8 and 6e-7, that of the density with SCAN at 7e-6
            limits.update(eigenstates=1e-6, density=max(1e-5, limits['density']))
        if self.converged is not None:  # empty bands enter the response
            limits['bands'] = self.converged
        return limits

    def kpts(self):
        if self.hybrid and self.goal == 'dos':
            return coarse(self.p['kpts'])
        if self.goal == 'dynamics':  # the same spacing in the larger cell
            return gpaw_dynamics.grid(self.p, gpaw_dynamics.repeat(self.structure, self.options))
        return self.p['kpts']

    # ------------------------------------------------------------ the parts of the text

    def _title(self):
        return (
            f'"""{self.job["name"]}: {M.goal(self.goal)["name"]} with GPAW and {self.f["name"]}. Written by DFT Studio.\n\n'
            'Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py\n'
            'Text output goes to gpaw.txt (further calculations: gpaw_2.txt, ...), numbers to results.json.\n"""'
        )

    def _settings(self):
        p = self.p
        # a tenth of the electrons, as GPAW does where it can
        empty = round(max(0.5, 0.1 * self.electrons / len(self.structure['atoms'])), 2)
        spelling = '  # the libxc spelling' if '+' in self.xc else ''
        shift = (
            '       # symmorphic: False also uses screw axes and glide planes: fewer k-points, and a grid that fits them'
            if self.shifted
            else ''
        )
        return f"""# ---- settings
XC = '{self.xc}'{spelling}
ECUT = {float(p['ecut']):g}                    # plane-wave cutoff, eV
KPTS = ({', '.join(str(int(x)) for x in self.kpts())})              # k-points along each reciprocal vector
SMEARING = {float(p['smearing']):g}               # Fermi-Dirac width, eV
CONVERGENCE = {self.convergence()!r}
EMPTY = {empty:g}                     # empty bands for each atom, besides four
EXTRA = {self.settings!r}{shift}"""

    def _dispersion(self):
        if not self.f.get('disp'):
            return 'def DISPERSION(calc):\n    return calc                                              # no van der Waals correction in this job'
        method = 'PBEsol' if self.p['functional'].startswith('PBEsol') else 'PBE'
        return f'''def DISPERSION(calc):
    """Adds the {self.f['name']} van der Waals term (package dftd3 / simple-dftd3)."""
    from dftd3.ase import DFTD3
    return DFTD3(method='{method}', damping='{self.f['disp']}').add_calculator(calc)'''

    def _functional(self):
        """What GPAW must be taught about the functional and its datasets before it starts."""
        f, xc, out = self.f, self.xc, []
        if f.get('own'):
            out.append(gpaw_own.preamble(f))
        if self.exchange:
            base, old, new = self.exchange
            out.append(pieces.EXCHANGE.format(base=base, old=old, new=new))
        name = f['datasets'] if f.get('own') else datasets(xc, self.elements)
        if self.soc and xc == 'GLLBSC':
            name = xc  # its potential moves to a calculation with another functional, see gpaw_fixed
        if name:
            out.append(pieces.DATASETS.format(name=name))
        if xc not in CALM:
            out.append(
                '# rules for points with hardly any electrons, where this functional would amplify the errors of interpolation (thin.py)\n'
                'steady(XC)'
            )
        if self.inner:
            out.append(gpaw_inner.script(self.inner))
        return out

    def _atoms(self):
        if self.goal in OWN_CELLS:
            return []
        moved = self.goal == 'topology' and S.inversion_centre(S.from_dict(self.structure)) is not None
        return [
            '# ---- structure: cell vectors in Angstrom, positions as fractions of them\n'
            + (
                '# The atoms are moved together so that the origin is a centre of inversion.\n'
                if moved
                else ''
            )
            + pieces.atoms_text('atoms', self.structure, M.initial_moments(self.structure, self.p))
        ]

    def _tools(self):
        """The functions that every script has, and those for spin-orbit coupling and the Fermi surface."""
        text = pieces.COMMON
        if self.inner:
            text = text.replace('RESULTS = {}', "RESULTS = {'datasets': INNER}")
        if self.spin and self.p.get('unpaired'):  # as many unpaired electrons as the molecule has
            text = text.replace('FermiDirac(SMEARING)', 'FermiDirac(SMEARING, fixmagmom=True)')
        if self.goal in (*RESPONSE, *M.WANNIER) and all(int(k) == 1 for k in self.p['kpts']):
            # with one k-point GPAW keeps real wavefunctions, which its response code silently truncates
            text = text.replace('PW(ECUT)', 'PW(ECUT, force_complex_dtype=True)')
        more = [pieces.FERMI] * self.with_levels + [pieces.SOC] * self.soc
        return text.strip('\n') + ''.join(x.rstrip('\n') for x in more)

    @property
    def with_levels(self):
        """Whether the run keeps the levels next to the Fermi level or the gap, for the pictures in three dimensions."""
        return self.goal in fermi_surface.GOALS and max(self.p['kpts']) > 1

    def ground(self, total, forces=True):
        """The first step of most scripts: the ground state, which counts as one of `total`."""
        energy = 'atoms.get_potential_energy()'
        if self.no_energy:
            energy += '                          # this functional defines no energy; the number only tracks convergence'
        moments = 'save(magnetic_moments=[float(m) for m in calc.get_magnetic_moments()], total_moment=float(calc.get_magnetic_moment()))\n'
        text = pieces.GROUND.format(
            total=total,
            energy=energy,
            forces=', forces=atoms.get_forces().tolist()' if forces and not self.no_energy else '',
            moments=moments if self.spin else '',
        ).strip('\n')
        if self.with_levels:
            text += (
                '\nbands = near_fermi(e, k, fermi_level(calc), nel, 3 - nspin)\n'
                'save(**({"fermi": bands} if bands else {"zone": near_gap(e, k, fermi_level(calc), nel, 3 - nspin)}))'
            )
        return text

    def _end(self):
        if self.goal in M.WANNIER:  # two more programs follow
            return "progress(3, 6, 'Neighbours of every k-point')\n"
        if self.goal == 'conduct':  # heat_flow.py follows
            return "progress(TOTAL - 1, TOTAL, 'Collisions of the vibrations')\n"
        return "save(finished=True, wall_s=time.time() - T0)\nprogress(1, 1, 'Finished')\n"

    def text(self, body):
        """The whole script. body: the function that writes the part which answers the question."""
        f, p = self.f, self.p
        main = body(p, self.structure, self.options, f, self)
        helpers, main = gpaw_fixed.adapt(f, main)
        if self.goal in RESPONSE:
            light, main = gpaw_full.with_light(f, p, main, self.nbands)
            helpers += light
        parts = [self._settings(), self._dispersion(), *self._functional(), *self._atoms(), self._tools()]
        if 'soc_eigenstates' in ''.join([*parts, main]) and gpaw_full.meta_gga(f, p):
            parts.append(pieces.SPHERE)
        if helpers:
            parts.append(helpers)
        rest = '\n\n'.join(x.strip('\n') for x in parts) + f'\n\n\n{main.strip(chr(10))}\n\n{self._end()}'
        also = gpaw_conduct.ALSO if self.goal == 'conduct' else ()
        return f'{self._title()}\n\n{import_lines.lines(rest, also=also)}\n\n{rest}'
