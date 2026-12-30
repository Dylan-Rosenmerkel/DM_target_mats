"""Input files of Quantum ESPRESSO: ordinary ones, with short comments, and the ordered list of programs that read them."""

import math

import numpy as np
from ase.data import atomic_masses, atomic_numbers

from .. import methods as M
from .. import structures as S
from .. import tools
from ..units import BOHR
from ..units import RYDBERG as RY
from . import qe_cell
from .upf import choose_pseudos, hubbard

DISPERSION = {
    'd3bj': ("'dft-d3'", 4),
    'd3zero': ("'dft-d3'", 3),
    'd2': ("'grimme-d2'", None),
    'ts': ("'ts-vdw'", None),
    'mbd': ("'many-body dispersion'", None),
}


def cell_text(cell, atoms, held=()):
    """held: numbers of the atoms that a relaxation leaves where they are."""
    t = 'CELL_PARAMETERS angstrom\n' + ''.join('  ' + ' '.join(f'{v:14.9f}' for v in r) + '\n' for r in cell)
    t += 'ATOMIC_POSITIONS crystal\n' + ''.join(
        f'  {a[0]:4s} '
        + ' '.join(f'{float(v):13.9f}' for v in a[1:4])
        + ('  0 0 0' if i in held else '')
        + '\n'
        for i, a in enumerate(atoms)
    )
    return t


def count_kpoints(s, kpts=None, kcard=None, symmetry=True):
    """How many k-points a step has at least. With more pools than that, Quantum ESPRESSO leaves processes idle."""
    if kcard:
        return int(kcard.split('\n')[1])
    if not symmetry:
        return math.ceil(np.prod(kpts) / 2)
    return tools.ibz(S.from_dict(s), kpts) if S.spglib is not None and len(s['atoms']) < 500 else 1


# calculations whose every step may use real wave functions when the only k-point is Gamma
REAL_GOALS = {'scf', 'relax', 'eos', 'elastic', 'converge', 'phonons', 'adsorb'}


def real_waves(job, kpts=None):
    """Whether real wave functions can be used, which halves the plane waves: Gamma alone, without spin-orbit coupling."""
    p = job['params']
    nq = max((p.get('options') or {}).get('nq') or [1])
    k = [int(v) for v in kpts or p['kpts']]
    return k == [1, 1, 1] and not p.get('soc') and nq == 1 and job['goal'] in REAL_GOALS


def kp_grid(k):
    return 'K_POINTS automatic\n  {} {} {} 0 0 0\n'.format(*[int(x) for x in k])


def kp_list(K):
    return f'K_POINTS crystal\n{len(K)}\n' + ''.join(
        '  ' + ' '.join(f'{v:13.9f}' for v in k) + ' 1.0\n' for k in K
    )


def mixing(p, atoms):
    """How much of the new density goes into the next step. A meta-GGA swings: relaxing silicon with TPSS fails at 0.4 and settles in 16 steps at 0.2."""
    share = 0.2 if M.kinetic(p) else 0.4 if atoms > 12 else 0.7
    return round(0.3 * share, 2) if p.get('careful') else share


def written(v):
    """A value as Fortran reads it."""
    if isinstance(v, bool):
        return '.true.' if v else '.false.'
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        return (
            f'{v:.10g}'.replace('e', 'd')
            if 'e' in f'{v:.10g}'
            else (f'{v:.10g}' if '.' in f'{v:.10g}' else f'{v:.10g}.0')
        )
    return v if str(v).startswith("'") else f"'{v}'"


def namelist(name, d):
    """One of the lists of a Fortran program; an entry that is None is left out."""
    return f'&{name}\n' + ''.join(f'  {k} = {written(v)}\n' for k, v in d.items() if v is not None) + '/\n'


class Deck:
    """The input files and steps of a run; .pw(...) adds one run of pw.x, .tool(...) one of the small programs that read its results.

    p, o, s: parameters, options and crystal of the job. pp: the pseudopotential of every element; missing: elements without one. turn: how the
    crystal is described in shorter vectors, see qe_cell.py."""

    def __init__(self, job):
        p, s = job['params'], job['structure']
        self.job, self.p, self.o, self.s = job, p, p.get('options') or {}, s
        extra = job.get('extra') or {}
        crystals = [s, *(extra[k] for k in ('refA', 'refB', 'bulk_reference') if extra.get(k))]
        self.els = list(dict.fromkeys(a[0] for x in crystals for a in x['atoms']))
        self.soc = bool(p.get('soc'))
        self.spin = bool(p.get('spin')) and not self.soc
        self.pp, self.missing = choose_pseudos(self.els, self.soc, p.get('pseudos'))
        self.dual = 4.0 if all(q['type'] in ('NC', 'SL') for q in self.pp.values()) else 8.0
        self.ecut = float(p['ecut']) / RY
        self.files, self.steps = {}, []
        self.turn = qe_cell.choose(job)

    def nel(self, atoms):
        """Electrons that the program computes for these atoms."""
        valence = sum(self.pp[a[0]]['z_valence'] for a in atoms if a[0] in self.pp)
        return valence - float(self.p.get('charge') or 0)

    def bands(self, extra, crystal=None):
        """How many bands to ask for: the filled ones and `extra` empty ones."""
        crystal = crystal or self.s
        n = self.nel(crystal['atoms'])
        if self.soc:
            return int(n + 2 * extra)
        return int(math.ceil(n / 2) + M.spare_bands(crystal, self.p) + extra)

    def pw(
        self,
        name,
        label,
        calc='scf',
        *,
        s=None,
        kpts=None,
        kcard=None,
        prefix='studio',
        plain=False,
        spin=None,
        **more,
    ):
        """One run of pw.x. s: another crystal than that of the job. kpts: a grid of momenta, or kcard: a list of them. plain: leaves out everything
        that comes on top of a simple functional. more: additions to the lists control, system, electrons and cell."""
        s = s or self.s
        els = [e for e in self.els if any(a[0] == e for a in s['atoms'])]
        grid = [int(v) for v in kpts or self.p['kpts']]
        moves = calc in ('relax', 'vc-relax')
        lists = {
            'CONTROL': self._control(calc, prefix, moves),
            'SYSTEM': self._system(s, els, grid, plain, self.spin if spin is None else spin),
            'ELECTRONS': self._electrons(calc, len(s['atoms']), moves),
        }
        if moves:
            lists['IONS'] = {'ion_dynamics': 'bfgs'}
        if calc == 'vc-relax':
            lists['CELL'] = {'cell_dynamics': 'bfgs', 'press_conv_thr': 0.1}
        for key, add in more.items():
            lists[key.upper()].update(add)
        text = f'! {self.job["name"]}: {label}. Written by DFT Studio.\n'
        text += ''.join(namelist(key, x) for key, x in lists.items())
        self.files[name + '.in'] = text + self._cards(s, els, grid, kcard, plain)
        self.steps.append(
            {
                'name': name,
                'label': label,
                'cmd': ['@qe/pw.x', '-in', name + '.in'],
                'out': name + '.out',
                'mpi': True,
                'pools': count_kpoints(self._drawn(s), grid, kcard, symmetry=not M.kinetic(self.p)),
                'kind': 'pw',
                'nat': len(s['atoms']),
            }
        )

    def _control(self, calc, prefix, moves):
        out = {
            'calculation': calc,
            'prefix': prefix,
            'outdir': './tmp',
            'pseudo_dir': './pseudo',
            'verbosity': 'high',
            'disk_io': 'low',
        }
        if moves:
            out['etot_conv_thr'] = 1e-5
            out['forc_conv_thr'] = float(self.p['fmax']) / (RY / BOHR)
            out['nstep'] = int(self.o.get('max_steps', 60))
        if calc == 'scf':
            out['tprnfor'] = not M.functional_of(self.p).get('no_energy')
        return out

    def _system(self, s, els, grid, plain, spin):
        p = self.p
        out = {
            'ibrav': 0,
            'nat': len(s['atoms']),
            'ntyp': len(els),
            'ecutwfc': round(self.ecut, 4),
            'ecutrho': round(self.ecut * self.dual, 4),
            'occupations': 'smearing',
            'smearing': 'fd' if p['smearing'] <= 0.03 else 'mv',
            'degauss': round(float(p['smearing']) / RY, 8),
        }
        if self.soc:
            out.update(noncolin=True, lspinorb=True)
        if M.kinetic(p) and not plain:
            # With symmetry, version 7.6 returns wrong energies for these functionals: Si -16.8863 Ry instead of -16.9011 with TPSS on 3 x 3 x 3
            # momenta, SiC -20.4574 instead of -20.4740, MgO -152.0649 instead of -152.0908. With PBE both ways agree to all digits.
            out['nosym'] = True
        if spin:
            out.update(self._moments(s, els))
        if p.get('charge'):
            out['tot_charge'] = float(p['charge'])
        if not plain:
            out.update(self._functional(grid))
        return out

    def unpaired(self, s, number):
        """The number of unpaired electrons as pw.x gets it. Where all are, as in a hydrogen atom, rounding makes the polarisation larger than one at some
        points, and there the program leaves out the gradient correction of the correlation. With PBE the atom comes out 0.07 eV too low. A little less than all
        keeps every point: -13.51684 eV at a cutoff of 400 eV, and the built-in engine finds -13.51686."""
        return float(number) - (1e-5 if number >= self.nel(s['atoms']) else 0)

    def _moments(self, s, els):
        """Two directions of the spin, and the moments that the atoms start with."""
        n = self.nel(s['atoms']) / 2
        # The program's own number of bands, 1.2 n, can be too small for a strong magnet
        out = {'nspin': 2, 'nbnd': math.ceil(max(1.2 * n, n + 4)) + M.spare_bands(s, self.p)}
        if self.p.get('unpaired'):
            out['tot_magnetization'] = self.unpaired(s, self.p['unpaired'])
        start = M.starting_moments([a[0] for a in s['atoms']], self.p)
        for i, e in enumerate(els, 1):
            if start.get(e):
                valence = self.pp[e]['z_valence'] if e in self.pp else 1.0
                out[f'starting_magnetization({i})'] = round(min(0.9, start[e] / valence), 3)
        return out

    def _functional(self, grid):
        """All that pw.x must know about the functional beyond the one named in the pseudopotentials."""
        f, out = M.functional_of(self.p), {}
        if f['qe'] == 'libxc':
            out['input_dft'] = M.qe_libxc(M.library_parts(self.p))
        elif f['qe'] != 'pbe':
            out['input_dft'] = f['qe']
        if f.get('disp'):
            out['vdw_corr'], version = DISPERSION[f['disp']]
            if version:
                out['dftd3_version'] = version
                # pw.x adds a small term for triples of atoms unless told otherwise. The other programs leave it out, and ph.x cannot treat it
                out['dftd3_threebody'] = False
        if not f.get('hybrid'):
            return out
        if f.get('own'):
            out['exx_fraction'] = f['definition']['fraction']
        # The exchange couples every k-point to every other one. Sampled at fewer momenta it leaves out most of them: with one momentum the
        # gap of silicon with HSE06 is 2.8 eV instead of 1.3 on 4 x 4 x 4 points, and the pressure is wrong by 45 GPa.
        nq = [int(v) for v in self.o.get('nq') or grid]
        out.update(nqx1=nq[0], nqx2=nq[1], nqx3=nq[2], exxdiv_treatment='gygi-baldereschi')
        out['x_gamma_extrapolation'] = nq != grid and all(v % 2 == 0 for v in grid) and max(nq) > 1
        return out

    def _electrons(self, calc, atoms, moves):
        out = {
            'conv_thr': float(self.p['conv']) * max(1, atoms) * (0.01 if moves else 1),
            'mixing_beta': float(self.o.get('mixing_beta') or mixing(self.p, atoms)),
            'electron_maxstep': 400 if self.p.get('careful') else 200,
        }
        if atoms > 20:
            out['mixing_mode'] = 'local-TF'
        if calc in ('bands', 'nscf'):
            # Four times the bands as work space: converges the highest bands reliably, and in fewer steps than the default of two
            out.update(diago_full_acc=True, conv_thr=1e-9, diago_david_ndim=4)
        return out

    def _drawn(self, s):
        """The crystal as it stands in the file."""
        return s if self.turn is None else qe_cell.crystal(s, self.turn)

    def _cards(self, s, els, grid, kcard, plain):
        """The part below the lists: elements, cell, atoms, momenta, Hubbard terms."""
        t = 'ATOMIC_SPECIES\n'
        for e in els:
            file = self.pp[e]['file'] if e in self.pp else e + '.upf'
            t += f'  {e:3s} {atomic_masses[atomic_numbers[e]]:9.4f}  {file}\n'
        if self.turn is not None:
            t += '! The same crystal in shorter vectors of its lattice, for a smaller box of grid points; Studio turns the results back.\n'
        s = self._drawn(s)
        t += cell_text(s['cell'], s['atoms'], s.get('held') or ())
        if not kcard and real_waves(self.job, grid):
            t += 'K_POINTS gamma\n'  # real wave functions: half the plane waves, about half the time and memory
        else:
            t += kcard or kp_grid(grid)
        held = {} if plain else hubbard(self.p, els, self.pp)
        if held:
            t += 'HUBBARD (ortho-atomic)\n'
            t += ''.join(f'  U {e}-{shell} {U:g}\n' for e, (shell, U) in held.items())
        return t

    def tool(self, exe, name, label, text, mpi=False):
        self.files[name + '.in'] = text
        self.steps.append(
            {
                'name': name,
                'label': label,
                'cmd': [f'@qe/{exe}', '-in', name + '.in'],
                'out': name + '.out',
                'mpi': mpi,
                'kind': 'tool',
            }
        )

    def picture(self, name, plot, label, file=None, prefix='studio'):
        """A step of pp.x that writes one of its three-dimensional quantities to <file>.cube, for drawings and averages."""
        file = file or name
        start = {'prefix': prefix, 'outdir': './tmp', 'plot_num': plot, 'filplot': file + '.dat'}
        end = {'iflag': 3, 'output_format': 6, 'fileout': file + '.cube'}
        self.tool('pp.x', name, label, namelist('INPUTPP', start) + namelist('PLOT', end))

    def dispersion_hessian(self):
        """With D3, ph.x reads the second derivatives of the van der Waals energy from a file that another program writes."""
        if not (M.functional_of(self.p).get('disp') or '').startswith('d3'):
            return
        if len(self.s['atoms']) == 1:
            raise ValueError(
                'With D3 the vibrations need d3hess.x, and the one of Quantum ESPRESSO 7.6 crashes when the cell holds a single atom. '
                'Use PBE+D2, or a cell with two atoms'
            )
        text = namelist('INPUT', {'prefix': 'studio', 'outdir': './tmp'})
        self.tool('d3hess.x', 'd3hess', 'Second derivatives of the van der Waals energy', text)


def bandpath(s, npoints=120, path=None):
    at = S.from_dict(s)
    b = at.cell.bandpath(**S.path_options(at, path), npoints=int(npoints))
    x, X, lab = b.get_linear_kpoint_axis()
    return b.kpts, x, [[float(a), str(l)] for a, l in zip(X, lab)]


def script_step(name, label):
    return {
        'name': name,
        'label': label,
        'cmd': ['@studio', name + '.py'],
        'out': name + '.out',
        'kind': 'script',
    }
