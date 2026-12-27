"""Quantum ESPRESSO: writes the input files of a job, the ordered list of programs to run, and reads the results back.

Input files are ordinary QE inputs with short comments. A job with several geometries (convergence, equation of state, phonons, elastic
constants, interfaces) is a list of pw.x runs in one folder, each with its own prefix."""

import glob
import math
import os
import re
import xml.etree.ElementTree as ET

import numpy as np
from ase.data import atomic_masses, atomic_numbers

from .. import config, fermi_surface, phase_space, states, stm, valleys
from .. import methods as M
from .. import structures as S
from ..files import read_text
from ..grids import reference_grid
from . import qe_adsorb, qe_cell, qe_coupling, qe_facets, qe_response, qe_stm, supercells

WIDTH = 0.05  # eV: Gaussian broadening of densities of states

RY, HA, BOHR = 13.605693123, 27.211386246, 0.529177210903
DISP = {
    'd3bj': ("'dft-d3'", 4),
    'd3zero': ("'dft-d3'", 3),
    'd2': ("'grimme-d2'", None),
    'ts': ("'ts-vdw'", None),
    'mbd': ("'many-body dispersion'", None),
}


# ---------------------------------------------------------------- pseudopotentials
def read_upf_header(path):
    """{element, z_valence, rel (no|scalar|full), type (NC|US|PAW), xc, cutoff hint, number of orbitals} from a UPF 1 or 2 file."""
    with open(path, encoding='utf-8', errors='replace') as f:
        t = f.read(400000)
    h = {}
    m = re.search(r'<PP_HEADER(.*?)(/>|>)', t, re.S)
    if m and '=' in m[1]:
        a = {k: v.strip() for k, v in re.findall(r'(\w+)\s*=\s*"([^"]*)"', m[1])}
        h = {
            'element': a.get('element', '').strip(),
            'z_valence': float(a.get('z_valence', 0).replace('D', 'E')),
            'rel': a.get('relativistic', 'scalar'),
            'type': a.get('pseudo_type', 'NC'),
            'xc': a.get('functional', ''),
            'so': a.get('has_so', 'F').strip().upper()[:1] == 'T' or a.get('has_so', '').lower() == '.true.',
            'nlcc': a.get('core_correction', 'F').upper().strip('.')[:1] == 'T',
            'ecut': float((a.get('wfc_cutoff') or '0').replace('D', 'E')),
            'nwfc': int(a.get('number_of_wfc', 0) or 0),
        }
    else:
        b = re.search(r'<PP_HEADER>(.*?)</PP_HEADER>', t, re.S)
        if not b:
            return None
        L = b[1].strip().splitlines()
        z = next((x.split()[0] for x in L if 'Z valence' in x), '0')
        so = '<PP_ADDINFO>' in t or 'PP_SPIN_ORB' in t
        h = {
            'element': L[1].split()[0],
            'z_valence': float(z.replace('D', 'E')),
            'rel': 'full' if so else 'scalar',
            'type': L[2].split()[0],
            'xc': ' '.join(L[4].split()[:4]) if len(L) > 4 else '',
            'so': so,
            'nlcc': 'T' in L[3].split()[0],
            'ecut': 0.0,
            'nwfc': t.count('<PP_CHI') or 1,
        }
    h['file'], h['path'] = os.path.basename(path), os.path.abspath(path)
    return h if h['element'] in atomic_numbers else None


def atomic_shells(path, spinors=False):
    """The atomic orbitals in a UPF 2 file, in its order: [(energy in Ry, number of functions)]; spinors: counted with spin."""
    with open(path, encoding='utf-8', errors='replace') as f:
        t = f.read()
    j = [float(x) for x in re.findall(r'<PP_RELWFC\.\d+[^>]*?\bjchi\s*=\s*"\s*([\d.]+)', t)]
    out = []
    for i, tag in enumerate(re.findall(r'<PP_CHI\.\d+(.*?)>', t, re.S)):
        a = {k: v.strip() for k, v in re.findall(r'(\w+)\s*=\s*"([^"]*)"', tag)}
        n = 2 * int(a['l']) + 1
        if spinors:
            n = int(2 * j[i] + 1) if j else 2 * n
        out.append((float(a.get('pseudo_energy', '0').replace('D', 'E')), n))
    return out


_PP = {}


def pseudos():
    """Every readable pseudopotential in the search folders: [{element, rel, type, path, ...}]."""
    out = []
    for d in config.pseudo_dirs():
        for p in sorted(glob.glob(os.path.join(d, '*.[uU][pP][fF]'))):
            k = (p, os.path.getmtime(p))
            if k not in _PP:
                try:
                    _PP[k] = read_upf_header(p)
                except (OSError, ValueError, StopIteration, IndexError):
                    _PP[k] = None
            if _PP[k]:
                out.append(_PP[k])
    return out


def choose_pseudos(els, soc, chosen=None):
    """{element: header}, and the list of elements without a usable file. With spin-orbit coupling fully relativistic files are needed.

    All elements come from the first folder that has them all, since files of one set are made to be used together. When there is no such
    folder, each element takes the first file found."""
    allp = pseudos()
    out, missing = {}, []
    usable = [p for p in allp if p['so'] or not soc]
    for d in dict.fromkeys(os.path.dirname(p['path']) for p in usable):
        if {p['element'] for p in usable if os.path.dirname(p['path']) == d} >= set(els):
            allp.sort(key=lambda p, d=d: os.path.dirname(p['path']) != d)
            break
    for e in els:
        c = [p for p in allp if p['element'] == e]
        if chosen and chosen.get(e):
            c = [p for p in c if p['path'] == chosen[e] or p['file'] == chosen[e]]
        if soc:
            c = [p for p in c if p['so']]
        else:
            c = sorted(
                c, key=lambda p: p['so']
            )  # prefer scalar-relativistic files; QE averages fully relativistic ones
        if c:
            out[e] = c[0]
        else:
            missing.append(e)
    return out, missing


def orbitals(path):
    """Names such as '3D' of the states of the free atom in a UPF 2 file."""
    with open(path, encoding='utf-8', errors='replace') as f:
        return {
            x.strip().upper()
            for x in re.findall(r'<PP_CHI\.\d+\s[^>]*?label\s*=\s*"([^"]*)"', f.read(), re.S)
        }


def hubbard(p, els, pp):
    """{element: (shell such as '3d', U in eV)} for the elements els of a run with the parameters p and the files pp, for programs that take the shell
    from the file."""
    if not M.functional_of(p).get('needs_U'):
        return {}
    out = {}
    for e, U in (p.get('U') or {}).items():
        if e in els and float(U):
            shell = f'{M.HUBBARD_N[e]}{M.HUBBARD_L[e]}'
            known = orbitals(pp[e]['path']) if e in pp else ()
            if known and shell.upper() not in known:
                raise ValueError(
                    f'The pseudopotential {pp[e]["file"]} has no {shell} orbital of {e}, which its Hubbard U needs. '
                    'Choose another file under Pseudopotentials, or use GPAW.'
                )
            out[e] = shell, float(U)
    return out


# ---------------------------------------------------------------- input files
def _f(v):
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


def _nl(name, d):
    return f'&{name}\n' + ''.join(f'  {k} = {_f(v)}\n' for k, v in d.items() if v is not None) + '/\n'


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
    from ..tools import ibz

    if kcard:
        return int(kcard.split('\n')[1])
    if not symmetry:
        return math.ceil(np.prod(kpts) / 2)
    return ibz(S.from_dict(s), kpts) if S.spglib is not None and len(s['atoms']) < 500 else 1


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


class Deck:
    """Shared settings of a job; .pw(...) writes one pw.x input."""

    def __init__(self, job):
        p, s = job['params'], job['structure']
        self.job, self.p, self.s = job, p, s
        self.f = M.functional_of(p)
        self.els = list(dict.fromkeys(a[0] for a in s['atoms']))
        x = job.get('extra', {})
        for k in ('refA', 'refB', 'bulk_reference'):
            if x.get(k):
                self.els = list(dict.fromkeys(self.els + [a[0] for a in x[k]['atoms']]))
        self.soc = bool(p.get('soc'))
        self.spin = bool(p.get('spin')) and not self.soc
        self.pp, self.missing = choose_pseudos(self.els, self.soc, p.get('pseudos'))
        self.dual = 4.0 if all(q['type'] in ('NC', 'SL') for q in self.pp.values()) else 8.0
        self.ecut = float(p['ecut']) / RY
        self.files, self.steps = {}, []
        self.turn = qe_cell.choose(job)

    def nel(self, atoms):
        return sum(self.pp[a[0]]['z_valence'] for a in atoms if a[0] in self.pp) - float(
            self.p.get('charge') or 0
        )

    def pw(
        self,
        name,
        label,
        calc='scf',
        s=None,
        kpts=None,
        kcard=None,
        system=None,
        control=None,
        electrons=None,
        ions=None,
        cellnl=None,
        prefix='studio',
        plain=False,
        spin=None,
    ):
        p, f = self.p, self.f
        s = s or self.s
        els = [e for e in self.els if any(a[0] == e for a in s['atoms'])]
        soc, spin_ = self.soc, self.spin if spin is None else spin
        conv = float(p['conv'])
        C = {
            'calculation': calc,
            'prefix': prefix,
            'outdir': './tmp',
            'pseudo_dir': './pseudo',
            'verbosity': 'high',
            'disk_io': 'low',
            'etot_conv_thr': None,
            'forc_conv_thr': None,
        }
        if calc in ('relax', 'vc-relax'):
            C.update(
                forc_conv_thr=float(p['fmax']) / (RY / BOHR),
                etot_conv_thr=1e-5,
                nstep=int((p.get('options') or {}).get('max_steps', 60)),
            )
        if calc == 'scf':
            C.update(tprnfor=not f.get('no_energy'))
        C.update(control or {})
        Y = {
            'ibrav': 0,
            'nat': len(s['atoms']),
            'ntyp': len(els),
            'ecutwfc': round(self.ecut, 4),
            'ecutrho': round(self.ecut * self.dual, 4),
        }
        Y.update(
            occupations='smearing',
            smearing='fd' if p['smearing'] <= 0.03 else 'mv',
            degauss=round(float(p['smearing']) / RY, 8),
        )
        if soc:
            Y.update(noncolin=True, lspinorb=True)
        if M.kinetic(p) and not plain:
            # With symmetry, version 7.6 returns wrong energies for these functionals: Si -16.8863 Ry instead of -16.9011 with TPSS on 3 x 3 x 3
            # momenta, SiC -20.4574 instead of -20.4740, MgO -152.0649 instead of -152.0908. With PBE both ways agree to all digits.
            Y['nosym'] = True
        if spin_:
            n = (
                self.nel(s['atoms']) / 2
            )  # the program's own number, 1.2 n, can be too small for a strong magnet
            Y.update(nspin=2, nbnd=math.ceil(max(1.2 * n, n + 4)) + M.spare_bands(s, p))
            start = M.starting_moments([a[0] for a in s['atoms']], p)
            if p.get('unpaired'):
                Y['tot_magnetization'] = float(p['unpaired'])
            zv = {e: self.pp[e]['z_valence'] if e in self.pp else 1.0 for e in els}
            for i, e in enumerate(els, 1):
                m = start.get(e)
                if m:
                    Y[f'starting_magnetization({i})'] = round(min(0.9, m / zv[e]), 3)
        if p.get('charge'):
            Y['tot_charge'] = float(p['charge'])
        if not plain:
            if f['qe'] == 'libxc':
                Y['input_dft'] = M.qe_libxc(M.library_parts(p))
            elif f['qe'] not in ('pbe',):
                Y['input_dft'] = f['qe']
            if f.get('disp'):
                w, v = DISP[f['disp']]
                Y['vdw_corr'] = w
                if v:
                    Y['dftd3_version'] = v
                    # pw.x adds a small term for triples of atoms unless told otherwise. The other programs leave it out, and ph.x cannot treat it
                    Y['dftd3_threebody'] = False
            if f.get('own') and f.get('hybrid'):
                Y['exx_fraction'] = f['definition']['fraction']
            if f.get('hybrid'):
                # The exchange couples every k-point to every other one. Sampled at fewer momenta it leaves out most of them: with one momentum the
                # gap of silicon with HSE06 is 2.8 eV instead of 1.3 on 4 x 4 x 4 points, and the pressure is wrong by 45 GPa.
                k = [int(v) for v in kpts or p['kpts']]
                nq = [int(v) for v in (p.get('options') or {}).get('nq') or k]
                Y.update(
                    nqx1=nq[0],
                    nqx2=nq[1],
                    nqx3=nq[2],
                    exxdiv_treatment='gygi-baldereschi',
                    x_gamma_extrapolation=nq != k and all(v % 2 == 0 for v in k) and max(nq) > 1,
                )
        Y.update(system or {})
        E = {
            'conv_thr': conv * max(1, len(s['atoms'])) * (0.01 if calc in ('relax', 'vc-relax') else 1),
            'mixing_beta': float((p.get('options') or {}).get('mixing_beta') or mixing(p, len(s['atoms']))),
            'electron_maxstep': 400 if p.get('careful') else 200,
        }
        if len(s['atoms']) > 20:
            E['mixing_mode'] = 'local-TF'
        if calc in ('bands', 'nscf'):
            # four times the bands as work space: converges the highest bands reliably, and in fewer steps than the default of two
            E.update(diago_full_acc=True, conv_thr=1e-9, diago_david_ndim=4)
        E.update(electrons or {})
        t = (
            f'! {self.job["name"]}: {label}. Written by DFT Studio.\n'
            + _nl('CONTROL', C)
            + _nl('SYSTEM', Y)
            + _nl('ELECTRONS', E)
        )
        if calc in ('relax', 'vc-relax'):
            t += _nl('IONS', dict(ion_dynamics='bfgs', **(ions or {})))
        if calc == 'vc-relax':
            t += _nl('CELL', dict(cell_dynamics='bfgs', press_conv_thr=0.1, **(cellnl or {})))
        t += 'ATOMIC_SPECIES\n' + ''.join(
            f'  {e:3s} {atomic_masses[atomic_numbers[e]]:9.4f}  {self.pp[e]["file"] if e in self.pp else e + ".upf"}\n'
            for e in els
        )
        k = [int(v) for v in kpts or p['kpts']]
        if self.turn is not None:
            t += '! The same crystal in shorter vectors of its lattice, for a smaller box of grid points; Studio turns the results back.\n'
            s = qe_cell.crystal(s, self.turn)
        t += cell_text(s['cell'], s['atoms'], s.get('held') or ())
        if not kcard and real_waves(self.job, k):
            t += 'K_POINTS gamma\n'  # real wave functions: half the plane waves, about half the time and memory
        else:
            t += kcard or kp_grid(k)
        held = {} if plain else hubbard(p, els, self.pp)
        if held:
            t += 'HUBBARD (ortho-atomic)\n' + ''.join(
                f'  U {e}-{shell} {U:g}\n' for e, (shell, U) in held.items()
            )
        self.files[name + '.in'] = t
        self.steps.append(
            {
                'name': name,
                'label': label,
                'cmd': ['@qe/pw.x', '-in', name + '.in'],
                'out': name + '.out',
                'mpi': True,
                'pools': count_kpoints(s, k, kcard, symmetry=not M.kinetic(p)),
                'kind': 'pw',
                'nat': len(s['atoms']),
            }
        )

    def dispersion_hessian(self):
        """With D3, ph.x reads the second derivatives of the van der Waals energy from a file that another program writes."""
        if (M.functional_of(self.job['params']).get('disp') or '').startswith('d3'):
            if len(self.job['structure']['atoms']) == 1:
                raise ValueError(
                    'With D3 the vibrations need d3hess.x, and the one of Quantum ESPRESSO 7.6 crashes when the cell holds a single atom. '
                    'Use PBE+D2, or a cell with two atoms'
                )
            text = _nl('INPUT', {'prefix': 'studio', 'outdir': './tmp'})
            self.tool('d3hess.x', 'd3hess', 'Second derivatives of the van der Waals energy', text)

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


def cloud(name, plot, prefix='studio'):
    """Input of pp.x for one of its three-dimensional quantities, written to name.cube."""
    return _nl(
        'INPUTPP', {'prefix': prefix, 'outdir': './tmp', 'plot_num': plot, 'filplot': name + '.dat'}
    ) + _nl('PLOT', {'iflag': 3, 'output_format': 6, 'fileout': name + '.cube'})


def _scaled(s, x):
    return {'cell': (np.array(s['cell']) * x).tolist(), 'atoms': s['atoms']}


def bandpath(s, npoints=120, path=None):
    at = S.from_dict(s)
    b = at.cell.bandpath(**S.path_options(at, path), npoints=int(npoints))
    x, X, lab = b.get_linear_kpoint_axis()
    return b.kpts, x, [[float(a), str(l)] for a, l in zip(X, lab)]


def build(job):
    D = Deck(job)
    g, p, s = job['goal'], job['params'], job['structure']
    o = p.get('options') or {}
    meta = {}
    x = job.get('extra', {})
    nel = D.nel(s['atoms'])

    def nb(extra, crystal=s):
        n = D.nel(crystal['atoms'])
        return int(n + 2 * extra if D.soc else math.ceil(n / 2) + M.spare_bands(crystal, p) + extra)

    if g == 'scf':
        D.pw('scf', 'Self-consistent ground state', system={'nbnd': nb(8)})
        if o.get('density', True):
            D.tool('pp.x', 'n', 'Electron density', cloud('n', 0))
            if not D.soc:
                D.tool('pp.x', 'elf', 'Electron localisation', cloud('elf', 8))
                if p.get('spin'):
                    D.tool('pp.x', 'spin', 'Spin density', cloud('spin', 6))
    elif g == 'relax':
        D.pw(
            'relax',
            'Relaxation',
            'vc-relax' if p.get('relax_cell') else 'relax',
            # empty space has no size of its own; checks.validate() lets only flat layers through
            cellnl={'cell_dofree': '2Dxy' if S.layer_height(S.from_dict(s)) else None}
            if p.get('relax_cell')
            else None,
        )
        if p.get('relax_cell'):
            meta['fresh'] = (
                True  # QE itself repeats an SCF with the final cell's plane waves at the end of vc-relax
            )
    elif g == 'bands':
        K, xx, ticks = bandpath(s, o.get('npoints', 120), o.get('path'))
        meta.update(x=xx.tolist(), ticks=ticks, kpts=np.asarray(K).tolist())
        D.pw('scf', 'Self-consistent ground state', system={'nbnd': nb(4)})
        D.pw(
            'bands',
            'Bands along the path',
            'bands',
            kcard=kp_list(K if D.turn is None else qe_cell.momenta(K, D.turn)),
            system={'nbnd': nb(int(o.get('empty', 12)))},
        )
        if o.get('projections'):
            D.tool(
                'projwfc.x',
                'proj',
                'Which atoms each band sits on',
                _nl('PROJWFC', {'prefix': 'studio', 'outdir': './tmp', 'lsym': False, 'filproj': 'studio'}),
                mpi=True,
            )
    elif g == 'dos':
        D.pw('scf', 'Self-consistent ground state', kpts=[max(1, int(math.ceil(k * 0.6))) for k in p['kpts']])
        D.pw(
            'nscf',
            'Dense k-points',
            'nscf',
            system={
                'nbnd': nb(M.empty_bands(s, float(o.get('emax') or 10))),
                'occupations': 'tetrahedra_opt',
                'smearing': None,
                'degauss': None,
            },
        )
        meta['projected'] = all(q['nwfc'] > 0 for q in D.pp.values())
        if meta['projected']:
            D.tool(
                'projwfc.x',
                'proj',
                'Projecting the states onto atoms',
                _nl(
                    'PROJWFC',
                    {
                        'prefix': 'studio',
                        'outdir': './tmp',
                        'filpdos': 'studio',
                        'filproj': 'studio',
                        'DeltaE': 0.02,
                    },
                ),
                mpi=True,
            )
        else:  # some files carry no atomic orbitals: total density of states only
            D.tool(
                'dos.x',
                'dos',
                'Counting the states',
                _nl('DOS', {'prefix': 'studio', 'outdir': './tmp', 'fildos': 'studio.dos', 'DeltaE': 0.02}),
            )
    elif g == 'converge':
        ec = o.get('ecuts') or [round(p['ecut'] * r / 25) * 25 for r in (0.6, 0.8, 1.0, 1.2, 1.4)]
        k0 = [int(v) for v in p['kpts']]
        ks = o.get('kgrids') or sorted(
            {tuple(max(1, round(v * r)) if v > 1 else 1 for v in k0) for r in (0.5, 0.75, 1.0, 1.25, 1.5)}
        )
        meta.update(ecuts=[float(v) for v in ec], kgrids=[list(map(int, v)) for v in ks])
        for i, v in enumerate(ec):
            D.ecut = v / RY
            D.pw(f'ecut{i}', f'Cutoff {v:g} eV', prefix=f'e{i}', system={'nbnd': nb(4)})
        D.ecut = p['ecut'] / RY
        for i, v in enumerate(ks):
            D.pw(
                f'kpts{i}',
                'k-points ' + ' x '.join(map(str, v)),
                kpts=v,
                prefix=f'k{i}',
                system={'nbnd': nb(4)},
            )
    elif g == 'eos':
        r = float(o.get('range', 0.04))
        xs = np.linspace(1 - r, 1 + r, int(o.get('npoints', 7)))
        meta['scales'] = xs.tolist()
        for i, v in enumerate(xs):
            D.pw(f'vol{i}', f'Lattice scaled by {v:.3f}', s=_scaled(s, v), prefix=f'v{i}')
    elif g == 'elastic':
        from .gpaw import _axes_cubic, _cubic, patterns

        cub = _cubic(s) and _axes_cubic(S.from_dict(s))
        pat = patterns(S.from_dict(s), cub)
        d = float(o.get('strain', 0.006))
        meta.update(patterns=pat, delta=d, cubic=bool(cub))
        for j in pat:
            for sg in (1, -1):
                e = np.zeros((3, 3))
                a, b = S.VOIGT[j]
                e[a, b] += sg * d / 2
                e[b, a] += sg * d / 2
                D.pw(
                    f'strain{j}{"p" if sg > 0 else "m"}',
                    f'Strain {["xx", "yy", "zz", "yz", "xz", "xy"][j]} {sg * d:+.3f}',
                    'relax' if len(s['atoms']) > 1 else 'scf',
                    s={'cell': (np.array(s['cell']) @ (np.eye(3) + e)).tolist(), 'atoms': s['atoms']},
                    prefix=f's{j}{"p" if sg > 0 else "m"}',
                    control=dict(tstress=True, **({'forc_conv_thr': 1e-4} if len(s['atoms']) > 1 else {})),
                )
    elif g == 'phonons':
        n, by = [int(v) for v in (o.get('supercell') or [2, 2, 2])], float(o.get('displacement', 0.02))
        cell, moves = supercells.displaced(s, n, by)
        meta.update(supercell=n, ndisp=len(moves), displacement=by)
        for i, move in enumerate(moves):
            D.pw(
                f'disp{i}',
                f'Displacement {i + 1} of {len(moves)} ({len(cell["atoms"])} atoms)',
                s=supercells.moved(cell, move),
                kpts=[max(1, math.ceil(k / v)) for k, v in zip(p['kpts'], n)],
                prefix=f'd{i}',
                electrons={'conv_thr': 1e-10 * len(cell['atoms'])},
            )
    elif g in ('slab', 'interface'):
        refs = (
            [('bulk', x['bulk_reference'], 'Bulk reference')]
            if g == 'slab'
            else [
                ('bulk_a', x['refA'], f'Bulk {x["nameA"]}'),
                ('bulk_b', x['refB'], f'Bulk {x["nameB"]} (strained to match)'),
            ]
        )
        for n, r, lab in refs:
            D.pw(
                n,
                lab,
                s=r,
                kpts=reference_grid(job, r['cell']),
                prefix=n,
                system={'nbnd': nb(4, r)},
            )
            D.tool('pp.x', n + '_v', f'Average potential of {lab}', cloud(n, 11, n))
        info = x.get('info') or {}
        control, system = {}, {}
        if g == 'slab' and not info.get('even', True):
            control, system = stm.dipole({'slab': s, 'room': s['cell'][2][2] - info['thickness']})
        D.pw(
            'cell',
            'Slab' if g == 'slab' else 'Interface cell',
            'relax' if o.get('relax') else 'scf',
            prefix='cell',
            control=control,
            system={'nbnd': nb(8), **system},
        )
        D.tool('pp.x', 'cell_v', 'Average potential', cloud('cell', 11, 'cell'))
        meta.update({k: x[k] for k in ('info', 'period', 'nameA', 'nameB') if k in x})
    elif g == 'facets':
        meta.update(qe_facets.build(D, job, nb, cloud))
    elif g == 'stm':
        meta.update(qe_stm.build(D, job, nb, cloud))
    elif g == 'adsorb':
        meta.update(qe_adsorb.build(D, job, nb, cloud))
    elif g in M.WANNIER:
        if not D.missing:  # the numbers of bands and orbitals follow from the electrons of every element
            path = bandpath(s, o.get('npoints', 100), o.get('path'))
            meta.update(qe_response.build_wannier(D, job, nel, path))
    elif g == 'dfpt':
        meta.update(qe_response.build_dfpt(D, job, nel))
    elif g == 'tddft':
        meta.update(qe_response.build_tddft(D, job, nel))
    elif g == 'tc':
        meta.update(qe_coupling.build(D, job))
    else:
        raise ValueError(f'Quantum ESPRESSO does not support the goal {g} in Studio')
    if D.turn is not None:
        meta['turn'] = D.turn.tolist()
    meta.update(
        nel=nel,
        soc=D.soc,
        spin=D.spin,
        missing=D.missing,
        pseudos={e: q['path'] for e, q in D.pp.items()},
        pseudo_info={
            e: {k: q[k] for k in ('file', 'z_valence', 'rel', 'type', 'xc', 'so')} for e, q in D.pp.items()
        },
    )
    return {'files': D.files, 'steps': D.steps, 'meta': meta, 'missing': D.missing}


# ---------------------------------------------------------------- reading results
def read_xml(path):
    """Energies (eV), eigenvalues e[spin, k, band], k-points (Cartesian 2pi/alat and fractional), forces (eV/A), stress (eV/A^3), Fermi level, cell (A)."""
    r = ET.parse(path).getroot()
    o = r.find('output')

    def vec(t):
        return np.array(t.split(), float)

    st = o.find('atomic_structure')
    cell = np.array([vec(st.find('cell/' + a).text) for a in ('a1', 'a2', 'a3')]) * BOHR
    alat = float(st.get('alat')) * BOHR
    pos = np.array([vec(a.text) for a in st.find('atomic_positions')]) * BOHR
    sy = [re.sub(r'\d+$', '', a.get('name')) for a in st.find('atomic_positions')]
    b = o.find('band_structure')
    lsda = b.find('lsda').text.strip() == 'true'
    ks = b.findall('ks_energies')
    K = np.array([vec(k.find('k_point').text) for k in ks])
    w = np.array([float(k.find('k_point').get('weight')) for k in ks])
    E = np.array([vec(k.find('eigenvalues').text) for k in ks]) * HA
    ef = b.find('fermi_energy')
    ef = float(ef.text) * HA if ef is not None else None
    if ef is None and b.find('highestOccupiedLevel') is not None:
        ef = float(b.find('highestOccupiedLevel').text) * HA
    two = b.find('two_fermi_energies')  # one for each spin direction, when the total moment is fixed
    if two is not None:
        two = vec(two.text) * HA
        ef = float(two.max())
    if lsda:
        n = E.shape[1] // 2
        E = np.stack([E[:, :n], E[:, n:]])
    else:
        E = E[None]
    out = {
        'cell': cell,
        'positions': pos,
        'symbols': sy,
        'e': E,
        'weights': w,
        'kfrac': K / alat @ cell.T,
        'fermi': ef,
        'fermi_by_spin': two,
        'energy': float(o.find('total_energy/etot').text) * HA,
        'nel': float(b.find('nelec').text),
        'lsda': lsda,
        'noncolin': b.find('noncolin').text.strip() == 'true',
    }
    magnet = o.find('magnetization/do_magnetization')
    out['turns'] = turns(o, magnetic=out['noncolin'] and magnet is not None and magnet.text.strip() == 'true')
    f = o.find('forces')
    s = o.find('stress')
    if f is not None:
        out['forces'] = vec(f.text).reshape(-1, 3) * HA / BOHR
    if s is not None:
        out['stress'] = vec(s.text).reshape(3, 3) * HA / BOHR**3
    m = o.find('magnetization/total')
    if m is not None:
        out['moment'] = float(m.text)
    return out


def turns(o, magnetic):
    """Matrices M by which the program left out k-points: bands at k and at k @ M (fractional) are the same. magnetic: moments in any
    direction, so that k and -k may differ."""
    out = []
    for q in o.findall('symmetries/symmetry')[: int(o.findtext('symmetries/nsym') or 0)]:
        turn = np.rint(np.array(q.findtext('rotation').split(), float)).astype(int).reshape(3, 3)
        back = q.find('info').get('time_reversal') == 'true'  # turns the moments round as well
        out += [-turn if back else turn] if magnetic else [turn, -turn]
    return np.unique(np.array(out or [np.eye(3, dtype=int)]), axis=0)


def shares(folder, x, symbols):
    """{element and orbital: its part of every state, [spin, k, band]} from the projections, or None without them."""
    out = {}
    for s, name in enumerate(('up', 'down')[: len(x['e'])]):
        text = read_text(os.path.join(folder, f'studio.projwfc_{name}'))
        if not text:
            return None
        size = re.search(r'(?m)^ +\d+ +(\d+) +(\d+)\n +[FT] +[FT] *\n', text)
        if tuple(int(v) for v in size.groups()) != x['e'].shape[1:]:
            return None
        # one line names an orbital: number, atom, element, shell, and n l m, or n l j m for spinors; its part of every state follows
        blocks = re.split(r'(?m)^(.*[A-Za-z].*)\n', text[size.end() :])[1:]
        for head, block in zip(blocks[::2], blocks[1::2]):
            q = head.split()
            name = f'{symbols[int(q[1]) - 1]} {"spdf"[int(q[-3 if x["noncolin"] else -2])]}'
            part = np.array(block.split(), float).reshape(*x['e'].shape[1:], 3)[..., 2]
            out.setdefault(name, np.zeros(x['e'].shape))[s] += part
    return out


def curve_of(E, ref, total, parts):
    short = np.vectorize(lambda v: float(f'{v:.5g}'))
    return {
        'e': np.round(E - ref, 4).tolist(),
        'total': [short(y).tolist() for y in total],
        'parts': {name: short(y).tolist() for name, y in parts.items()},
    }


def counted(folder, job, x, ref):
    """The density of states from the energies and orbitals of all bands, by counting. None if the k-points do not fill the grid."""
    s, p = job['structure'], job['params']
    o, projected = p.get('options') or {}, job['meta'].get('projected')
    owned = shares(folder, x, [a[0] for a in s['atoms']]) if projected else {}
    if owned is None:
        return None

    def whole(y):
        return phase_space.unfold(s['cell'], s['atoms'], x['kfrac'], y, p['kpts'], turns=x['turns'])

    spins = [whole(e) for e in x['e']]
    if any(e is None for e in spins):
        return None
    each = 1 if x['noncolin'] or x['lsda'] else 2  # electrons in one state
    # above the lowest point of the last band, some states would be missing
    high = min(ref + float(o.get('emax') or 10), x['e'][..., -1].min())
    width = float(o.get('width') or WIDTH)
    found = [
        states.density(e, {k: whole(v[i]) for k, v in owned.items()}, x['e'].min() - 1, high, width)
        for i, e in enumerate(spins)
    ]
    parts = {k: each * sum(f[2][k] for f in found) for k in owned}
    return curve_of(found[0][0], ref, [each * f[1] for f in found], parts)


def sampled(folder, job, x, ref):
    """The density of states as projwfc.x or dos.x wrote it, for runs without the projections of every state. The programs evaluate it at
    single energies, so that levels narrower than the step come out too high or too low."""
    total = os.path.join(folder, 'studio.pdos_tot' if job['meta'].get('projected') else 'studio.dos')
    if not os.path.exists(total):
        return None
    d, n, parts = np.loadtxt(total), len(x['e']), {}
    for p in glob.glob(os.path.join(folder, 'studio.pdos_atm#*')):
        q = re.search(r'atm#(\d+)\((\w+)\)_wfc#\d+\((\w)', p)
        name = f'{q[2]} {q[3].lower()}'
        parts[name] = parts.get(name, 0) + np.loadtxt(p)[:, 1 : 1 + n].sum(1)
    o = job['params'].get('options') or {}
    step, width = float(np.diff(d[:, 0]).mean()), float(o.get('width') or WIDTH)
    here = d[:, 0] <= min(ref + float(o.get('emax') or 10), x['e'][..., -1].min())
    return curve_of(
        d[here, 0],
        ref,
        [smooth(d[:, 1 + i], step, width)[here] for i in range(n)],
        {k: smooth(v, step, width)[here] for k, v in parts.items()},
    )


def edges(x, nel=None):
    """Band edges in the same format as the GPAW script."""
    e, k, per = x['e'], x['kfrac'], 1 if x['noncolin'] or x['lsda'] else 2
    nel = nel or x['nel']
    ef = x['fermi']
    if e.shape[0] == 1 and abs(nel / per - round(nel / per)) < 1e-3:
        n = int(round(nel / per))
        if e.shape[2] <= n:
            return {'metal': None, 'gap': None, 'vbm': float(e[:, :, n - 1].max()), 'fermi': ef}
        v, c = e[:, :, :n], e[:, :, n:]
    else:
        level = ef if x.get('fermi_by_spin') is None else x['fermi_by_spin'][:, None, None]
        n = (e < level).sum(2)
        if (n != n[:, :1]).any():
            return {'metal': True, 'gap': 0.0, 'fermi': ef}
        v, c = np.where(e < level, e, -np.inf), np.where(e >= level, e, np.inf)
    iv, ic = np.unravel_index(np.argmax(v), v.shape), np.unravel_index(np.argmin(c), c.shape)
    return {
        'metal': bool(c[ic] - v[iv] < 1e-3),
        'gap': float(c[ic] - v[iv]),
        'direct_gap': float((c.min(2).min(0) - v.max(2).max(0)).min()),
        'vbm': float(v[iv]),
        'cbm': float(c[ic]),
        'k_vbm': np.round(k[iv[1]], 5).tolist(),
        'k_cbm': np.round(k[ic[1]], 5).tolist(),
        'direct': bool(np.allclose(k[iv[1]], k[ic[1]], atol=1e-4)),
        'fermi': ef,
    }


def cube_profile(path):
    """Planar average along z of a cube file in eV: z (A), V(z). pp.x plot 11 is the local electrostatic energy of an electron in Ry."""
    with open(path, encoding='utf-8') as f:
        f.readline()
        f.readline()
        n = int(f.readline().split()[0])
        g = [f.readline().split() for _ in range(3)]
        for _ in range(abs(n)):
            f.readline()
        d = np.array(f.read().split(), float)
    N = [int(a[0]) for a in g]
    dz = float(np.linalg.norm([float(v) for v in g[2][1:]])) * BOHR
    v = d.reshape(N).mean((0, 1)) * RY
    return np.arange(N[2]) * dz, v


def last_forces(text, n):
    """The forces on the n atoms at the last geometry in an output of pw.x, eV/A, or None. The parts of which every force consists follow in lines of the
    same shape, so only the first n lines count."""
    if 'Forces acting on atoms' not in text:
        return None
    rows = re.findall(
        r'atom\s+\d+ type\s+\d+\s+force =\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)',
        text.rsplit('Forces acting on atoms', 1)[1],
    )[:n]
    return np.array(rows, float) * RY / BOHR if len(rows) == n else None


def relax_frames(text, cell0, symbols):
    """Geometry, energy, largest force and pressure of every step of a relax/vc-relax output."""
    F = []
    cell = np.array(cell0, float)
    pos = None
    blk = re.split(r'(?=\n!\s+total energy)', text)
    first = re.search(r'site n\.\s+atom\s+positions \(cryst\. coord\.\)\n(.*?)\n\s*\n', text, re.S)
    if first:
        pos = [
            [float(v) for v in l.split('(')[-1].split(')')[0].split()]
            for l in first[1].splitlines()
            if 'tau(' in l
        ]
    for b in blk[1:]:
        # hybrids: an energy for each round of the exchange, the last one is that of all of them together
        e = float(re.findall(r'!\s+total energy\s+=\s+(-?[\d.]+)', b)[-1]) * RY
        fr = re.findall(r'atom\s+\d+ type\s+\d+\s+force =\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)', b)
        fr = fr[: len(symbols)]
        fm = max(np.linalg.norm(np.array(v, float)) for v in fr) * RY / BOHR if fr else None
        pr = re.search(r'P=\s*(-?[\d.]+)', b)
        F.append(
            {
                'cell': cell.tolist(),
                'pos': pos,
                'e': e,
                'fmax': fm,
                **({'pressure_GPa': float(pr[1]) / 10} if pr else {}),
            }
        )
        c = re.search(
            r'CELL_PARAMETERS \(?(\w+)(?:=\s*([\d.]+))?\)?\n((?:\s*-?[\d.]+\s+-?[\d.]+\s+-?[\d.]+\n){3})', b
        )
        if c:
            u = {'angstrom': 1.0, 'bohr': BOHR, 'alat': float(c[2] or 1) * BOHR}[c[1]]
            cell = np.array(c[3].split(), float).reshape(3, 3) * u
        a = re.search(r'ATOMIC_POSITIONS \(?crystal\)?\n((?:\s*\w+\s+-?[\d.]+.*\n)+)', b)
        if a:
            pos = [[float(v) for v in l.split()[1:4]] for l in a[1].splitlines() if l.strip()][: len(symbols)]
    return F, cell.tolist(), pos


def rested(text):
    """Whether the search for the resting places of the atoms got there; None before its end, and for runs that moved none."""
    if 'bfgs converged' in text:
        return True
    return False if 'JOB DONE' in text and 'BFGS Geometry Optimization' in text else None


def relaxation(job, text):
    """The relaxation part of results.json from an output that may still be growing; None before the first step is complete."""
    s, turn = job['structure'], (job.get('meta') or {}).get('turn')
    F = relax_frames(text, (qe_cell.crystal(s, turn) if turn else s)['cell'], [a[0] for a in s['atoms']])[0]
    if turn:
        F = [qe_cell.frame(f, turn) for f in F]
    F = [f for f in F if f['fmax'] is not None and f['pos']]
    if not F:
        return None
    return {
        'symbols': [a[0] for a in job['structure']['atoms']],
        'frames': F,
        'target': job['params']['fmax'],
        'cell': bool(job['params'].get('relax_cell')),
    }


def _xml(folder, prefix, turn=None):
    """What pw.x stored, in the cell of the job. turn: meta['turn'] of a job that was computed in a compact cell."""
    for p in (
        os.path.join(folder, 'tmp', prefix + '.save', 'data-file-schema.xml'),
        os.path.join(folder, 'xml', prefix + '.xml'),
        os.path.join(folder, 'tmp', prefix + '.xml'),
    ):
        if os.path.exists(p):
            try:
                x = read_xml(p)
                return qe_cell.result(x, turn) if turn else x
            except (ET.ParseError, AttributeError, KeyError):
                continue
    return None


def exchange_grid(folder):
    """The momenta at which the exact exchange was sampled, as pw.x printed them, or None."""
    for path in sorted(glob.glob(os.path.join(folder, '*.out'))):
        found = re.search(r'EXX: q-point mesh:\s+(\d+)\s+(\d+)\s+(\d+)', read_text(path))
        if found:
            return [int(n) for n in found.groups()]
    return None


def smooth(y, step, width):
    """A curve on an even grid, convolved with a Gaussian of standard deviation `width`."""
    n = int(np.ceil(5 * width / step))
    g = np.exp(-0.5 * (np.arange(-n, n + 1) * step / width) ** 2)
    return np.convolve(y, g / g.sum(), mode='same')


def keep_density(folder, structure, turn=None):
    """density.npz for charges.py from the cube files of pp.x and the pseudopotentials: valence density, spin density, electron localisation, free atoms."""
    path = lambda n: os.path.join(folder, n)  # noqa: E731
    if not os.path.exists(path('n.cube')):
        return
    out = {'n': cube(path('n.cube')) / BOHR**3}
    if os.path.exists(path('elf.cube')):
        out['elf'] = cube(path('elf.cube'))
    if os.path.exists(path('spin.cube')):
        out['spin'] = cube(path('spin.cube')) / BOHR**3
    for e in dict.fromkeys(a[0] for a in structure['atoms']):
        for f in glob.glob(path('pseudo/*')) + glob.glob(path('*.[uU][pP][fF]')):
            if re.match(rf'{e}[^a-z]', os.path.basename(f)):
                r, n = free_atom(f)
                out['r_' + e], out['n_' + e] = r * BOHR, n / BOHR**3
    if turn:
        out.update({k: qe_cell.field(out[k], turn) for k in ('n', 'elf', 'spin') if k in out})
        if 'elf' in out:  # the steep function swings a little between the points of the coarser grid
            out['elf'] = np.clip(out['elf'], 0, 1)
    np.savez_compressed(path('density.npz'), **{k: np.asarray(v, 'f4') for k, v in out.items()})
    for f in glob.glob(path('*.cube')) + [path(n + '.dat') for n in ('n', 'elf', 'spin')]:
        if os.path.exists(f):
            os.remove(f)


def cube(path):
    """The numbers of a cube file on its grid."""
    with open(path, encoding='utf-8') as f:
        f.readline()
        f.readline()
        atoms = abs(int(f.readline().split()[0]))
        shape = [int(f.readline().split()[0]) for _ in range(3)]
        for _ in range(atoms):
            f.readline()
        return np.array(f.read().split(), np.float32).reshape(shape)


def free_atom(path):
    """Valence density n(r) of the free atom in a UPF file, in atomic units: (r, n)."""
    text = read_text(path)
    r, n = (
        np.array(re.search(rf'<{tag}(?:\s[^>]*)?>([^<]*)</{tag}>', text, re.S)[1].split(), float)
        for tag in ('PP_R', 'PP_RHOATOM')
    )
    k = min(len(r), len(n))
    r, n = r[:k], n[:k]
    use = r > 1e-3
    return r[use], n[use] / (4 * np.pi * r[use] ** 2)


def collect(folder, job):
    """Everything readable so far, in the common results format."""
    R = _collect(folder, job)
    if not R.get('gap') and job['goal'] != 'converge':  # the first step of each goal
        turn = (job.get('meta') or {}).get('turn')
        x = next(filter(None, (_xml(folder, name, turn) for name in ('studio', 'v0', 's0p', 'd0'))), None)
        metal = x and edges(x)['metal']
        if metal is not None:
            R['metal'] = metal
    if (
        M.functional_of(job['params']).get('hybrid') and job['goal'] != 'converge'
    ):  # there every step has its own grid
        grid = exchange_grid(folder)
        if grid:
            R['exchange_grid'] = grid
    return R


def _collect(folder, job):
    g = job['goal']
    m = job.get('meta', {})
    R = {}
    s = job['structure']
    sy = [a[0] for a in s['atoms']]

    if g == 'facets':
        return qe_facets.collect(folder, job)
    if g == 'stm':
        return qe_stm.collect(folder, job)
    if g == 'adsorb':
        return qe_adsorb.collect(folder, job)
    if g in (*M.WANNIER, 'dfpt', 'tddft'):
        return getattr(qe_response, 'collect_' + ('wannier' if g in M.WANNIER else g))(folder, job)
    if g == 'tc':
        return qe_coupling.collect(folder, job)

    def rd(n):
        return read_text(os.path.join(folder, n))

    turn = m.get('turn')
    if g in ('scf', 'bands', 'dos'):
        x = _xml(folder, 'studio', turn)
        t = rd('scf.out')
        e = re.findall(r'!\s+total energy\s+=\s+(-?[\d.]+)', t)
        if e:
            R['energy_eV'] = float(e[-1]) * RY
        fr = last_forces(t, len(sy))
        if fr is not None:
            R['forces'] = fr.tolist()
        if x:
            R['nelectrons'] = x['nel']
            if x.get('moment') is not None:
                R['total_moment'] = x['moment']
            if g == 'scf':
                keep_density(folder, job['structure'], turn)
                R['gap'] = edges(x)
                R['nk_ibz'] = len(x['kfrac'])
        if g in ('scf', 'dos') and x and x['fermi'] is not None and not (x['noncolin'] and x.get('moment')):
            per = 1 if x['noncolin'] or x['lsda'] else 2
            ef = x['fermi'] if x['fermi_by_spin'] is None else x['fermi_by_spin']
            if edges(x).get('metal'):
                R['fermi'] = fermi_surface.keep(
                    x['kfrac'], x['e'], ef, job['params']['kpts'], per, x['nel'], x['turns']
                )
            if not R.get('fermi'):
                filled = valleys.count(x['e'], x['nel'], ef, per)
                R['zone'] = valleys.keep(x['kfrac'], x['e'], filled, job['params']['kpts'], per, x['turns'])
        if g == 'bands' and x and len(x['kfrac']) == len(m['x']):
            per = 1 if x['noncolin'] or x['lsda'] else 2
            R['gap_path'] = edges(x)
            R['bands_soc' if m['soc'] else 'bands'] = {
                'x': m['x'],
                'ticks': m['ticks'],
                'e': x['e'].tolist(),
                'kpts': m['kpts'],
                'electrons_per_band': per,
            }
        if g == 'dos' and x:
            R['gap'] = edges(x)
            ref = (
                R['gap']['vbm']
                if not R['gap'].get('metal') and R['gap'].get('vbm') is not None
                else x['fermi']
            )
            found = counted(folder, job, x, ref) or sampled(folder, job, x, ref)
            if found:
                # zero: top of the filled bands, or the Fermi level of a metal
                R['dos'] = {
                    **found,
                    'how': 'orbitals',
                    'ref': float(ref),
                }  # projwfc.x: orthonormal atomic orbitals
    elif g == 'relax':
        t = rd('relax.out')
        if t:
            q = relaxation(job, t)
            if q:
                R.update(relax=q, energy_eV=q['frames'][-1]['e'])
            if 'bfgs converged' in t or 'End of BFGS' in t:
                R['converged'] = 'bfgs converged' in t
            x = _xml(folder, 'studio', turn)
            if x and 'JOB DONE' in t:
                R['gap'] = edges(x)
    elif g == 'converge':
        c = {'ecut': [], 'kpts': []}
        for tag, key, vals in (('ecut', 'ecut', m['ecuts']), ('kpts', 'kpts', m['kgrids'])):
            for i, v in enumerate(vals):
                x = _xml(folder, tag[0] + str(i))
                if x and 'JOB DONE' in rd(f'{tag}{i}.out'):
                    c[key].append([v, x['energy'] / len(sy), edges(x)['gap'], len(x['kfrac'])])
        R['converge'] = c
    elif g == 'eos':
        V, E = [], []
        for i, v in enumerate(m['scales']):
            e = re.findall(r'!\s+total energy\s+=\s+(-?[\d.]+)', rd(f'vol{i}.out'))
            if e:
                E.append(float(e[-1]) * RY)
                V.append(abs(np.linalg.det(np.array(s['cell']))) * v**3)
        R['eos'] = {'V': V, 'E': E}
        if len(V) == len(m['scales']):
            from ase.eos import EquationOfState

            v0, e0, b0 = EquationOfState(V, E, eos='birchmurnaghan').fit()
            from ase.geometry import cell_to_cellpar

            r = (v0 / abs(np.linalg.det(np.array(s['cell'])))) ** (1 / 3)
            R['eos'].update(
                V0=float(v0),
                E0=float(e0),
                B_GPa=float(b0 * 160.21766),
                scale=float(r),
                cellpar=(cell_to_cellpar(np.array(s['cell'])) * [r, r, r, 1, 1, 1]).tolist(),
                inside=bool(min(V) < v0 < max(V)),
                natoms=len(sy),
            )
            R['energy_eV'] = float(e0)
    elif g == 'elastic':
        stress = {}
        for j in m['patterns']:
            for sg, c in (('+', 'p'), ('-', 'm')):
                t = rd(f'strain{j}{c}.out')
                b = re.findall(r'total\s+stress.*?P=.*?\n((?:\s*-?[\d.]+.*\n){3})', t)
                if b and 'JOB DONE' in t:
                    a = -np.array([l.split()[3:6] for l in b[-1].strip().splitlines()], float) / 10
                    stress[f'{j}{sg}'] = [
                        a[0, 0],
                        a[1, 1],
                        a[2, 2],
                        a[1, 2],
                        a[0, 2],
                        a[0, 1],
                    ]  # QE prints minus the stress, in kbar
        R['elastic_raw'] = {
            'patterns': m['patterns'],
            'delta': m['delta'],
            'cubic': m['cubic'],
            'stress': stress,
        }
        ends = [rested(rd(f'strain{j}{c}.out')) for j in m['patterns'] for c in 'pm']
        if None not in ends and len(sy) > 1:
            R['relaxed'] = all(ends)
    elif g == 'phonons':
        F = []
        for i in range(m['ndisp']):
            x = _xml(folder, f'd{i}')
            if x is None or 'forces' not in x or 'JOB DONE' not in rd(f'disp{i}.out'):
                break
            F.append(x['forces'] - x['forces'].mean(0))
        R['phonon_forces'] = {'done': len(F), 'total': m['ndisp']}
        if len(F) == m['ndisp']:
            supercells.force_constants(folder, s, m['supercell'], m['displacement'], F)
            R.update(phonons_ready=True, supercell=m['supercell'])
    elif g in ('slab', 'interface'):

        def ref(n):
            x, c = _xml(folder, n), os.path.join(folder, n + '.cube')
            if x is None or not os.path.exists(c):
                return None
            e = edges(x)
            v = float(cube_profile(c)[1].mean())
            return dict(
                e,
                energy=x['energy'],
                v_mean=v,
                vbm_rel=(e.get('vbm') if e.get('vbm') is not None else e['fermi']) - v,
                cbm_rel=(e.get('cbm') if e.get('cbm') is not None else e['fermi']) - v,
            )

        for n in ['bulk'] if g == 'slab' else ['bulk_a', 'bulk_b']:
            r = ref(n)
            if r:
                R[n] = r
        x, c = _xml(folder, 'cell'), os.path.join(folder, 'cell.cube')
        if x is not None and os.path.exists(c):
            z, v = cube_profile(c)
            i = m.get('info') or {}
            H = x['cell'][2, 2]
            R.update(
                energy_eV=x['energy'],
                gap=edges(x),
                symbols=x['symbols'],
                positions=x['positions'].tolist(),
                profile={
                    'z': z.tolist(),
                    'v': v.tolist(),
                    'atoms_z': (x['positions'][:, 2] % H).tolist(),
                    **(
                        {'period': m['period'], 'even': i.get('even', True)}
                        if g == 'slab'
                        else {k: i[k] for k in ('periodA', 'periodB', 'zA', 'zB')}
                    ),
                },
            )
            if 'forces' in x:
                R['forces'] = x['forces'].tolist()
            if rested(rd('cell.out')) is not None:
                R['relaxed'] = rested(rd('cell.out'))
    return R
