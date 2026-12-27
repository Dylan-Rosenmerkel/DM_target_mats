"""GPAW: writes one readable, self-contained Python script per job. The script needs GPAW and ASE only (phonopy for phonons) and can be
copied to any machine. What the interface previews is exactly what runs."""

import os
import re

from .. import fermi_surface, own_calculations, stm
from .. import methods as M
from .. import structures as S
from ..files import read_json
from ..grids import reference_grid
from ..kinds import character, hollow
from . import (
    gpaw_adsorb,
    gpaw_barrier,
    gpaw_charges,
    gpaw_conduct,
    gpaw_dots,
    gpaw_dynamics,
    gpaw_excited,
    gpaw_facets,
    gpaw_fixed,
    gpaw_full,
    gpaw_gw,
    gpaw_heat,
    gpaw_inner,
    gpaw_magnetic,
    gpaw_migdal,
    gpaw_own,
    gpaw_plasmon,
    gpaw_ribbon,
    gpaw_stability,
    gpaw_stm,
    gpaw_topology,
    gpaw_transport,
    wannier,
)

HEAVY = {'Tl', 'Pb', 'Bi', 'Hg', 'Po', 'Au', 'Pt', 'Ir', 'Os', 'Re', 'W', 'Ta', 'Hf', 'Th', 'U'}


def _number(v):
    """Up to 12 decimals: GPAW loses the symmetries of a hexagonal cell that is written with 8."""
    head, tail = f'{float(v) + 0.0:.12f}'.split('.')
    return f'{head}.{tail.rstrip("0") or "0"}'


def _lit(rows, ind='         '):
    return '[' + (',\n' + ind).join('[' + ', '.join(_number(v) for v in r) + ']' for r in rows) + ']'


def _atoms(name, s, moments=None):
    """Lines that build the structure. moments: one for each atom, or {element: moment}."""
    sy = [a[0] for a in s['atoms']]
    runs = []
    for e in sy:  # ['Si', 'Si', 'O'] -> ['Si'] * 2 + ['O']
        if runs and runs[-1][0] == e:
            runs[-1][1] += 1
        else:
            runs.append([e, 1])
    t = ' + '.join(f"['{e}'] * {n}" if n > 1 else f"['{e}']" for e, n in runs)
    out = f'{name} = Atoms({t}, pbc=True,\n    cell={_lit(s["cell"])},\n    scaled_positions={_lit([a[1:4] for a in s["atoms"]])})\n'
    if moments:
        each = [moments.get(e, 0.0) for e in sy] if isinstance(moments, dict) else moments
        out += f'{name}.set_initial_magnetic_moments([{", ".join(f"{m:g}" for m in each)}])   # starting guess (Bohr magnetons)\n'
    return out


# The header has three parts. The built-in engine takes the first and the last from here (builtin_moves.py)
KEEP = '''
T0 = time.time()
RESULTS = {}


def save(**kw):
    """Add entries to results.json (what the interface reads)."""
    RESULTS.update(kw)
    if world.rank == 0:
        with open('results.tmp', 'w') as f:
            json.dump(RESULTS, f)
        os.replace('results.tmp', 'results.json')


def progress(done, total, label):
    if world.rank == 0:
        with open('progress.tmp', 'w') as f:
            json.dump({'done': done, 'total': total, 'label': label, 'time': time.time()}, f)
        os.replace('progress.tmp', 'progress.json')
        print(f'[{time.time() - T0:7.0f} s] {done}/{total} {label}', flush=True)
'''
CALCULATOR = '''

LOGS = []


def calculator(**kw):
    """A GPAW calculator with the settings above; keyword arguments override them. Each writes its own text file."""
    LOGS.append(f'gpaw_{len(LOGS) + 1}.txt' if LOGS else 'gpaw.txt')
    p = dict(mode=PW(ECUT), xc=XC, kpts={'size': KPTS, 'gamma': True}, occupations=FermiDirac(SMEARING), convergence=dict(CONVERGENCE), txt=LOGS[-1])
    p.update(EXTRA)
    p.update(kw)
    return GPAW(**p)


def attach(at, **kw):
    """Give `at` a calculator and return the plain GPAW object."""
    if 'nbands' not in EXTRA:                                # by itself GPAW stops at the orbitals bound in its atoms. In Ca, Sr, Ba and
        kw.setdefault('nbands', -4 - int(EMPTY * len(at)))   # solid noble gases all of those are filled: no metal, and no gap to see
    calc = calculator(**kw)
    at.calc = DISPERSION(calc)
    return calc
'''
LEVELS = '''

def eigenvalues(calc):
    """Band energies e[spin, k, band] (eV) and the k-points (fractions of the reciprocal vectors)."""
    k = calc.get_ibz_k_points()
    e = [[calc.get_eigenvalues(kpt=i, spin=s) for i in range(len(k))] for s in range(calc.get_number_of_spins())]
    n = min(len(x) for r in e for x in r)
    return np.array([[x[:n] for x in r] for r in e]), np.array(k)


def fermi_level(calc):
    """The Fermi level (eV); one for each spin direction when the total moment is fixed."""
    try:
        return calc.get_fermi_level()
    except ValueError:
        return calc.get_fermi_levels()


def edges(e, k, nel, ef, per_band):
    """Band edges. per_band: electrons a band can hold (2, or 1 for one spin channel or with spin-orbit).
    Without spin polarisation bands are counted, so overlapping bands give a negative gap. With it, states below the Fermi level are."""
    ef = np.atleast_1d(ef)[:, None, None]
    if e.shape[0] == 1 and abs(nel / per_band - round(nel / per_band)) < 1e-3:
        n = int(round(nel / per_band))
        v, c = e[:, :, :n], e[:, :, n:]
    else:
        count = (e < ef).sum(axis=2)
        if (count != count[:, :1]).any():
            return {'metal': True, 'gap': 0.0, 'fermi': float(ef.max())}
        v = np.where(e < ef, e, -np.inf)
        c = np.where(e >= ef, e, np.inf)
    iv = np.unravel_index(np.argmax(v), v.shape)
    ic = np.unravel_index(np.argmin(c), c.shape)
    direct = float((c.min(axis=2).min(axis=0) - v.max(axis=2).max(axis=0)).min())
    return {'metal': bool(c[ic] - v[iv] < 1e-3), 'gap': float(c[ic] - v[iv]), 'direct_gap': direct, 'vbm': float(v[iv]), 'cbm': float(c[ic]), 'k_vbm': np.round(k[iv[1]], 5).tolist(),
            'k_cbm': np.round(k[ic[1]], 5).tolist(), 'direct': bool(np.allclose(k[iv[1]], k[ic[1]], atol=1e-4)), 'fermi': float(ef.max())}


def is_metal(calc):
    """Whether a finished calculation found a metal. Metals need more k-points, and the results page checks that."""
    return edges(*eigenvalues(calc), calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins())['metal']
'''
COMMON = KEEP + CALCULATOR + LEVELS
SOC = '''

def spin_orbit_states(calc):
    """GPAW's own object with the levels and how they are mixed."""
    kw = {'zora': True} if 'zora' in inspect.signature(soc_eigenstates).parameters else {}
    return soc_eigenstates(calc, **kw)


def spin_orbit(calc):
    """Bands with spin-orbit coupling, added after the self-consistent run (second variation). zora=True keeps the operator finite near heavy
    nuclei: without it GPAW's PbTe gap is wrong by 0.3 eV or more (exploration/physics/soc_zora.py). Older GPAW versions have no such option."""
    return np.asarray(spin_orbit_states(calc).eigenvalues())[None]
'''

# meta-GGAs and spin-orbit coupling. PbTe, InSb and Ge: LDA in place of PBE there moves the bands near the gap by 0.2 meV or less
SPHERE = '''

def spherical_potential():
    """Spin-orbit coupling asks for the potential inside the sphere of each atom, and GPAW has no such form of a meta-GGA. PBE stands in:
    so close to the nucleus its own field is all that counts."""
    from gpaw import spinorbit
    from gpaw.xc import XC as functional

    own = spinorbit.get_radial_potential_derivative
    spinorbit.get_radial_potential_derivative = lambda setup, xc, *more, **kw: own(setup, functional('PBE'), *more, **kw)


spherical_potential()
'''

FERMI = '''

def near_fermi(e, k, ef, nel, per_band, near=0.4):
    """The bands around the Fermi level (eV, measured from it): what a picture of the Fermi surface needs. None if no band crosses it."""
    e = e - np.atleast_1d(ef)[:, None, None]
    low, high = e.min(axis=1), e.max(axis=1)
    if not ((low < 0) & (high > 0)).any():
        return None
    n = np.flatnonzero(((low < near) & (high > -near)).any(axis=0))
    return {'grid': KPTS, 'k': np.round(k, 6).tolist(), 'e': np.round(e[:, :, n[0]:n[-1] + 1], 5).tolist(), 'first': int(n[0]), 'electrons_per_band': per_band, 'electrons': float(nel)}


def near_gap(e, k, ef, nel, per_band, each=4):
    """The filled and empty bands next to the gap (eV, measured from the highest filled state): what the bands in 3D need. None if there are none."""
    if len(e) == 1:
        filled = [int(round(nel / per_band))] if abs(nel / per_band - round(nel / per_band)) < 1e-3 else [0]
    else:
        n = (e < np.atleast_1d(ef)[:, None, None]).sum(axis=2)
        filled = [int(x) for x in n[:, 0]] if (n == n[:, :1]).all() else [0]
    first, last = max(0, min(filled) - each), min(e.shape[2] - 2, max(filled) + each)       # the highest bands are the least converged
    if min(filled) < 1 or last <= max(filled):
        return None
    top = max(x[:, n - 1].max() for x, n in zip(e, filled))
    return {'grid': KPTS, 'k': np.round(k, 6).tolist(), 'e': np.round(e[:, :, first:last] - top, 5).tolist(), 'first': first, 'filled': filled, 'electrons_per_band': per_band}
'''
GROUND = """
# ---- ground state
progress(0, {total}, 'Self-consistent ground state')
calc = attach(atoms)
energy = {energy}
nel = calc.get_number_of_electrons()
nspin = calc.get_number_of_spins()
e, k = eigenvalues(calc)
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
save(energy_eV=float(energy), nelectrons=float(nel), gap=gap, nk_ibz=len(k){forces})
{moments}"""


DATASETS = """# GPAW ships PAW datasets made with LDA, PBE, revPBE, RPBE and GLLB-SC. This job uses the {name} datasets with the
# functional above: the core electrons stay frozen as {name} made them, the valence electrons feel the functional itself.
def use_datasets(name):
    import gpaw.xc.libvdwxc
    import gpaw.xc.vdw
    from gpaw.xc.functional import XCFunctional

    todo = [XCFunctional]
    while todo:
        cls = todo.pop()
        todo += cls.__subclasses__()
        if 'get_setup_name' in vars(cls):
            cls.get_setup_name = lambda self: name


use_datasets('{name}')
"""


# van der Waals functionals that GPAW has no name for: (the one to start from, its exchange, the exchange to put there)
# functionals that ripples of a thin density leave alone, so that their jobs need no rules (thin.py): exchange without a slope or with a limit to what it
# does. TB09 and GLLB-SC are potentials that GPAW gets in another way
CALM = {
    *('LDA', 'PBE', 'revPBE', 'RPBE', 'PBE0', 'HSE06', 'HSE03', 'EXX', 'TB09', 'GLLBSC'),
    'GGA_X_PBE_SOL+GGA_C_PBE_SOL',
}
EXCHANGES = {
    'rev-vdW-DF2': ('vdW-DF2', 'GGA_X_RPW86', 'GGA_X_B86_R'),
    'optB86b-vdW': ('vdW-DF', 'GGA_X_PBE_R', 'GGA_X_OPTB86B_VDW'),
}
EXCHANGE = """# GPAW has no name for this functional but knows all its parts: it is {base} with another exchange
def use_exchange(old, new):
    from gpaw.xc import vdw

    make = vdw.LibXC
    vdw.LibXC = lambda name: make(name.replace(old, new))


use_exchange('{old}', '{new}')
"""


def datasets(xc, elements):
    """Name of the PAW datasets to use in place of the ones GPAW would look for, or None when those exist."""
    if xc.startswith('LDA_'):
        return 'LDA'
    if xc.startswith('GGA_') or (xc in ('revPBE', 'RPBE') and elements & M.LANTHANIDES):
        return 'PBE'
    if ('vdW' in xc or xc == 'mBEEF') and elements & M.LANTHANIDES:
        return 'PBE'
    return None


# goals that may use symmetries containing a shift
SHIFTED = ('scf', 'bands', 'dos', 'relax', 'eos', 'converge')


def script(job):
    g, p, s = job['goal'], job['params'], job['structure']
    f = M.functional_of(p)
    hyb, noE = bool(f.get('hybrid')), bool(f.get('no_energy'))
    els = sorted({a[0] for a in s['atoms']})
    soc = bool(p.get('soc')) and g in ('scf', 'bands', 'dots')
    spin = bool(p.get('spin'))
    xc = '+'.join(M.custom_check(p.get('xc'))) if p['functional'] == 'libxc' else f['gpaw']
    swap = EXCHANGES.get(xc)
    xc = swap[0] if swap else xc
    mom = M.starting_moments([a[0] for a in s['atoms']], p) or None
    extra = {}
    if p.get('U') and f.get('needs_U'):
        extra['setups'] = {e: f':{M.HUBBARD_L[e]},{float(u):g}' for e, u in p['U'].items() if e in els}
    if p.get('careful'):
        # GPAW starts from beta 0.05, weight 50 and stops after 333 steps
        extra['mixer'] = {'backend': 'pulay', 'beta': 0.02, 'nmaxold': 5, 'weight': 100}
        extra['maxiter'] = 700
    if f['id'] == 'TB09' and not p.get('spin'):
        # GPAW's own mixing never settles for silicon at a third of the usual settings. This one does, and takes fewer steps in most crystals;
        # with two spins it is the other way round. Smaller steps: silicon 29 instead of 20, LiF 80 instead of 19; those above never end for LiF
        beta = 0.1 if p.get('careful') else 0.25
        extra['mixer'] = {'backend': 'pulay', 'beta': beta, 'nmaxold': 3, 'weight': 1}
    others = (job.get('extra') or {}).get('references') or {}  # elements that a defect took out or put in
    inner = gpaw_inner.chosen({*els, *others}, f)
    for e, n in inner.items():
        extra.setdefault('setups', {})[e] = f'{n}{extra.get("setups", {}).get(e, "")}'
    # Off by default in GPAW. Its hybrid and response codes apply the rotation without the shift, so they must not see these.
    shifted = g in SHIFTED and not hyb and S.shifted_symmetry(S.from_dict(s))
    if shifted:
        extra['symmetry'] = {'symmorphic': False}
    nsoc = 100 if set(els) & HEAVY else 30
    opts = dict(p.get('options') or {})
    valence = gpaw_inner.valence(f)
    response, many = {}, None  # bands to converge, bands that a response uses
    if g == 'optics':
        n = max(20, 6 * len(s['atoms']))
        extra['nbands'] = 'nao' if opts.get('all_bands') else int(opts.get('nbands', 0)) or -n
        response = {'bands': 'all' if opts.get('all_bands') else -max(2, n // 10)}
        many = int(opts.get('nbands', 0)) or sum(valence.get(a[0], 10) for a in s['atoms']) // 2 + n
    elif g in ('tddft', 'plasmon'):
        n, spare = gpaw_excited.response_bands(s, opts, sum(valence.get(a[0], 10) for a in s['atoms']))
        extra['nbands'], response, many = n + spare, {'bands': n}, n
    elif g == 'gw':
        n = int(opts.get('nc') or 4)
        extra['nbands'], extra['parallel'] = -(n + 8), {'domain': 1, 'band': 1}
        response = {'bands': -4}
    elif g == 'transport':
        extra['parallel'] = {'domain': 1, 'band': 1}
    elif g == 'topology':
        extra['nbands'], response = -nsoc, {'bands': -6}
        s = gpaw_topology.centred(s)
    elif soc and g == 'scf':
        extra['nbands'] = -nsoc
    if g in ('optics', 'tddft', 'plasmon') and gpaw_full.nonlocal_potential(f, p):
        extra['parallel'] = {'domain': 1, 'band': 1}
        if hyb:  # a few bands for the electron cycle; the empty ones follow
            del extra['nbands'], response['bands']
    conv = {'density': 1e-5 if p['conv'] >= 1e-6 and g != 'magnetic' else 1e-6}
    # The error of the forces (eV/A) stays below 100 times this residual of the density: seen at every electron step of twelve solids, from Al to NiO + U
    if g in ('relax', 'eos', 'defect', 'barrier', 'dots'):
        conv = {'density': min(1e-5, 1e-3 * float(p['fmax']))}
    if g in ('phonons', 'heat', 'conduct', 'elastic'):
        conv = {'density': 1e-6 if g == 'elastic' else 3e-7}
    if (
        g == 'ribbon'
    ):  # arrangements of the moments differ by a few meV in all; the energy counts per electron
        conv = {'density': 1e-5, 'energy': 1e-6}
    if g == 'dynamics':  # the learned forces are allowed larger errors than this
        conv = {'density': 1e-3, 'eigenstates': 1e-6, 'forces': 5e-3}
    if M.kinetic(p) and (g == 'facets' or hollow(S.from_dict(s), g)):
        # around molecules and layers the residual of the waves stalls between 1e-8 and 6e-7, that of the density with SCAN at 7e-6
        conv.update(eigenstates=1e-6, density=max(1e-5, conv['density']))
    conv.update(response)  # empty bands enter the response, so they must be converged too
    imp = [
        'import json',
        'import os',
        'import time',
        '',
        'import numpy as np',
        'from ase import Atoms',
        'from gpaw import GPAW, PW, FermiDirac',
        'from gpaw.mpi import world',
    ]
    if f.get('own'):
        imp += gpaw_own.IMPORTS
    if soc or g == 'topology' or (g == 'gw' and p.get('soc')):
        imp.insert(0, 'import inspect')
        imp.append('from gpaw.spinorbit import soc_eigenstates')
    if g == 'dos':
        imp.insert(1, 'import math')
    if g == 'scf' and opts.get('density', True):
        imp.insert(imp.index('from gpaw import GPAW, PW, FermiDirac'), 'from ase.units import Bohr')
        imp += gpaw_charges.IMPORTS
    if g == 'adsorb':
        imp.insert(imp.index('from ase import Atoms') + 1, 'from ase.constraints import FixAtoms')
    if g in ('magnetic', 'stability', 'ribbon', 'facets', 'adsorb'):
        imp.insert(-1, 'from gpaw import KohnShamConvergenceError')
        if g == 'magnetic' and opts.get('axis', True) and not hyb:
            imp.append('from gpaw.spinorbit import soc_eigenstates')
    if g == 'migdal':
        imp[imp.index('from gpaw.mpi import world')] = 'from gpaw.mpi import serial_comm, world'
    if g == 'migdal':
        imp[imp.index('import numpy as np') + 1 : imp.index('import numpy as np') + 1] = ['import spglib']
        imp += [
            'from gpaw.response.groundstate import ResponseGroundStateAdapter',
            'from gpaw.response.paw import calculate_pair_density_correction',
            'from gpaw.sphere.gaunt import gaunt',
            'from scipy.integrate import cumulative_trapezoid',
        ]
    if g == 'transport':
        imp.insert(0, 'import inspect')
        imp.insert(imp.index('import time'), 'import shutil')
        imp += [
            'from gpaw.spinorbit import soc',
            'from gpaw.utilities import pack_density, unpack_hermitian',
            'from gpaw.xc import XC as functional',
            'from scipy.integrate import simpson',
            'from scipy.interpolate import CubicSpline',
            'from scipy.special import spherical_jn',
        ]
    if g == 'barrier':
        imp[imp.index('from ase import Atoms') + 1 : imp.index('from ase import Atoms') + 1] = (
            gpaw_barrier.imports(job)
        )
        imp.append('from gpaw.new.symmetry import create_symmetries_object')
        if opts.get('dense') != 'never' and not hyb:
            imp += ['from scipy.optimize import brentq', 'from scipy.special import expit']
        if gpaw_barrier.defaults(job)[3]:
            imp.append('from learned_search import Search, even, largest')
    if g == 'relax' and learns(job):
        imp.insert(imp.index('from ase import Atoms') + 1, 'from ase.parallel import broadcast')
        imp.append('from learned_search import Search, even')
    if g == 'dynamics':
        at = imp.index('from ase import Atoms') + 1
        imp[at:at] = gpaw_dynamics.IMPORTS
        imp += ['from learned_forces import Model, OnTheFly']
    if g == 'relax' and p.get('relax_cell'):
        at = imp.index('from ase import Atoms') + 1
        imp[at:at] = [
            'from ase.calculators.calculator import Calculator, all_changes',
            'from ase.calculators.mixing import SumCalculator',
            'from ase.constraints import FixConstraint, FixSymmetry',
            'from ase.filters import FrechetCellFilter',
            'from ase.stress import full_3x3_to_voigt_6_stress, voigt_6_to_full_3x3_stress',
        ]
    if g == 'dots':
        gpaw_dots.imports(imp, job)
    if g == 'heat':
        gpaw_heat.imports(imp, job)
    if g == 'conduct':
        gpaw_conduct.imports(imp)
    if g == 'gw':
        imp.insert(imp.index('import time'), 'import shutil')
        imp.insert(-1 if p.get('soc') else len(imp), 'from gpaw.response.g0w0 import G0W0')
        imp += [
            'from gpaw.new.pw.nschse import NonSelfConsistentHybridXCCalculator',
            'from gpaw.new.xc import create_functional',
            'from scipy.ndimage import map_coordinates',
        ]
    H = [
        f'"""{job["name"]}: {M.goal(g)["name"]} with GPAW and {f["name"]}. Written by DFT Studio.\n\nRun it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py\n'
        f'Text output goes to gpaw.txt (further calculations: gpaw_2.txt, ...), numbers to results.json.\n"""',
        '\n'.join(imp),
    ]
    if p.get('_disp') or f.get('disp'):
        meth = 'PBEsol' if p['functional'].startswith('PBEsol') else 'PBE'
        disp = f'def DISPERSION(calc):\n    """Adds the {f["name"]} van der Waals term (package dftd3 / simple-dftd3)."""\n    from dftd3.ase import DFTD3\n    return DFTD3(method=\'{meth}\', damping=\'{f["disp"]}\').add_calculator(calc)\n'
    else:
        disp = 'def DISPERSION(calc):\n    return calc                                              # no van der Waals correction in this job\n'
    note = '  # the libxc spelling' if '+' in xc else ''
    # a tenth of the electrons, as GPAW does where it can
    empty = round(max(0.5, 0.1 * sum(valence.get(a[0], 10) for a in s['atoms']) / len(s['atoms'])), 2)
    kpts = (
        coarse(p['kpts'])
        if hyb and g == 'dos'
        else gpaw_dynamics.grid(p, gpaw_dynamics.repeat(s, opts))  # the same spacing in the larger cell
        if g == 'dynamics'
        else p['kpts']
    )
    H.append(
        f"# ---- settings\nXC = '{xc}'{note}\nECUT = {float(p['ecut']):g}                    # plane-wave cutoff, eV\nKPTS = ({', '.join(str(int(x)) for x in kpts)})              # k-points along each reciprocal vector\n"
        f'SMEARING = {float(p["smearing"]):g}               # Fermi-Dirac width, eV\nCONVERGENCE = {conv!r}\nEMPTY = {empty:g}                     # empty bands for each atom, besides four\nEXTRA = {extra!r}'
        + (
            '       # symmorphic: False also uses screw axes and glide planes: fewer k-points, and a grid that fits them'
            if shifted
            else ''
        )
    )
    H.append(disp)
    own = f['datasets'] if f.get('own') else datasets(xc, set(els))
    if soc and xc == 'GLLBSC':  # its potential moves to a calculation with another functional, see gpaw_fixed
        own = xc
    if f.get('own'):
        H.append(gpaw_own.preamble(f).strip('\n'))
    if swap:
        H.append(EXCHANGE.format(base=swap[0], old=swap[1], new=swap[2]).strip('\n'))
    if own:
        H.append(DATASETS.format(name=own).strip('\n'))
    if xc not in CALM:
        H.append(
            '# rules for points with hardly any electrons, where this functional would amplify the errors of interpolation (thin.py)\n'
            'from thin import steady\n\nsteady(XC)'
        )
    if inner:
        H.append(gpaw_inner.script(inner).strip('\n'))
    if g not in ('interface', 'magnetic', 'stability', 'facets', 'stm', 'adsorb'):
        H.append(
            '# ---- structure: cell vectors in Angstrom, positions as fractions of them\n'
            + (
                '# The atoms are moved together so that the origin is a centre of inversion.\n'
                if g == 'topology' and S.inversion_centre(S.from_dict(s)) is not None
                else ''
            )
            + _atoms('atoms', s, M.initial_moments(s, p))
        )
    common = COMMON.replace('RESULTS = {}', "RESULTS = {'datasets': INNER}") if inner else COMMON
    if spin and p.get('unpaired'):  # as many unpaired electrons as the molecule has
        common = common.replace('FermiDirac(SMEARING)', 'FermiDirac(SMEARING, fixmagmom=True)')
    if g in ('optics', 'tddft', 'plasmon', *M.WANNIER) and all(int(k) == 1 for k in p['kpts']):
        # with one k-point GPAW keeps real wavefunctions, which its response code silently truncates
        common = common.replace('PW(ECUT)', 'PW(ECUT, force_complex_dtype=True)')
    fermi = g in fermi_surface.GOALS and max(p['kpts']) > 1
    H.append(common.strip('\n') + (FERMI.rstrip('\n') if fermi else '') + (SOC.rstrip('\n') if soc else ''))
    en = 'atoms.get_potential_energy()' + (
        '                          # this functional defines no energy; the number only tracks convergence'
        if noE
        else ''
    )

    def ground(total, forces=True):
        return GROUND.format(
            total=total,
            energy=en,
            forces=', forces=atoms.get_forces().tolist()' if forces and not noE else '',
            moments='save(magnetic_moments=[float(m) for m in calc.get_magnetic_moments()], total_moment=float(calc.get_magnetic_moment()))\n'
            if spin
            else '',
        ).strip('\n') + (
            '\nbands = near_fermi(e, k, fermi_level(calc), nel, 3 - nspin)\n'
            'save(**({"fermi": bands} if bands else {"zone": near_gap(e, k, fermi_level(calc), nel, 3 - nspin)}))'
            if fermi
            else ''
        )

    plan = {}
    B = (_own if g.startswith('own_') else BODY[g])(
        p,
        s,
        opts,
        f,
        {
            'plan': plan,
            'nbands': many,
            'soc': soc,
            'spin': spin,
            'nsoc': nsoc,
            'ground': ground,
            'hyb': hyb,
            'noE': noE,
            'mom': mom,
            'job': job,
        },
    )
    helpers, B = gpaw_fixed.adapt(f, B)
    if g in ('optics', 'tddft', 'plasmon'):
        light, B = gpaw_full.with_light(f, p, B, many)
        helpers += light
    if 'Downhill(' in B:
        H[1] += '\nfrom downhill import Downhill'
    if 'Microscope(' in B:
        H[1] += '\nfrom tunnel import Microscope, average, kernel, spreads'
    if 'soc_eigenstates' in ''.join(H) + B and gpaw_full.meta_gga(f, p):
        H.append(SPHERE.strip('\n'))
    if helpers:
        H.append(helpers)
    text = '\n\n'.join(x.strip('\n') for x in H) + '\n\n\n' + B.strip('\n')
    if g in M.WANNIER:  # two more programs follow
        return text + "\n\nprogress(3, 6, 'Neighbours of every k-point')\n", plan
    if g == 'conduct':  # heat_flow.py follows
        return text + "\n\nprogress(TOTAL - 1, TOTAL, 'Collisions of the vibrations')\n", plan
    return text + "\n\nsave(finished=True, wall_s=time.time() - T0)\nprogress(1, 1, 'Finished')\n", plan


SOC_SCF = """
# ---- spin-orbit coupling
progress(1, 2, 'Spin-orbit coupling')
es = spin_orbit(calc)                                         # on every k-point of the full grid
gap_soc = edges(es, calc.get_bz_k_points(), nel, fermi_level(calc), 1)
{jump}save(gap_scalar=gap, gap=gap_soc)
"""


def _scf(p, s, o, f, c):
    t = c['ground'](2 if c['soc'] else 1)
    if p['functional'] == 'GLLB-SC':
        t += """

# ---- the jump of the potential at the gap: the true GLLB-SC gap is the eigenvalue gap plus this
if not gap['metal']:
    homo, lumo = calc.get_homo_lumo()
    response = calc.hamiltonian.xc.response
    ks_gap, jump = response.calculate_discontinuity(response.calculate_discontinuity_potential(homo, lumo))
    gap.update(gap=gap['gap'] + float(jump), direct_gap=gap['direct_gap'] + float(jump))
    save(gap=gap, discontinuity_eV=float(jump))"""
    if o.get('density', True):
        t += '\n\n' + DENSITY.strip('\n') + '\n\n\n' + gpaw_charges.SCRIPT.strip('\n')
    if c['soc']:
        jump = """if not (gap['metal'] or gap_soc['metal']):                     # the jump belongs to this gap as well
    gap_soc.update(gap=gap_soc['gap'] + float(jump), direct_gap=gap_soc['direct_gap'] + float(jump))
"""
        t += '\n\n' + SOC_SCF.replace('{jump}', jump if p['functional'] == 'GLLB-SC' else '').strip('\n')
    return t


DOWNHILL = '''
def downhill(target, fmax, steps, log, each=None, at=None):
    """Move the atoms, and the cell when target is a FrechetCellFilter, until the largest force is below fmax; True when that worked.
    The search starts from the stiffness of the bonds (bonds.py), which takes a third to a half of the usual steps.
    each: called after every step. at: (done, total, label) for the progress display when there is no such function."""

    def show():
        f = np.linalg.norm(target.get_forces(), axis=1).max()
        progress(*at[:2], f'{at[2]}, relaxation step {mover.nsteps}: largest force {f:.3f} eV/A')

    mover = Downhill(target, logfile=log)
    if each or at:
        mover.attach(each or show)
    return bool(mover.run(fmax=fmax, steps=steps))
'''


QUESTIONS = '''
# ---- DFT answers questions, a model learns from the answers and does the steps between them (learned_search.py)
def first(f):
    """The model lives in the first process, which tells all others what comes out."""
    return broadcast(f() if world.rank == 0 else None, 0)


def from_dft(real):
    """Answers the questions of the search: energy and forces, starting from the electron density of the last answer."""

    def ask(at):
        real.positions = at.positions
        return float(real.get_potential_energy()), real.get_forces()

    return ask
'''
TIDY = '''

def tidy(at, calc):
    """Averages forces over the symmetries that GPAW works with, screw axes included, so that no step breaks them."""
    at.get_potential_energy()                                 # GPAW looks for them when it starts
    found = calc.dft.ibzwfs.ibz.symmetries
    return even(at.cell[:], found.rotation_scc, found.atommap_sa)


'''


BASIS_STRESS = '''

class BasisStress(Calculator):
    """The part of the stress that is lost with a finite cutoff. A larger cell holds more plane waves, which lowers the energy, but the
    stress of GPAW counts a fixed set. Without this term cells shrink: cubic BN by 7 % in length at 350 eV.
    missing: stress at a much higher cutoff minus the stress at this one, eV/A^3, in Voigt order, for a cell of this volume. It is a tensor:
    in layered crystals the part across the layers differs, and an average would put the layers several per cent too far apart."""

    implemented_properties = ['energy', 'forces', 'stress']

    def __init__(self, missing, volume):
        super().__init__()
        self.whole = np.array(missing) * volume

    def calculate(self, atoms=None, properties=('energy',), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.results = {'energy': 0.0, 'forces': np.zeros((len(atoms), 3)), 'stress': self.whole / atoms.get_volume()}
'''
SAME_SYMMETRY = '''

def keep_symmetry(at):
    """Hold the symmetry of `at` while it moves: rounding errors must not lower it. Atoms with different moments count as different atoms,
    since the order of the moments may stretch the crystal along a direction that the atoms alone do not single out."""
    each = list(zip(at.numbers.tolist(), at.get_initial_magnetic_moments().round(3).tolist()))
    marked = at.copy()
    marked.numbers = [1 + sorted(set(each)).index(x) for x in each]
    rule = FixSymmetry(marked, symprec=1e-3)                  # this also takes out the rounding errors that are there already
    at.set_cell(marked.cell)
    at.positions = marked.positions
    at.set_constraint(rule)
'''
MISSING_STRESS = """

# ---- the stress that this cutoff misses, from one calculation with a much higher one
MOST = max(1.5 * ECUT, min(2.2 * ECUT, 1000))
progress(0, STEPS, f'Stress at {MOST:.0f} eV, to correct the one at {ECUT:.0f} eV')
fine = atoms.copy()
attach(fine, mode=PW(MOST))
fine = fine.get_stress()
progress(0, STEPS, f'Stress at {ECUT:.0f} eV')
attach(atoms)
MISSING = fine - atoms.get_stress()
save(basis_stress_GPa=(MISSING * 160.21766).tolist())
"""
CELL = BASIS_STRESS + SAME_SYMMETRY + MISSING_STRESS

CORRECTED = """atoms.calc = SumCalculator([atoms.calc, BasisStress(MISSING, atoms.get_volume())])
keep_symmetry(atoms)
"""
EMPTY = '''

class KeepEmpty(FixConstraint):
    """The empty space around a layer or a ribbon has no size of its own, so no force would hold it. Only the directions along which the
    crystal repeats (rows of the cell) take part in the relaxation of the cell."""

    def __init__(self, repeats):
        own = np.linalg.svd(repeats, full_matrices=False)[2]
        self.inside = own.T @ own

    def adjust_stress(self, atoms, stress):
        stress[:] = full_3x3_to_voigt_6_stress(self.inside @ voigt_6_to_full_3x3_stress(stress) @ self.inside)

    def adjust_cell(self, atoms, cell):
        now = atoms.cell[:]
        strain = np.linalg.solve(now, cell[:]) - np.eye(3)
        cell[:] = now @ (np.eye(3) + self.inside @ strain @ self.inside)

    def todict(self):
        return {'name': 'KeepEmpty', 'kwargs': {}}


atoms.set_constraint([*atoms.constraints, KeepEmpty(atoms.cell[REPEATS])])
'''
ATTACH = 'calc = attach(atoms)\n'
LEARNER = """real = atoms.copy()                                           # what DFT sees
calc = attach(real)
search = Search(from_dft(real), sorted(set(atoms.get_chemical_symbols())), FMAX, first)
"""


def learns(job):
    """Whether a relaxation learns the forces on the way. Not when the cell moves, and not for molecules unless asked."""
    p = job['params']
    if p.get('relax_cell'):
        return False
    wish = (p.get('options') or {}).get('learn')
    return character(S.from_dict(job['structure']))[0] != 'molecule' if wish is None else bool(wish)


def _relax(p, s, o, f, c):
    cell = p.get('relax_cell')
    values, pressure = 'atoms.get_potential_energy(), atoms.get_forces()', ''
    if cell:
        empty, start = S.empty_axes(S.from_dict(s)), CORRECTED
        if empty:
            start += (
                EMPTY.replace('REPEATS', repr([i for i in range(3) if i not in empty])).strip('\n') + '\n'
            )
        way = "downhill(FrechetCellFilter(atoms), FMAX, STEPS, 'relax.log', record)"
        end = 'atoms.set_constraint()\ncalc = attach(atoms)\n'
        pressure = ", 'pressure_GPa': float(-np.trace(atoms.get_stress(voigt=False)) / 3 * 160.21766)"
    elif learns(c['job']):
        start, way = (
            LEARNER,
            'search.rest(atoms, FMAX, tidy(real, calc), STEPS, record)[2]',
        )
        end = 'real.positions = atoms.positions\natoms = real\n'
        values = 'e, f'
    else:
        start, way, end = ATTACH, "downhill(atoms, FMAX, STEPS, 'relax.log', record)", ''
    return (
        (QUESTIONS + TIDY if start is LEARNER else DOWNHILL)
        + f"""

STEPS = {int(o.get('max_steps', 60))}                      # give up after this many
FMAX = {float(p['fmax']):g}                   # eV/Angstrom
"""
        + (CELL if cell else '')
        + f"""

# ---- move the atoms{' and the cell' if cell else ''} downhill until the largest force is below FMAX
{start}frames = []


def record({'e, f' if values == 'e, f' else ''}):
    energy, forces = {values}
    frames.append({{'cell': atoms.cell[:].tolist(), 'pos': atoms.get_scaled_positions(wrap=False).tolist(), 'e': float(energy),
                   'fmax': float(np.linalg.norm(forces, axis=1).max()){pressure}}})
    save(relax={{'symbols': atoms.get_chemical_symbols(), 'frames': frames, 'target': FMAX, 'cell': {bool(cell)}}}, energy_eV=frames[-1]['e'])
    progress(len(frames), STEPS, f"Relaxation step {{len(frames)}}: largest force {{frames[-1]['fmax']:.3f}} eV/A")


save(converged={way})

# ---- final electronic structure
{end}energy = atoms.get_potential_energy()
e, k = eigenvalues(calc)
save(energy_eV=float(energy), gap=edges(e, k, calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins()))
"""
    )


DENSITY = '''

def grid(a, name, info=''):
    """Store a periodic 3D array for the viewer: Fourier-resampled to at most 48 points per edge, 32-bit floats in base64."""
    import base64
    n = [min(m, max(12, int(round(48 * L / max(atoms.cell.lengths()))) // 2 * 2)) for m, L in zip(a.shape, atoms.cell.lengths())]
    f = np.fft.fftn(a) / a.size
    for ax, (m, q) in enumerate(zip(a.shape, n)):
        if q < m:
            f = np.take(f, np.r_[0:(q + 1) // 2, m - q // 2:m], axis=ax)
    b = np.fft.ifftn(f).real * f.size
    GRIDS[name] = {'shape': list(b.shape), 'min': float(b.min()), 'max': float(b.max()), 'data': base64.b64encode(b.astype('<f4').tobytes()).decode(), 'info': info}
    if world.rank == 0:
        with open('grids.json', 'w') as h:
            json.dump(GRIDS, h)


# ---- the states at the gap for the 3D viewer
GRIDS = {}
if not gap['metal'] and nspin == 1:
    n = int(round(nel / 2))
    for name, band in (('vbm', n - 1), ('cbm', n)):
        ik = int(np.argmax(e[0, :, n - 1]) if name == 'vbm' else np.argmin(e[0, :, n]))
        grid(np.abs(calc.get_pseudo_wave_function(band=band, kpt=ik)) ** 2, name, ('Highest filled' if name == 'vbm' else 'Lowest empty') + ' state, probability density at k = ' + str(k[ik].round(3).tolist()))
'''


def _bands(p, s, o, f, c):
    soc = c['soc']
    return (
        c['ground'](3 if soc else 2)
        + f"""

# ---- bands along the standard path between high-symmetry points, with the density kept fixed
progress(1, {3 if soc else 2}, 'Bands along the path')
path = atoms.cell.bandpath({S.path_arguments(S.from_dict(s), o.get('path'))}npoints={int(o.get('npoints') or (60 if c['hyb'] else 120))})
x, ticks, labels = path.get_linear_kpoint_axis()
most = nel + (abs(calc.get_magnetic_moment()) if nspin == 2 else 0)      # electrons if both spin directions held as many as the fuller one
nshow = int(np.ceil(most / 2)) + {int(o.get('empty', 12))}                      # bands to converge and plot
b = calc.fixed_density(kpts=path.kpts, symmetry='off', nbands=nshow + {c['nsoc'] if soc else 6}, convergence={{'bands': nshow{' + ' + str(c['nsoc'] - 6) if soc else ''}}}, txt='bands.txt')
ep = np.array([[b.get_eigenvalues(kpt=i, spin=s)[:nshow] for i in range(len(path.kpts))] for s in range(nspin)])
gp = edges(ep, path.kpts, nel, fermi_level(calc), 3 - nspin)
# the same k-point in both runs must give the same energies; otherwise the fixed density lost part of the potential (known for some meta-GGAs)
g0, g1 = np.where(np.abs(k).sum(1) < 1e-6)[0], np.where(np.abs(path.kpts).sum(1) < 1e-6)[0]
drift = None
if len(g0) and len(g1):
    m = min(nshow, e.shape[2])
    once, again = e[:, g0[0], :m], ep[:, g1[0], :m]
    drift = float(np.abs(once - again)[once < np.atleast_1d(fermi_level(calc))[:, None]].max(initial=0))      # filled states
save(bands={{'x': x.tolist(), 'ticks': [[float(a), str(l)] for a, l in zip(ticks, labels)], 'e': ep.tolist(), 'kpts': path.kpts.tolist(), 'electrons_per_band': 3 - nspin}}, gap_path=gp, path_vs_scf_eV=drift)
"""
        + (
            """
# ---- the same with spin-orbit coupling
progress(2, 3, 'Spin-orbit coupling')
es = spin_orbit(b)[:, :, :2 * nshow]
gp, scalar = edges(es, path.kpts, nel, fermi_level(calc), 1), gp
save(bands_soc={'x': x.tolist(), 'e': es.tolist(), 'electrons_per_band': 1}, gap_path_scalar=scalar, gap_path=gp)
"""
            if soc
            else ''
        )
        + (
            ''
            if o.get('masses') is False
            else f"""
# ---- effective masses: energies on a small stencil around each band edge (curvature by finite differences)
if not gp['metal']:
    progress({2 if soc else 1}, {3 if soc else 2}, 'Effective masses')
    H = 0.015                                                 # step in k, 1/Angstrom
    X, Y, Z = np.eye(3)
    dirs = [X, Y, Z, X + Y, X + Z, Y + Z]
    offs = np.array([0 * X] + [s_ * d for d in dirs for s_ in (1, -1)]) * H
    frac = offs @ atoms.cell[:].T / (2 * np.pi)
    out = {{'h': H, 'order': 'centre, then +/- x, y, z, xy, xz, yz'}}
    filled = {'[int(round(nel))]' if soc else '[int(round(nel / 2))] if nspin == 1 else (ep[:, 0] < np.atleast_1d(fermi_level(calc))[:, None]).sum(axis=1).tolist()'}
    for edge in ('vbm', 'cbm'):
        m = calc.fixed_density(kpts=np.array(gp['k_' + edge]) + frac, symmetry='off', nbands=nshow + {c['nsoc'] if soc else 6}, convergence={{'bands': nshow{' + ' + str(c['nsoc'] - 6) if soc else ''}}}, txt='masses.txt')
        em = {'spin_orbit(m)' if soc else '[np.array([m.get_eigenvalues(kpt=i, spin=s) for i in range(len(offs))]) for s in range(nspin)]'}
        if edge == 'vbm':                                     # of the two spin directions, the one that the edge belongs to
            em, n = max(((x, n) for x, n in zip(em, filled) if n), key=lambda q: q[0][0, q[1] - 1])
            out[edge] = em[:, max(0, n - 6):n].tolist()
        else:
            em, n = min(zip(em, filled), key=lambda q: q[0][0, q[1]])
            out[edge] = em[:, n:n + 4].tolist()
    save(mass_stencil=out)
"""
        )
    )


DENSE = """

# ---- the empty states in the same potential. The electron cycle above only looked after the filled ones{why}
progress(1, 3, 'Empty states')
KPTS = {grid}
most = nel + (abs(calc.get_magnetic_moment()) if nspin == 2 else 0)      # electrons if both spin directions held as many as the fuller one
nshow = int(np.ceil(most / 2)) + {empty}                                 # bands that reach the end of the curve
calc = calc.fixed_density(kpts={{'size': KPTS, 'gamma': True}}, nbands=nshow + 6, convergence={{'bands': nshow}}, update_fermi_level=True, txt='states.txt')
e, k = eigenvalues(calc)
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
save(gap=gap, nk_ibz=len(k))"""


def coarse(grid):
    """The grid on which a hybrid finds its density before a run that needs a dense one."""
    return [(int(n) + 1) // 2 for n in grid]


def _dos(p, s, o, f, c):
    above = float(o.get('emax') or 10)
    return (
        c['ground'](3)
        + DENSE.format(
            grid=tuple(int(n) for n in p['kpts']),
            empty=M.empty_bands(s, above),
            why=', on every second\n# point of the grid: exact exchange is slow, and that part of it needs far fewer points'
            if c['hyb']
            else '',
        )
        + f"""

# ---- density of states, total and by element and orbital
progress(2, 3, 'Projecting the states onto atoms')
WIDTH = {float(o.get('width', 0.05)):g}                    # Gaussian broadening, eV
ref = gap['vbm'] if not gap['metal'] else np.max(fermi_level(calc))
if not hasattr(calc, 'comm'):                               # TB09 and GLLB-SC run in the older code inside GPAW, which lacks this name
    calc.comm = calc.world
kd = calc.wfs.kd
e_skn = calc.dos(shift_fermi_level=False).eig_skn[:, :, :nshow]
# from the lowest band to where the first of the bands computed ends: above that, some states would be missing
E = np.linspace(e.min() - 1, min(ref + {above:g}, e_skn[:, :, -1].min()), 1500)
FINE = [math.ceil(60 / n) if n > 1 else 1 for n in kd.N_c]  # the bands are drawn on a mesh that much finer than the k-points


def finer(y):
    '''One band on the finer mesh: smooth curves through the k-points (cubic, from four neighbours along each direction).'''
    y = y[kd.bz2ibz_k].reshape(kd.N_c)
    for axis, m in enumerate(FINE):
        if m > 1:
            t = (np.arange(m) + 0.5) / m
            c = np.array([-t + 2 * t**2 - t**3, 2 - 5 * t**2 + 3 * t**3, t + 4 * t**2 - 3 * t**3, t**3 - t**2]) / 2
            y = np.stack([np.roll(y, -j, axis) for j in (-1, 0, 1, 2)], axis=-1) @ c
            shape = list(y.shape[:3])
            shape[axis] *= m
            y = np.moveaxis(y, -1, axis + 1).reshape(shape)
    return y.ravel()


def density(s, weights):
    '''States per eV of spin s at the energies E, once for every entry of weights[name][k-point, band]; the name None counts each state once.'''
    step, points = E[1] - E[0], np.prod(np.multiply(kd.N_c, FINE))
    rim = math.ceil(6 * WIDTH / step)                       # bins beyond both ends, whose states reach into the curve
    bins = len(E) + 2 * rim
    out = {{name: np.zeros(bins) for name in weights}}
    for n in range(e_skn.shape[2]):
        x = (finer(e_skn[s][:, n]) - E[0]) / step + rim
        i = np.floor(x).astype(int)
        ok = (i >= 0) & (i < bins - 1)
        i, x = i[ok], (x - i)[ok]
        for name, w in weights.items():
            v = 1 if name is None else np.clip(finer(w[:, n]), 0, None)[ok]
            out[name] += np.bincount(i, v * (1 - x), bins) + np.bincount(i + 1, v * x, bins)
    bell = np.exp(-0.5 * (np.arange(-rim, rim + 1) * step / WIDTH) ** 2)
    bell /= bell.sum() * step * points
    return {{name: np.convolve(y, bell, 'valid') for name, y in out.items()}}


def inside(a, l):
    '''Charge with angular momentum l inside the PAW sphere of atom a, for every k-point, band and spin.

    Unlike the plain projections (raw_pdos), which refer to orbitals of the free atom and can add up to more than one electron
    per state, this is a share of the state: what is missing to 1 lies between the spheres.'''
    st, grid = calc.setups[a], calc.setups[a].data.rgd
    phi = [f for f, k_ in zip(st.data.phi_jg, st.l_j) if k_ == l]
    first = np.cumsum([0] + [2 * k_ + 1 for k_ in st.l_j])
    rows = [first[j] + m for j, k_ in enumerate(st.l_j) if k_ == l for m in range(2 * l + 1)]
    ball = grid.r_g < max(st.rcut_j)
    S = np.array([[grid.integrate(f * g * ball) / (4 * np.pi) for g in phi] for f in phi])
    kd, bd = calc.wfs.kd, calc.wfs.bd
    w = np.zeros((kd.nibzkpts, bd.nbands, kd.nspins))
    for q in calc.wfs.kpt_u:
        if a in q.projections:
            P = q.projections[a][:, rows]
            P = P.reshape(len(P), len(phi), 2 * l + 1)
            w[q.k, bd.get_slice(), q.s] = np.einsum('nim,ij,njm->n', P.conj(), S, P).real
    calc.world.sum(w)
    return w


share = {{}}
for a, sym in enumerate(atoms.get_chemical_symbols()):
    for l in sorted(set(calc.setups[a].l_j)):
        name = f"{{sym}} {{'spdf'[l]}}"
        share[name] = share.get(name, 0) + inside(a, l)
found = [density(s, {{None: None, **{{name: w[:, :, s] for name, w in share.items()}}}}) for s in range(nspin)]
total = [2 / nspin * f[None] for f in found]
parts = {{name: 2 / nspin * sum(f[name] for f in found) for name in share}}
parts = {{name: y for name, y in parts.items() if y.max() > 1e-6}}
# saved with the zero at the top of the filled bands (metals: at the Fermi level)
save(dos={{'e': (E - ref).tolist(), 'total': [t.tolist() for t in total], 'parts': {{k_: v.tolist() for k_, v in parts.items()}}, 'how': 'spheres', 'ref': float(ref)}})
"""
    )


def _converge(p, s, o, f, c):
    ec = o.get('ecuts') or [round(p['ecut'] * x / 25) * 25 for x in (0.6, 0.8, 1.0, 1.2, 1.4)]
    k0 = [int(x) for x in p['kpts']]
    ks = o.get('kgrids') or sorted(
        {tuple(max(1, round(x * r)) if x > 1 else 1 for x in k0) for r in (0.5, 0.75, 1.0, 1.25, 1.5)}
    )
    return f"""
# ---- repeat the ground state with better settings until the answer stops moving
ECUTS = {[float(x) for x in ec]}
GRIDS = {[tuple(int(v) for v in x) for x in ks]}
out = {{'ecut': [], 'kpts': []}}
total = len(ECUTS) + len(GRIDS)


def point(**kw):
    calc = attach(atoms, **kw)
    energy = atoms.get_potential_energy() / len(atoms)
    e, k = eigenvalues(calc)
    g = edges(e, k, calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins())
    return [float(energy), g['gap'], len(k)]


for i, ec in enumerate(ECUTS):
    progress(i, total, f'Cutoff {{ec:g}} eV')
    out['ecut'].append([ec] + point(mode=PW(ec)))
    save(converge=out)
for i, size in enumerate(GRIDS):
    progress(len(ECUTS) + i, total, 'k-points ' + ' x '.join(map(str, size)))
    out['kpts'].append([list(size)] + point(kpts={{'size': size, 'gamma': True}}))
    save(converge=out)
"""


def _eos(p, s, o, f, c):
    return f"""
# ---- energy against volume (all volumes use the same cutoff and k-points)
from ase.eos import EquationOfState
SCALES = np.linspace({1 - float(o.get('range', 0.04)):g}, {1 + float(o.get('range', 0.04)):g}, {int(o.get('npoints', 7))})      # of the lattice constant
start = atoms.copy()
V, E = [], []
for i, x in enumerate(SCALES):
    progress(i, len(SCALES), f'Lattice scaled by {{x:.3f}}')
    atoms = start.copy()
    atoms.set_cell(start.cell * x, scale_atoms=True)
    calc = attach(atoms)
    E.append(float(atoms.get_potential_energy()))
    V.append(float(atoms.get_volume()))
    save(eos={{'V': V, 'E': E}}, metal=is_metal(calc))
v0, e0, b0 = EquationOfState(V, E, eos='birchmurnaghan').fit()
x0 = (v0 / start.get_volume()) ** (1 / 3)
save(eos={{'V': V, 'E': E, 'V0': float(v0), 'E0': float(e0), 'B_GPa': float(b0 * 160.21766), 'scale': float(x0), 'cellpar': (np.array(start.cell.cellpar()) * [x0, x0, x0, 1, 1, 1]).tolist(),
          'inside': bool(min(V) < v0 < max(V)), 'natoms': len(start)}}, energy_eV=float(e0))
"""


CLOSED = """
if SCISSOR and gap['metal']:
    raise ValueError('This functional closes the gap, so the empty bands cannot be moved up. Use one made for gaps (TB09, HSE06), or leave the true gap out.')"""


def gap_shift(o):
    """Lines of a job script that set how far the empty bands move: a number, or whatever brings the computed gap to the true one."""
    if o.get('scissor') in (None, '') and o.get('gap_target'):
        return f"SCISSOR = max(0.0, {float(o['gap_target']):g} - max(0.0, gap['gap'] or 0.0))    # eV added to every empty band, so that the gap becomes {float(o['gap_target']):g} eV{CLOSED}"
    shift = float(o.get('scissor') or 0)
    return f'SCISSOR = {shift:g}                      # eV added to every empty band (to correct the gap){CLOSED if shift else ""}'


def _optics(p, s, o, f, c):
    q = [int(x) for x in (o.get('q_steps') or [])]
    eta, top = float(o.get('eta', 0.1)), float(o.get('omegamax', 60))
    # with 50 eV the dielectric constant comes out 3 % too large in Si and 2 % in AlP, with 100 eV it has settled within 0.1 %
    ecut = gpaw_excited.response_size(s, o, eta, top, mol=False, usual=100.0)[0]
    return (
        c['ground'](2 + (1 if q else 0), forces=False)
        + f"""

# ---- response to an electric field: random-phase approximation with local fields
from gpaw.response.df import DielectricFunction
progress(1, {2 + (1 if q else 0)}, 'Dielectric function')
{gap_shift(o)}
ETA = {eta:g}                          # broadening, eV
calc.write('gs.gpw', 'all')                                   # the response code reads the ground state from a file, one copy per process
df = DielectricFunction('gs.gpw', frequencies={{'type': 'nonlinear', 'domega0': ETA / 2, 'omega2': 15.0, 'omegamax': {top:g}}}, eta=ETA, ecut={ecut:g},
                        eshift=SCISSOR, rate=ETA, txt='response.txt')     # rate: the free electrons of a metal fade like everything else
w = np.asarray(df.get_frequencies())
out = {{'w': w.tolist(), 'eta': ETA, 'scissor': SCISSOR, 'directions': {{}}}}
for axis in {['x'] if _cubic(s) else ['x', 'y', 'z']}:
    nolf, eps = [np.asarray(v) for v in df.get_dielectric_function(q_c=[0, 0, 0], direction=axis)]
    out['directions'][axis] = {{'eps1': eps.real.tolist(), 'eps2': eps.imag.tolist(), 'elf': (-1 / eps).imag.tolist(), 'eps0_nolf': float(nolf[0].real)}}
save(optics=out)
"""
        + (
            f"""
# ---- loss function at finite momentum along the first reciprocal vector (multiples of the k-point spacing)
progress(2, 3, 'Loss function at finite momentum')
b1 = 2 * np.pi * np.linalg.inv(atoms.cell[:]).T[0]
qs = []
for n in {q}:
    q_c = np.array([n / KPTS[0], 0, 0])
    _, eps = [np.asarray(v) for v in df.get_dielectric_function(q_c=q_c)]
    qs.append({{'q_invA': float(np.linalg.norm(b1) * n / KPTS[0]), 'elf': (-1 / eps).imag.tolist()}})
    save(optics=dict(out, q=qs))
"""
            if q
            else ''
        )
    )


def _phonons(p, s, o, f, c):
    n = [int(x) for x in (o.get('supercell') or [2, 2, 2])]
    return f"""
# ---- finite displacements: move one atom at a time in a supercell and read the forces on all the others
import phonopy
from phonopy.structure.atoms import PhonopyAtoms
SUPERCELL = {n}
moments = atoms.get_initial_magnetic_moments()
moments = moments if moments.any() else None                  # the supercells inherit them, and phonopy uses only symmetries that keep them
cell = PhonopyAtoms(symbols=atoms.get_chemical_symbols(), cell=atoms.cell[:], scaled_positions=atoms.get_scaled_positions(), masses=atoms.get_masses(), magnetic_moments=moments)
ph = phonopy.Phonopy(cell, np.diag(SUPERCELL), primitive_matrix='P')
ph.generate_displacements(distance={float(o.get('displacement', 0.02)):g})
cells = ph.supercells_with_displacements
size = tuple(max(1, int(np.ceil(k / n))) for k, n in zip(KPTS, SUPERCELL))   # the same k-point spacing in the larger cell
forces = []
for i, sc in enumerate(cells):
    progress(i, len(cells), f'Displacement {{i + 1}} of {{len(cells)}} ({{len(sc)}} atoms)')
    at = Atoms(sc.symbols, cell=sc.cell, scaled_positions=sc.scaled_positions, magmoms=sc.magnetic_moments, pbc=True)
    calc = attach(at, kpts={{'size': size, 'gamma': True}})
    f_ = at.get_forces()
    forces.append(f_ - f_.mean(axis=0))                       # remove the tiny net force left by the real-space grid
    save(phonon_forces={{'done': i + 1, 'total': len(cells), 'max_net_force': float(np.abs(f_.mean(axis=0)).max() * len(sc))}}, metal=is_metal(calc))
ph.forces = np.array(forces)
ph.produce_force_constants(calculate_full_force_constants=False)
ph.symmetrize_force_constants()
if world.rank == 0:
    ph.save('phonopy.yaml', settings={{'force_constants': True}})
save(phonons_ready=True, supercell=SUPERCELL)
"""


def patterns(at, cubic):
    """The strains that elastic constants need, as Voigt numbers."""
    return [0, 3] if cubic else [0, 1, 5] if S.layer_height(at) else [0, 1, 2, 3, 4, 5]


def _elastic(p, s, o, f, c):
    from ..structures import from_dict

    cubic = _cubic(s) and _axes_cubic(from_dict(s))
    pat = patterns(from_dict(s), cubic)
    free = len(s['atoms']) > 1
    return f"""
# ---- strain the cell a little in each independent way and read the stress (stiffness = slope of stress against strain)
DELTA = {float(o.get('strain', 0.006)):g}                    # strain amplitude
PATTERNS = {pat}{' ' * 12}# Voigt numbers xx yy zz yz xz xy{' (cubic crystal: two are enough)' if cubic else ' (a layer: within its plane)' if len(pat) == 3 else ''}
start = atoms.copy()
out = {{'patterns': PATTERNS, 'delta': DELTA, 'stress': {{}}, 'cubic': {cubic}}}
n = 0
{'rested = True' + chr(10) if free else ''}for j in PATTERNS:
    for sign in (1, -1):
        progress(n, 2 * len(PATTERNS), f"Strain {{'xx yy zz yz xz xy'.split()[j]}} {{sign * DELTA:+.3f}}")
        e = np.zeros((3, 3))
        a, b = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)][j]
        e[a, b] += sign * DELTA / 2
        e[b, a] += sign * DELTA / 2                           # xx: DELTA; shear: engineering strain DELTA
        atoms = start.copy()
        atoms.set_cell(start.cell[:] @ (np.eye(3) + e), scale_atoms=True)
        calc = attach(atoms)
        {'rested &= bool(Downhill(atoms, logfile=None).run(fmax=' + format(min(0.003, float(p['fmax'])), 'g') + ', steps=20))       # let the atoms follow the strain' if free else 'atoms.get_potential_energy()'}
        out['stress'][f'{{j}}{{"+" if sign > 0 else "-"}}'] = (atoms.get_stress() * 160.21766).tolist()   # GPa, Voigt order
        n += 1
        save(elastic_raw=out, metal=is_metal(calc){', relaxed=rested' if free else ''})
"""


AVERAGE = '''

def potential(at, calc):
    """Electrostatic energy of an electron averaged over the xy plane: heights z (Angstrom) and V(z) (eV)."""
    v = calc.get_electrostatic_potential().mean(axis=(0, 1))
    return np.arange(len(v)) * at.cell[2, 2] / len(v), v


def bulk_reference(at, kpts, txt):
    """Valence and conduction band edges of a bulk cell measured from its own average potential."""
    calc = attach(at, txt=txt, kpts={'size': kpts, 'gamma': True})
    at.get_potential_energy()
    e, k = eigenvalues(calc)
    g = edges(e, k, calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins())
    v = float(calc.get_electrostatic_potential().mean())
    return dict(g, energy=float(at.get_potential_energy()), v_mean=v, vbm_rel=g.get('vbm', g['fermi']) - v, cbm_rel=g.get('cbm', g['fermi']) - v)
'''


def _slab(p, s, o, f, c):
    x = c['job'].get('extra') or {}
    rel = o.get('relax')
    if not x.get('bulk_reference'):
        raise ValueError('a surface calculation needs the bulk reference cell (use the slab builder)')
    grid = reference_grid(c['job'], x['bulk_reference']['cell'])
    even = (x.get('info') or {}).get('even', True)
    return (
        (DOWNHILL.strip('\n') + '\n\n\n' if rel else '')
        + AVERAGE.strip('\n')
        + f"""


# ---- bulk crystal cut the same way: where its band edges are relative to its average potential
progress(0, 2, 'Bulk reference')
{_atoms('bulk', x['bulk_reference'], M.initial_moments(x['bulk_reference'], p))}ref = bulk_reference(bulk, {grid}, 'bulk.txt')
save(bulk=ref)

# ---- the slab with empty space on both sides
progress(1, 2, 'Slab')
"""
        + (
            'calc = attach(atoms)\n'
            if even
            else 'atoms.pbc = (True, True, False)                               # two different sides: a dipole layer keeps them from feeling each other\n'
            "calc = attach(atoms, poissonsolver={'dipolelayer': 'xy'})\n"
        )
        + (
            f"save(relaxed=downhill(atoms, {float(p['fmax']):g}, 60, 'relax.log', at=(1, 2, 'Slab')))\n"
            if rel
            else ''
        )
        + """energy = atoms.get_potential_energy()
e, k = eigenvalues(calc)
g = edges(e, k, calc.get_number_of_electrons(), fermi_level(calc), 3 - calc.get_number_of_spins())
z, v = potential(atoms, calc)
save(energy_eV=float(energy), gap=g, profile={'z': z.tolist(), 'v': v.tolist(), 'atoms_z': atoms.positions[:, 2].tolist(), 'period': PERIOD, 'even': EVEN}, symbols=atoms.get_chemical_symbols(), positions=atoms.get_positions().tolist())
""".replace('PERIOD', repr(float(x['period']))).replace('EVEN', repr(even))
    )


def _interface(p, s, o, f, c):
    x = c['job']['extra']
    i = x['info']
    rel = o.get('relax')
    return (
        (DOWNHILL.strip('\n') + '\n\n\n' if rel else '')
        + AVERAGE.strip('\n')
        + f"""


# ---- the two strained bulk crystals: band edges relative to their own average potential
progress(0, 3, 'Bulk {x['nameA']}')
{_atoms('bulk_a', x['refA'], M.initial_moments(x['refA'], p))}ref_a = bulk_reference(bulk_a, {reference_grid(c['job'], x['refA']['cell'])}, 'bulk_a.txt')
save(bulk_a=ref_a)
progress(1, 3, 'Bulk {x['nameB']} (strained to match)')
{_atoms('bulk_b', x['refB'], M.initial_moments(x['refB'], p))}ref_b = bulk_reference(bulk_b, {reference_grid(c['job'], x['refB']['cell'])}, 'bulk_b.txt')
save(bulk_b=ref_b)

# ---- both materials in one periodic cell: how their average potentials line up
progress(2, 3, 'Interface cell')
{_atoms('atoms', s, M.initial_moments(s, p))}calc = attach(atoms)
{f"save(relaxed=downhill(atoms, {float(p['fmax']):g}, 60, 'relax.log', at=(2, 3, 'Interface cell')))" + chr(10) if rel else ''}energy = atoms.get_potential_energy()
z, v = potential(atoms, calc)
save(energy_eV=float(energy), forces=atoms.get_forces().tolist(), profile={{'z': z.tolist(), 'v': v.tolist(), 'atoms_z': atoms.positions[:, 2].tolist(), 'periodA': {i['periodA']!r}, 'periodB': {i['periodB']!r}, 'zA': {i['zA']!r}, 'zB': {i['zB']!r}}},
     symbols=atoms.get_chemical_symbols(), positions=atoms.get_positions().tolist())
"""
    )


SITE_POTENTIALS = '''
def site_potentials(calc, at, width=0.45):
    """Electrostatic energy of an electron near each atom: Gaussian average of the potential (eV). Used to line up two calculations.
    (GPAW's own get_atomic_electrostatic_potentials samples a much smaller sphere and is noisier at ordinary cutoffs.)"""
    v = calc.get_electrostatic_potential()
    f = np.stack(np.meshgrid(*[np.arange(n) / n for n in v.shape], indexing='ij'), axis=-1)
    out = []
    for r in at.get_scaled_positions():
        d = f - r
        w = np.exp(-(((d - np.round(d)) @ at.cell[:]) ** 2).sum(axis=-1) / (2 * width ** 2))
        out.append((w * v).sum() / w.sum())
    return np.array(out)
'''


def _defect(p, s, o, f, c):
    x = c['job']['extra']
    q = [int(v) for v in x.get('charges') or [0]]
    q = sorted(set(q) | {0}, key=lambda v: (abs(v), v))
    ref = x.get('references') or {}
    n = 1 + len(q) + len(ref)
    return (
        (DOWNHILL if o.get('relax') else '')
        + f"""
CHARGES = {q}                             # charge states of the defect, units of +e
SITE = np.array({[round(float(v), 6) for v in x['site']]})      # where the defect is (fractions of the cell)

{SITE_POTENTIALS}

# ---- the perfect crystal in the same supercell
progress(0, {n}, 'Perfect crystal')
{_atoms('host', x['host'], M.initial_moments(x['host'], p))}calc = attach(host, txt='host.txt')
e0 = host.get_potential_energy()
e, k = eigenvalues(calc)
nel = calc.get_number_of_electrons()
g = edges(e, k, nel, fermi_level(calc), 3 - calc.get_number_of_spins())
v0 = site_potentials(calc, host)
save(host=dict(g, energy=float(e0)))
#
# ---- the defect in each charge state
# host atom that sits at the same place as each atom of the defect cell, and its distance from the defect
from ase.geometry import find_mic
start = atoms.get_positions()
d = np.array([np.linalg.norm(find_mic(host.positions - r, atoms.cell)[0], axis=1) for r in start])
twin = d.argmin(axis=1)
same = (d.min(axis=1) < 0.5) & (atoms.numbers == host.numbers[twin])
far = np.linalg.norm(find_mic(start - SITE @ atoms.cell[:], atoms.cell)[0], axis=1)
use = same & (far > 0.8 * far[same].max())                    # the outer shell: where the crystal should look undisturbed
charges = {{}}
for i, q in enumerate(CHARGES):
    progress(1 + i, {n}, f'Defect with charge {{q:+d}}')
    calc = attach(atoms, charge=q, txt=f'defect_{{q:+d}}.txt')
""".replace('\n#\n', '\n\n')
        + (
            f"""    save(relaxed=downhill(atoms, {float(p['fmax']):g}, 60, f'relax_{{q:+d}}.log', at=(1 + i, {n}, f'Defect with charge {{q:+d}}')) and RESULTS.get('relaxed', True))
"""
            if o.get('relax')
            else ''
        )
        + """    energy = atoms.get_potential_energy()
    v = site_potentials(calc, atoms)
    e, k = eigenvalues(calc)
    ef = float(np.max(fermi_level(calc)))
    share = calc.get_k_point_weights()                        # level positions averaged over the whole zone
    near = [[float(x), float(o_)] for s_ in range(e.shape[0])
            for x, o_ in zip(share @ e[s_], share @ [calc.get_occupation_numbers(kpt=j, spin=s_, raw=True)[:e.shape[2]] for j in range(len(k))]) if abs(x - ef) < 4]
    charges[str(q)] = {'energy': float(energy), 'dV': float((v[use] - v0[twin[use]]).mean()), 'dV_spread': float((v[use] - v0[twin[use]]).std()), 'fermi': ef, 'levels': near, 'fmax': float(np.linalg.norm(atoms.get_forces(), axis=1).max()),
                       'moment': float(calc.get_magnetic_moment()), 'positions': atoms.get_scaled_positions().tolist()}
    save(charges=charges, nshell=int(use.sum()))
"""
        + (
            """
# ---- elemental crystals: reference for the energy of the atoms that were added or removed
mu = {}
"""
            + '\n'.join(
                f"""progress({1 + len(q) + i}, {n}, 'Reference crystal {el}')
{_atoms('ref', r['structure'], M.MAGMOM if p.get('spin') and el in M.MAGMOM else None)}attach(ref, txt='ref_{el}.txt', kpts={{'size': {tuple(int(v) for v in r['kpts'])}, 'gamma': True}}, occupations=FermiDirac({0.1 if r.get('metal') else float(p['smearing'])}))
mu['{el}'] = float(ref.get_potential_energy() / len(ref))
save(mu=mu)"""
                for i, (el, r) in enumerate(ref.items())
            )
            + '\n'
            if ref
            else ''
        )
    )


def _cubic(s):
    """True when the crystal has cubic symmetry (one direction is then enough). Moments that point both ways can lower it."""
    from ..structures import from_dict, kinds, spglib

    if spglib is None:
        return False
    at = from_dict(s)
    d = spglib.get_symmetry_dataset((at.cell[:], at.get_scaled_positions(), kinds(at)), symprec=1e-3)
    return d is not None and d.number >= 195


def _axes_cubic(at):
    """True when the fourfold/twofold cubic axes lie along x, y, z of the given cell."""
    import numpy as np

    from ..structures import spglib

    R = spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)['rotations']
    C = at.cell[:].T
    I = np.linalg.inv(C)
    cart = [C @ r @ I for r in R]
    cyc = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    return any(np.allclose(np.abs(r), cyc, atol=1e-3) for r in cart)


def _own(p, s, o, f, c):
    x = c['job']['extra']
    more = ', earlier()' if own_calculations.read(x['source'])['earlier'] else ''
    return own_calculations.MAIN.replace('{options!r}', repr(x['options'])).replace('{more}', more)


BODY = {
    'scf': _scf,
    'relax': _relax,
    'bands': _bands,
    'dos': _dos,
    'converge': _converge,
    'eos': _eos,
    'optics': _optics,
    'phonons': _phonons,
    'elastic': _elastic,
    'slab': _slab,
    'interface': _interface,
    'defect': _defect,
    'barrier': gpaw_barrier.barrier,
    'dynamics': gpaw_dynamics.dynamics,
    'tddft': gpaw_excited.tddft,
    'wannier': gpaw_excited.wannier,
    'edges': gpaw_excited.wannier,
    'berry': gpaw_excited.wannier,
    'gw': gpaw_gw.gw,
    'topology': gpaw_topology.topology,
    'magnetic': gpaw_magnetic.magnetic,
    'stability': gpaw_stability.stability,
    'facets': gpaw_facets.facets,
    'stm': gpaw_stm.stm,
    'adsorb': gpaw_adsorb.adsorb,
    'migdal': gpaw_migdal.migdal,
    'transport': gpaw_transport.transport,
    'plasmon': gpaw_plasmon.plasmon,
    'ribbon': gpaw_ribbon.ribbon,
    'dots': gpaw_dots.dots,
    'heat': gpaw_heat.heat,
    'conduct': gpaw_conduct.conduct,
}


MODULES = {  # name in the folder of a job: file of Studio
    'bonds': '../planewave/bonds.py',
    'downhill': 'downhill.py',
    'learned_forces': 'learned.py',
    'learned_search': 'learned_search.py',
    'states': '../states.py',
    'thin': 'thin.py',
    'tunnel': 'tunnel.py',
}


def modules(text):
    """The modules of Studio that a script imports, for the folder of the job: {file: text}. Each needs numpy, scipy and ASE only."""
    out = {}
    for name, own in MODULES.items():
        if f'from {name} import' in text:
            with open(os.path.join(os.path.dirname(__file__), *own.split('/')), encoding='utf-8') as f:
                t = f.read()
            for other, path in MODULES.items():
                module = path.split('/')[-1][:-3]
                t = re.sub(rf'from \.+(planewave\.)?{module} import', f'from {other} import', t)
            out[name + '.py'] = t
            out.update(modules(t))
    return out


def build(job):
    from .. import config

    text, plan = script(job)
    files = {'calc.py': text}
    if job['goal'].startswith('own_'):
        about = own_calculations.read(job['extra']['source'])
        files.update({'calculation.py': job['extra']['source'], **own_calculations.helpers(about['earlier'])})
    files.update(modules(text))
    steps = [{'name': 'calc', 'label': 'GPAW', 'cmd': [config.PY, 'calc.py'], 'out': 'gpaw.txt', 'mpi': True}]
    if "'band': 1" in text:  # the processes share out the k-points and nothing else
        steps[0]['each_k'] = True
    if job['goal'] in M.WANNIER:
        files['overlaps.py'] = gpaw_excited.overlaps(job, plan, 'inner_shells()' in text)
        steps += [
            wannier.step('neighbours', 'Neighbours of every k-point', ['-pp']),
            {
                'name': 'overlaps',
                'label': 'Overlaps between k-points',
                'cmd': [config.PY, 'overlaps.py'],
                'out': 'overlaps.out',
                'kind': 'script',
            },
            wannier.step('wannier', 'Localising the orbitals'),
        ]
        if plan['keep']:
            files['symmetry.py'], again = wannier.symmetry(job, plan['grid'])
            steps.append(again)
    if job['goal'] == 'conduct':
        more, step = gpaw_conduct.second(job['params'], job['structure'], job['params'].get('options') or {})
        files.update(more)
        steps.append(step)
    meta = {'plan': plan} if plan else {}
    if job['goal'].startswith('own_') and about['earlier']:
        meta['copies'] = own_calculations.copies(own_calculations.basis(job['extra']), about)
    return {'files': files, 'steps': steps, 'meta': meta}


def collect(folder, job):
    r = read_json(os.path.join(folder, 'results.json'), {})
    if job['goal'] == 'stm' and r.get('stm') and not r.get('pictures'):
        r['pictures'] = stm.summary(r, folder)
    if r.get('conduct'):
        r['conduct'].update(read_json(os.path.join(folder, 'conduct.json'), {}))
    if job['goal'] in M.WANNIER and r.get('bands'):
        b = dict(r['bands'], e=r['bands']['e'][0])
        x = wannier.collect(folder, job['structure'], b, r.get('window'), job['meta']['plan']['first'])
        if x:
            r['wannier'] = x
    return r
