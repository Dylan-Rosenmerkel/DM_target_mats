"""GPAW job scripts for the two goals that go beyond ground-state quantities: excitations (linear-response TDDFT and the Bethe-Salpeter equation)
and Wannier functions. Each function returns the part of calc.py that follows the shared header (see gpaw.py)."""

import math

import numpy as np

from .. import structures as S
from . import gpaw_inner
from . import wannier as W

PLANE = 3.80998212  # hbar^2 / 2m, eV A^2


def states_below(volume, energy):
    """Number of plane-wave states (per spin) up to a kinetic energy: how many bands reach that far above the bottom of the potential."""
    return volume * (energy / PLANE) ** 1.5 / (6 * math.pi**2)


def is_molecule(s):
    from .. import advisor, structures

    return advisor.character(structures.from_dict(s))[0] == 'molecule'


def response_bands(s, o, nel):
    """(bands used by the response, extra bands kept as a buffer for the solver)."""
    volume = abs(np.linalg.det(np.array(s['cell'])))
    reach = float(o.get('empty_energy') or (25 if is_molecule(s) else 60))
    n = int(o.get('nbands') or 0) or math.ceil(nel / 2 + states_below(volume, reach))
    return n, max(4, n // 12)


# ---------------------------------------------------------------- excitations
RESPONSE = '''
# ---- excitations: linear-response time-dependent DFT
#   chi = chi0 + chi0 (v + f_xc) chi          chi0: independent electrons, v: Coulomb repulsion, f_xc: exchange-correlation kernel
# Every kernel uses the same chi0, so comparing them costs almost nothing. RPA leaves f_xc out.
from gpaw.response import fxc_kernels
from gpaw.response.coulomb_kernels import CoulombKernel
from gpaw.response.density_kernels import DensityXCKernel
from gpaw.response.df import Chi0DysonEquations, DielectricFunction
from scipy.integrate import trapezoid

KERNELS = {kernels}
{scissor}
ETA = {eta:g}                          # broadening, eV
OMEGA_MAX = {omegamax:g}                    # highest energy, eV
ECUT_RESPONSE = {ecut:g}                # eV; momenta up to {qmax:.2f} per Angstrom ({qkev:.1f} keV)
MOLECULE = {molecule}                    # one molecule: no images, no macroscopic field
DENSITY_FLOOR = 1e-4                 # electrons per bohr^3; the ALDA kernel diverges in empty space and is set to zero below this density


def with_floor(make):
    """GPAW's ALDA kernel, switched off where there are no electrons. Without this the f-sum rule fails badly for molecules and slabs."""
    def build(fxc, component):
        add = make(fxc, component)

        def add_with_floor(gd, n_sR, f_R):
            f = np.zeros_like(f_R)
            add(gd, n_sR, f)
            f_R += np.where(n_sR.sum(axis=0) > DENSITY_FLOOR, f, 0.0)
        return add_with_floor
    return build


fxc_kernels.create_add_fxc = with_floor(fxc_kernels.create_add_fxc)
calc.write('gs.gpw', 'all')           # the response code reads the ground state from a file, one copy per process
df = DielectricFunction('gs.gpw', frequencies={{'type': 'nonlinear', 'domega0': ETA / 2, 'omega2': {omega2:g}, 'omegamax': OMEGA_MAX}}, eta=ETA, ecut=ECUT_RESPONSE,
                        nbands=NBANDS, eshift=SCISSOR, rate=ETA, nblocks={nblocks}, txt='response.txt')   # response matrix: about {memory:.1f} GB. rate: the
# free electrons of a metal fade like everything else
w = np.asarray(df.get_frequencies())
volume = atoms.get_volume()


class Stored:
    """The ALDA kernel depends on the momentum only, not on direction or frequency: build it once."""
    def __init__(self, kernel):
        self.kernel, self.at, self.value = kernel, None, None

    def __call__(self, qpd, chi0_wGG=None):
        if self.at is not qpd:
            self.at, self.value = qpd, self.kernel(qpd, chi0_wGG)
        return self.value


def make_kernel(name):
    if name == 'RPA':
        return None
    kernel = DensityXCKernel.from_functional(df.gs, df.context, functional=name)
    return Stored(kernel) if name == 'ALDA' else kernel


made = {{}}


def respond(chi0, kernel, axis='x', truncation='0D' if MOLECULE else None):
    """Diagonal of sqrt(v) chi sqrt(v): [frequency, G]. Minus its imaginary part is the energy-loss function at the momentum q + G."""
    if kernel not in made:
        made[kernel] = make_kernel(kernel)
    dyson = Chi0DysonEquations(chi0, CoulombKernel.from_gs(df.gs, truncation=truncation), made[kernel], df.gs.cd)
    chi = dyson.calculate_vchi_symm(direction=axis, modified=MOLECULE)[1]
    return dyson.wblocks.all_gather(np.einsum('wGG->wG', chi))


def f_sum(loss):
    """Electrons counted by the f-sum rule: V / (2 pi^2 a) int w L(w) dw with e^2 = 14.3996 eV A, hbar^2/m = 7.61996 eV A^2."""
    return volume * trapezoid(w * loss.T, w) / (2 * np.pi**2 * 14.3996448 * 7.61996424)


progress(1, STEPS, 'Response at long wavelength')
chi0 = df.get_chi0([0, 0, 0])
out = {{'w': w.tolist(), 'eta': ETA, 'scissor': SCISSOR, 'molecule': MOLECULE, 'nbands': NBANDS, 'ecut': ECUT_RESPONSE, 'kernels': {{}}}}
for kernel in KERNELS:
    if kernel == 'BSE':
        continue
    name = kernel
    if kernel == 'LR':                # long-range kernel -alpha/q^2, strength from the dielectric constant (Botti et al., Phys. Rev. B 69, 155112 (2004))
        eps = np.mean([out['kernels']['RPA'][a]['eps1'][0] for a in out['kernels']['RPA']])
        out['alpha'] = {alpha} or float(max(0.0, 4.615 / eps - 0.213))
        name = f"LR{{out['alpha']:.4f}}"
    out['kernels'][kernel] = {{}}
    for axis in {axes}:
        c = respond(chi0, name, axis)[:, 0]
        if MOLECULE:                  # polarisability in A^3
            a = -c * volume / (4 * np.pi)
            out['kernels'][kernel][axis] = {{'alpha1': a.real.tolist(), 'alpha2': a.imag.tolist(), 'f_sum': float(f_sum(-c.imag))}}
        else:
            eps = 1 / (1 + c)
            out['kernels'][kernel][axis] = {{'eps1': eps.real.tolist(), 'eps2': eps.imag.tolist(), 'elf': (-c.imag).tolist(), 'f_sum': float(f_sum(-c.imag))}}
    save(tddft=out)
'''

FULL = """
# ---- the loss function at every momentum q + G: what dark-matter scattering rates are made of
qs, weights = calc.get_ibz_k_points(), calc.get_k_point_weights()
b = 2 * np.pi * np.linalg.inv(atoms.cell[:]).T
table = {{'w': w, 'q': [], 'weight': []}}
names = [n for n in KERNELS if n in ('RPA', 'ALDA')]
rotations = [np.linalg.inv(atoms.cell[:]) @ U @ atoms.cell[:] for U in calc.wfs.kd.symmetry.op_scc]
if not np.allclose([R @ R.T for R in rotations], np.eye(3), atol=1e-4):
    raise ValueError('the symmetry operations are not rotations')
table['ops'] = np.array(rotations)      # W(R q) = W(q) for each of these
table.update({{n: [] for n in names}})
for i, q in enumerate(qs):
    progress(2 + i, STEPS, f'Loss function at momentum {{i + 1}} of {{len(qs)}}')
    chi = chi0 if np.allclose(q, 0) else df.get_chi0(q)
    Q = chi.qpd.get_reciprocal_vectors(add_q=True) / 0.529177210903
    table['q'].append(Q)
    table['weight'].append(np.full(len(Q), weights[i]))
    for n in names:
        table[n].append(-respond(chi, n).imag.T)
    if world.rank == 0:
        np.savez_compressed('loss_q.tmp.npz', **{{k: v if k in ('w', 'ops') else np.concatenate(v).astype('f4') for k, v in table.items()}})
        os.replace('loss_q.tmp.npz', 'loss_q.npz')
Q, m = np.linalg.norm(np.concatenate(table['q']), axis=1), np.concatenate(table['weight'])
check = {{}}
for n in names:                       # the f-sum rule holds for every kernel: a large drop against RPA means the kernel failed
    s = f_sum(np.concatenate(table[n]).T)
    check[n] = [[float(a), float(np.average(s[k], weights=m[k]))] for a in np.arange(0.5, Q.max(), 0.5) if (k := (Q > a - 0.25) & (Q <= a + 0.25)).any()]
out['momenta'] = {{'qmax': float(Q.max()), 'n': len(Q), 'f_sum': check, 'done': True}}
save(tddft=out)
"""

BSE = '''
# ---- electrons and holes that attract each other: the Bethe-Salpeter equation with a statically screened interaction
from ase.parallel import broadcast
from ase.units import Bohr, Hartree
from gpaw.response.bse import BSE
progress(STEPS - 1, STEPS, 'Bethe-Salpeter equation')
wb = np.linspace(0, {top:g}, {points})
LOOK = 80                                      # look at this many of the lowest pairs one by one
AXES = {axes}
out['kernels']['BSE'] = {{'w': wb.tolist()}}


def pairs_along(axis, solved=None):
    """The equation for light polarised along x, y or z. Only the brightness depends on the direction: `solved` hands over energies and states."""
    bse = BSE('gs.gpw', ecut={ecut:g}, valence_bands={nv}, conduction_bands={nc}, nbands=NBANDS, eshift=SCISSOR, direction='xyz'.index(axis), mode='BSE',
              {truncation}txt='bse.txt' if solved is None else f'bse_{{axis}}.txt')
    if solved is not None:
        bse.add_direct_kernel = lambda *args: None
        bse.diagonalize_bse_matrix = lambda matrix: solved.eig_data
    return bse


first = None
for axis in AXES:
    bse = pairs_along(axis, first)
    first = first or bse
    eps = np.asarray(bse.get_dielectric_function(w_w=wb, eta=ETA, filename=None)[1])
    out['kernels']['BSE'][axis] = {{'eps1': eps.real.tolist(), 'eps2': eps.imag.tolist(), 'elf': (-1 / eps).imag.tolist()}}
    save(tddft=out)
    bse.write_excitons(f'excitons_{{axis}}.npz', neigenvectors=LOOK)


# ---- the pairs one by one: energy, brightness, and the states they are made of
def valleys(share, k):
    """Number of separate places in momentum space where a pair lives: groups of neighbouring k-points with more than half the largest share."""
    N = np.array(KPTS)
    left = {{tuple(int(v) for v in q) for q in np.rint((k - k[0]) * N)[share > share.max() / 2] % N}}
    count = 0
    while left:
        count, group = count + 1, [left.pop()]
        while group:
            q = np.array(group.pop())
            near = {{tuple(int(v) for v in (q + d) % N) for d in np.array(list(np.ndindex(3, 3, 3))) - 1}} & left
            left -= near
            group += near
    return count


def one_by_one(files):
    E, A = files[0]['omega_T'].real, abs(files[0]['A_TKvc']) ** 2                 # A: [pair, k-point, filled band, empty band]
    k, top, found, n = files[0]['k_Kc'], int(files[0]['val_v'].max()), [], 0
    # oscillator strength: how many electrons take part, for light along each direction
    f = np.array([2 * E * abs(x['weight_T']) for x in files]) * atoms.get_volume() / Bohr**3 / (4 * np.pi * Hartree**2)
    while n < len(A):
        m = n + 1
        while m < len(E) and E[m] - E[m - 1] < 0.002:                               # equal energies belong together
            m += 1
        if m > len(A) and found:                                                    # only part of this group is in the list
            break
        a = A[n:m].mean(axis=0)
        share = a.sum(axis=(1, 2))                                                  # of each k-point
        K, v, c = np.unravel_index(np.argmax(a), a.shape)
        found.append({{'E': float(E[n:m].mean()), 'count': m - n, 'f': f[:, n:m].sum(axis=1).tolist(), 'points': float(share.sum() ** 2 / (share**2).sum()),
                      'valleys': valleys(share, k), 'k': (k[K] - np.rint(k[K])).round(5).tolist(),
                      'from': int(files[0]['val_v'][v]) - top, 'to': int(files[0]['con_c'][c]) - top - 1}})
        n = m
    return {{'list': found, 'edge': gap['direct_gap'] + (SCISSOR or 0), 'layer': not all(atoms.pbc)}}


if world.rank == 0:
    out['excitons'] = one_by_one([np.load(f'excitons_{{axis}}.npz') for axis in AXES])
out = broadcast(out, 0)
save(tddft=out)
'''


STATES = """
# ---- excited states one by one, bright and dark: the Casida equation in the space of filled -> empty orbitals (singlets, local kernel)
from gpaw.lrtddft import LrTDDFT
progress(STEPS - 1, STEPS, 'Excited states one by one')
nocc = int(round(nel / 2))
last = nocc + {virtual} - 1                 # highest empty orbital used
box = atoms.copy()
box.pbc = False
fd = GPAW(mode='fd', h=0.22, xc=XC, nbands=last + 8, convergence={{'density': 1e-5, 'bands': last + 2}}, symmetry='off', legacy_gpaw=True, txt='states.txt')
box.calc = fd
box.get_potential_energy()
levels = fd.get_eigenvalues()
start = int(np.argmax(levels[:nocc] > levels[nocc - 1] - {depth:g}))         # filled orbitals this close (eV) to the highest one take part
states = LrTDDFT(fd, xc='LDA', restrict={{'istart': start, 'jend': last}}, txt='casida.txt')
states.diagonalize()


def orbital(i):
    d = i - nocc
    return 'H' + (f'-{{-1 - d}}' if d < -1 else '') if d < 0 else 'L' + (f'+{{d}}' if d else '')


strength = [float(x.get_oscillator_strength()[0]) for x in states]
listed = set(range(min({number}, len(strength)))) | {{int(i) for i in np.argsort(strength)[-6:]}}       # the lowest states and the brightest ones
rows = []
for n in sorted(listed):
    x = states[n]
    f = np.asarray(x.f) ** 2
    main = [k for k in np.argsort(-f)[:3] if f[k] > 0.1 * f.max()]
    rows.append({{'E': float(x.get_energy() * 27.211386), 'f': strength[n],
                 'text': ', '.join(f'{{orbital(x.kss[int(k)].i)}} -> {{orbital(x.kss[int(k)].j)}} ({{100 * f[k] / f.sum():.0f}} %)' for k in main)}})
save(casida=sorted(rows, key=lambda x: x['E']), orbital_energies=(levels - levels[nocc - 1])[start:last + 1].tolist())
"""


RESPONSE_GB = 2.5  # the largest response matrix used without asking; the peak is about three times this


def response_size(s, o, eta, top, mol, usual=60.0):
    """Cutoff of the response (eV), the energy where the frequency spacing has doubled (eV), and the size of chi0 (GB).

    chi0 holds (plane waves)^2 x frequencies complex numbers. In a large box the usual cutoff would not fit
    in memory, so it is lowered until the matrix fits, down to 25 eV. A cutoff chosen by the user is kept."""
    omega2 = 8.0 if mol else 15.0
    nw = top / (eta / 2 + (math.sqrt(2) - 1) * eta / 2 / omega2 * top)
    volume = abs(np.linalg.det(np.array(s['cell'], float)))

    def gigabytes(ecut):
        return (volume * (ecut / PLANE) ** 1.5 / (6 * math.pi**2)) ** 2 * nw * 16e-9

    if o.get('ecut_resp'):
        ecut = float(o['ecut_resp'])
    else:
        ecut = usual
        while ecut > 25 and gigabytes(ecut) > RESPONSE_GB:
            ecut -= 5
    return ecut, omega2, gigabytes(ecut)


def attraction_cutoff(s):
    """Cutoff (eV) for the waves of the screened attraction between electron and hole: 100 eV, less in large cells, where about 120 waves are kept.

    Binding energy in LiF at 50, 100, 150 and 200 eV: 2.33, 2.28, 2.17 and 2.13 eV."""
    volume = abs(np.linalg.det(np.array(s['cell'], float)))
    return round(min(100.0, max(40.0, PLANE * (120 * 6 * math.pi**2 / volume) ** (2 / 3))), -1)


def tddft(p, s, o, f, c):
    from .gpaw import _cubic, gap_shift

    mol = is_molecule(s)
    kernels = [
        k for k in o.get('kernels') or ['RPA', 'ALDA'] if not (mol and k in ('LR', 'Bootstrap', 'BSE'))
    ]
    if ('LR' in kernels or 'BSE' in kernels) and 'RPA' not in kernels:
        kernels.insert(0, 'RPA')
    full, bse = bool(o.get('momenta')), 'BSE' in kernels
    states = int(o.get('states') or 0) if mol else 0
    eta, top = float(o.get('eta') or 0.1), float(o.get('omegamax') or (40 if mol else 60))
    ecut, omega2, memory = response_size(s, o, eta, top, mol)
    axes = ['x', 'y', 'z'] if mol or not _cubic(s) else ['x']
    q = math.sqrt(ecut / PLANE)
    steps = f'2 + {"len(calc.get_ibz_k_points())" if full else 0} + {int(bse) + (states > 0)}'
    flat = S.vacuum_axis(S.from_dict(s)) if bse else None
    text = (
        ''
        if flat is None
        else f'atoms.pbc = {[i != flat for i in range(3)]}   # one layer: the electron-hole attraction must not reach the copies of it above and below\n'
    )
    text += c['ground']('1', forces=False) + f'\n\nNBANDS, STEPS = {c["nbands"]}, {steps}\n'
    text += RESPONSE.format(
        kernels=kernels,
        scissor=gap_shift({k: v for k, v in o.items() if not (mol and k == 'gap_target')}),
        eta=eta,
        omegamax=top,
        omega2=omega2,
        nblocks='world.size' if mol or memory > 0.8 else 1,
        memory=memory,
        ecut=ecut,
        qmax=q,
        qkev=q * 1.97327,
        molecule=mol,
        alpha=float(o.get('alpha') or 0),
        axes=axes,
    )
    if full:
        text += FULL.format()
    if states:
        text += STATES.format(
            number=states, virtual=int(o.get('virtual') or max(8, states)), depth=float(o.get('depth') or 4)
        )
    if bse:
        text += BSE.format(
            top=float(o.get('bse_max') or max(15.0, float(o.get('gap_target') or 0) + 8)),
            points=601,
            axes=axes,
            ecut=float(o.get('bse_ecut') or attraction_cutoff(s)),
            nv=int(o.get('bse_valence') or 4),
            nc=int(o.get('bse_conduction') or 4),
            truncation="truncation='2D', q0_correction=True, " if flat is not None else '',
        )
    return text


# ---------------------------------------------------------------- Wannier functions
WANNIER_BANDS = """
if abs(nel - 2 * NOCC) > 1e-6:
    raise ValueError(f'{{nel:g}} electrons in this calculation, but the input was made for {{2 * NOCC}}')

# ---- bands along the standard path, to compare the Wannier interpolation with
progress(1, 3, 'Bands along the path')
path = atoms.cell.bandpath({path}npoints={npoints})
x, ticks, labels = path.get_linear_kpoint_axis()
SHOW = max(FIRST + NUM_BANDS, NOCC + 4)
b = calc.fixed_density(kpts=path.kpts, symmetry='off', nbands=SHOW + 6, convergence={{'bands': SHOW}}, txt='bands.txt')
ep = np.array([[b.get_eigenvalues(kpt=i)[:SHOW] for i in range(len(path.kpts))]])
save(gap_path=edges(ep, path.kpts, nel, fermi_level(calc), 2),
     bands={{'x': x.tolist(), 'ticks': [[float(a), l] for a, l in zip(ticks, labels)], 'e': ep.tolist(), 'kpts': path.kpts.tolist(), 'electrons_per_band': 2}})

# ---- Bloch states on the full k-point grid
progress(2, 3, 'Bloch states on the full grid')
points = [[i / GRID[0], j / GRID[1], k / GRID[2]] for i in range(GRID[0]) for j in range(GRID[1]) for k in range(GRID[2])]
g = calc.fixed_density(kpts=points, symmetry='off', nbands=SHOW + 6, convergence={{'bands': SHOW}}, txt='grid.txt')
E = np.array([g.get_eigenvalues(kpt=i)[:SHOW] for i in range(len(points))])
window = windows(E, NOCC, NUM_WANN, NUM_BANDS, FIRST, FROZ_MAX)
g.write('grid.gpw', 'all')
save(window=window)
if world.rank == 0:
    write_win('wannier.win', atoms.cell[:], atoms.get_chemical_symbols(), atoms.get_scaled_positions(), GRID, points, NUM_WANN, NUM_BANDS, window, ORBITALS, keep=KEEP)
    with open('wannier.eig', 'w') as f:
        for i in range(len(points)):
            for n in range(NUM_BANDS):
                f.write(f'{{n + 1}} {{i + 1}} {{E[i, FIRST + n]:.12f}}\\n')
"""

OVERLAPS = '''"""{title}: overlaps and starting orbitals for wannier90, from the Bloch states in grid.gpw. Written by DFT Studio.

Run after calc.py and `wannier90.x -pp wannier` (which lists the neighbouring k-points in wannier.nnkp):   gpaw python overlaps.py"""
import functools
import glob
import json
import os
import re

import numpy as np
from ase.units import Bohr, Ha
from gpaw import GPAW
from gpaw.sphere.spherical_harmonics import Y
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline
from scipy.linalg import qr
from scipy.special import erfc, spherical_jn

FIRST, NUM_BANDS, NUM_WANN = {first}, {num_bands}, {num_wann}       # the first band used, how many bands, how many Wannier functions
ECUT = {ecut} / Ha                                # plane-wave cutoff
START = {start!r}                                 # 'atoms': from the valence orbitals of the atoms; 'bands': from the states themselves (SCDM)
ORBITALS = {orbitals}                                 # also write the wavefunctions, so that wannier90 can draw the orbitals

{found}with open('results.json') as f:
    window = json.load(f)['window']
calc = GPAW('grid.gpw', txt=None)
kpts, wfs, spos = calc.get_bz_k_points(), calc.wfs, calc.get_atoms().get_scaled_positions()
nk, cell, volume = len(kpts), calc.get_atoms().cell[:], calc.get_atoms().get_volume()
E = np.array([calc.get_eigenvalues(kpt=k)[FIRST:FIRST + NUM_BANDS] for k in range(nk)])

# smooth wavefunctions u(r) = exp(-ikr) psi(r) on the grid, and the projections that carry the PAW correction near each atom
u, P = [], []
for k in range(nk):
    u.append(np.array([calc.get_pseudo_wave_function(band=n, kpt=k, periodic=True) for n in range(FIRST, FIRST + NUM_BANDS)], complex))
    P.append(np.asarray(wfs.collect_projections(k, 0))[FIRST:FIRST + NUM_BANDS])
shape = u[0].shape[1:]
dv = volume / np.prod(shape)
frac = np.stack(np.meshgrid(*[np.arange(n) / n for n in shape], indexing='ij'), -1)
dO, atom = np.zeros((P[0].shape[1],) * 2), np.zeros(P[0].shape[1], int)
i = 0
for a, setup in enumerate(wfs.setups):
    dO[i:i + setup.ni, i:i + setup.ni] = setup.dO_ii
    atom[i:i + setup.ni] = a
    i += setup.ni

# ---- overlaps M_mn = <u_mk | u_n,k+b> between neighbouring k-points
with open('wannier.nnkp') as f:
    text = f.read()
rows = re.search(r'begin nnkpts\\s+(\\d+)\\n(.*?)end nnkpts', text, re.S)
pairs = np.array([[int(v) for v in line.split()] for line in rows[2].strip().splitlines()])
with open('wannier.mmn', 'w') as f:
    f.write(f'GPAW\\n{{NUM_BANDS}} {{nk}} {{int(rows[1])}}\\n')
    for k1, k2, *G in pairs:
        phase = np.exp(-2j * np.pi * (frac @ np.array(G)))
        M = np.einsum('mxyz,nxyz->mn', u[k1 - 1].conj(), u[k2 - 1] * phase, optimize=True) * dv
        shift = kpts[k2 - 1] + np.array(G) - kpts[k1 - 1]             # the projections belong to psi = exp(ikr) u, so the whole step b counts
        M += P[k1 - 1].conj() @ (dO * np.exp(-2j * np.pi * (spos[atom] @ shift))) @ P[k2 - 1].T
        f.write('%d %d %d %d %d\\n' % (k1, k2, *G))
        f.write(''.join(f'{{v.real:.12f}} {{v.imag:.12f}}\\n' for v in M.T.ravel()))

# ---- starting orbitals
def atomic():
    """The shells filled in the free atoms (and the 4f shell), without the deepest if there are too many: [(atom, number)]. None: the numbers do not fit."""
    shells = sorted(
        (e, a, j)
        for a, setup in enumerate(wfs.setups)
        for j, (n, l, f, e) in enumerate(zip(setup.n_j, setup.l_j, setup.data.f_j, setup.data.eps_j))
        if n > 0 and (f > 0 or (n, l) == (4, 3))
    )
    size = [2 * wfs.setups[a].l_j[j] + 1 for e, a, j in shells]
    while sum(size) > NUM_WANN:
        shells.pop(0)
        size.pop(0)
    return sorted(s[1:] for s in shells) if sum(size) == NUM_WANN else None


def bessel(r, f, l):
    """The integral of r^2 j_l(q r) f(r) for every q up to the plane-wave cutoff, as a smooth function of q (atomic units)."""
    q = np.linspace(0, np.sqrt(2 * ECUT) * 1.001, 800)
    return CubicSpline(q, [simpson(r**2 * f * spherical_jn(l, x * r), x=r) for x in q])


@functools.lru_cache(None)
def radial(symbol, kind, j):
    """The transform of an orbital of the free atom (its smooth part) or of a PAW projector, and the angular momentum."""
    setup = next(s for s in wfs.setups if s.symbol == symbol)
    if kind == 'orbital':
        r, l = setup.data.rgd.r_g, setup.l_j[j]
        return bessel(r, setup.data.phit_jg[j], l), l
    p = setup.pt_j[j]
    r, l = np.linspace(0, p.get_cutoff(), 2001), p.get_angular_momentum_number()
    return bessel(r, np.array([p(x) for x in r[:-1]] + [0.0]) * r**l, l), l


def waves(kind, functions, K):
    """Functions on the atoms, [(atom, number)], as plane waves of momentum K[G, 3]: [function, G].

    GPAW folds the atoms into the cell, and its projections refer to those places. The orbitals stay where the atoms are, next to the origin: a place
    more than half a cell times the number of k-points away means another one to wannier90."""
    place = calc.get_atoms().positions if kind == 'orbital' else spos @ cell
    q = np.linalg.norm(K, axis=1)
    n = K / np.where(q > 1e-9, q, 1)[:, None]
    out = []
    for a, j in functions:
        f, l = radial(wfs.setups[a].symbol, kind, j)
        x = 4 * np.pi / np.sqrt(volume / Bohr**3) * (-1j) ** l * f(q) * np.exp(-1j * K @ (place[a] / Bohr))
        out += [x * Y(l * l + m, *n.T) for m in range(2 * l + 1)]
    return np.array(out)


def overlaps_with_atoms(k):
    """<state | orbital> at one k-point for the orbitals of the free atoms, made orthogonal to each other in the most even way (Loewdin)."""
    G = np.stack(np.meshgrid(*[np.fft.fftfreq(n, 1 / n) for n in shape], indexing='ij'), -1).reshape(-1, 3)
    K = (G + kpts[k]) @ (2 * np.pi * np.linalg.inv(cell).T) * Bohr
    use = (K**2).sum(axis=1) / 2 <= ECUT
    c = np.fft.fftn(u[k], axes=(1, 2, 3)).reshape(NUM_BANDS, -1)[:, use] * np.sqrt(volume) / np.prod(shape)
    phi = waves('orbital', chosen, K[use])
    Q = waves('projector', [(a, j) for a, s in enumerate(wfs.setups) for j in range(len(s.pt_j))], K[use]).conj() @ phi.T
    e, v = np.linalg.eigh(phi.conj() @ phi.T + Q.conj().T @ dO @ Q)
    return (c.conj() @ phi.T + P[k].conj() @ dO @ Q) @ (v / np.sqrt(e)) @ v.conj().T


chosen = atomic() if START == 'atoms' else None
if chosen is None:
    # from the density matrix itself (SCDM): pick the grid points where the states at Gamma are most independent
    occupation = np.ones_like(E) if window['isolated'] else 0.5 * erfc((E - window['scdm_mu']) / window['scdm_sigma'])
    gamma = int(np.argmin(np.linalg.norm(kpts, axis=1)))
    psi = occupation[gamma][:, None] * u[gamma].reshape(NUM_BANDS, -1).conj()
    columns = qr(psi, mode='r', pivoting=True)[1][:NUM_WANN]
    where = frac.reshape(-1, 3)[columns]


def start(k):
    """<state | starting orbital> at one k-point: [band, orbital]."""
    if chosen is not None:
        return overlaps_with_atoms(k)
    return occupation[k][:, None] * u[k].reshape(NUM_BANDS, -1)[:, columns].conj() * np.exp(-2j * np.pi * (where @ kpts[k])) * np.sqrt(dv)


with open('wannier.amn', 'w') as f:
    f.write(f'Studio\\n{{NUM_BANDS}} {{nk}} {{NUM_WANN}}\\n')
    for k in range(nk):
        A = start(k)
        for m in range(NUM_WANN):
            f.write(''.join(f'{{n + 1}} {{m + 1}} {{k + 1}} {{A[n, m].real:.12f}} {{A[n, m].imag:.12f}}\\n' for n in range(NUM_BANDS)))

# ---- wavefunctions for drawing (Fortran unformatted records)
if ORBITALS:
    def record(f, data):
        n = np.array([data.nbytes], np.int32)
        n.tofile(f)
        data.tofile(f)
        n.tofile(f)

    for k in range(nk):
        with open(f'UNK{{k + 1:05d}}.1', 'wb') as f:
            record(f, np.array([*shape, k + 1, NUM_BANDS], np.int32))
            for n in range(NUM_BANDS):
                record(f, u[k][n].astype(np.complex128).ravel(order='F'))
print('overlaps written:', len(pairs), 'pairs of k-points,', NUM_BANDS, 'bands, start from the', 'bands' if chosen is None else 'atoms')

{settle}
'''


def wannier(p, s, o, f, c):
    valence = gpaw_inner.valence(f)
    n = W.plan(c['job'], sum(valence[a[0]] for a in s['atoms']), valence)
    c['plan'].update(n)
    head = (
        f'\n\n# ---- Wannier functions: what goes in\nNUM_WANN, NUM_BANDS = {n["num_wann"]}, {n["num_bands"]}\nFIRST, NOCC = {n["first"]}, {n["nocc"]}                      # lowest bands left out, filled bands\n'
        f'GRID = {tuple(n["grid"])}                       # k-points for the Bloch states (no symmetry used)\nFROZ_MAX = {n["froz_max"]}                      # eV above the valence band top; None: chosen from the bands\nORBITALS = {n["orbitals"]}\nKEEP = {n["keep"]}                      # leave the orbitals on their atoms instead of making them as small as possible\n'
    )
    return (
        c['ground']('3')
        + head
        + W.WINDOWS
        + WANNIER_BANDS.format(
            path=S.path_arguments(S.from_dict(s), o.get('path')), npoints=int(o.get('npoints') or 100)
        )
    )


SETTLE = """

# ---- the states that take part
{settle}


if chosen is not None:
    with open('results.json') as f:
        results = json.load(f)
    results['window'] = settle(results['window'], fixed={fixed})
    with open('results.json', 'w') as f:
        json.dump(results, f)
"""


def overlaps(job, plan, inner=False):
    """inner: calc.py made PAW datasets of its own."""
    return OVERLAPS.format(
        title=job['name'],
        found=gpaw_inner.FOUND if inner else '',
        ecut=float(job['params']['ecut']),
        settle=SETTLE.format(settle=W.SETTLE.strip('\n'), fixed=plan['froz_max'] is not None),
        **{k: plan[k] for k in ('first', 'num_bands', 'num_wann', 'orbitals', 'start')},
    )
