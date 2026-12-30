"""C6H6 tddft: excitations (tddft, bse) with GPAW and PBE. Written by DFT Studio.

Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py
Text output goes to gpaw.txt, numbers to results.json.
"""

import json
import os
import time

import numpy as np
from ase import Atoms
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world

# ---- settings
XC = 'PBE'
ECUT = 400                    # plane-wave cutoff, eV
KPTS = (1, 1, 1)              # k-points along each reciprocal vector
SMEARING = 0.01               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-05, 'bands': 284}
EXTRA = {'nbands': 307}

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

# ---- structure: cell vectors in Angstrom, positions as fractions of them
atoms = Atoms(['C'] * 6 + ['H'] * 6, pbc=True,
    cell=[[11.29957400, 0.00000000, 0.00000000],
         [0.00000000, 11.96472000, 0.00000000],
         [0.00000000, 0.00000000, 7.00000000]],
    scaled_positions=[[0.50000000, 0.61661351, 0.50000000],
         [0.60693500, 0.55830676, 0.50000000],
         [0.60693500, 0.44169324, 0.50000000],
         [0.50000000, 0.38338649, 0.50000000],
         [0.39306500, 0.44169324, 0.50000000],
         [0.39306500, 0.55830676, 0.50000000],
         [0.50000000, 0.70747330, 0.50000000],
         [0.69025381, 0.60373665, 0.50000000],
         [0.69025381, 0.39626335, 0.50000000],
         [0.50000000, 0.29252670, 0.50000000],
         [0.30974619, 0.39626335, 0.50000000],
         [0.30974619, 0.60373665, 0.50000000]])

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


def calculator(**kw):
    """A GPAW calculator with the settings above; keyword arguments override them."""
    p = dict(mode=PW(ECUT, force_complex_dtype=True), xc=XC, kpts={'size': KPTS, 'gamma': True}, occupations=FermiDirac(SMEARING), convergence=dict(CONVERGENCE), txt='gpaw.txt')
    p.update(EXTRA)
    p.update(kw)
    return GPAW(**p)


def attach(at, **kw):
    """Give `at` a calculator and return the plain GPAW object."""
    calc = calculator(**kw)
    at.calc = DISPERSION(calc)
    return calc


def eigenvalues(calc):
    """Band energies e[spin, k, band] (eV) and the k-points (fractions of the reciprocal vectors)."""
    k = calc.get_ibz_k_points()
    e = [[calc.get_eigenvalues(kpt=i, spin=s) for i in range(len(k))] for s in range(calc.get_number_of_spins())]
    n = min(len(x) for r in e for x in r)
    return np.array([[x[:n] for x in r] for r in e]), np.array(k)


def edges(e, k, nel, ef, per_band):
    """Band edges. per_band: electrons a band can hold (2, or 1 for one spin channel or with spin-orbit).
    Without spin polarisation bands are counted, so overlapping bands give a negative gap. With it, states below the Fermi level are."""
    if e.shape[0] == 1 and abs(nel / per_band - round(nel / per_band)) < 1e-3:
        n = int(round(nel / per_band))
        v, c = e[:, :, :n], e[:, :, n:]
    else:
        count = (e < ef).sum(axis=2)
        if (count != count[:, :1]).any():
            return {'metal': True, 'gap': 0.0, 'fermi': float(ef)}
        v = np.where(e < ef, e, -np.inf)
        c = np.where(e >= ef, e, np.inf)
    iv = np.unravel_index(np.argmax(v), v.shape)
    ic = np.unravel_index(np.argmin(c), c.shape)
    direct = float((c.min(axis=2).min(axis=0) - v.max(axis=2).max(axis=0)).min())
    return {'metal': bool(c[ic] - v[iv] < 1e-3), 'gap': float(c[ic] - v[iv]), 'direct_gap': direct, 'vbm': float(v[iv]), 'cbm': float(c[ic]), 'k_vbm': np.round(k[iv[1]], 5).tolist(),
            'k_cbm': np.round(k[ic[1]], 5).tolist(), 'direct': bool(np.allclose(k[iv[1]], k[ic[1]], atol=1e-4)), 'fermi': float(ef)}


# ---- ground state
progress(0, 1, 'Self-consistent ground state')
calc = attach(atoms)
energy = atoms.get_potential_energy()
nel = calc.get_number_of_electrons()
nspin = calc.get_number_of_spins()
e, k = eigenvalues(calc)
gap = edges(e, k, nel, calc.get_fermi_level(), 3 - nspin)
save(energy_eV=float(energy), nelectrons=float(nel), gap=gap, nk_ibz=len(k))

NBANDS, STEPS = 284, 2 + len(calc.get_ibz_k_points()) + 1

# ---- excitations: linear-response time-dependent DFT
#   chi = chi0 + chi0 (v + f_xc) chi          chi0: independent electrons, v: Coulomb repulsion, f_xc: exchange-correlation kernel
# Every kernel uses the same chi0, so comparing them costs almost nothing. RPA leaves f_xc out.
from gpaw.response import fxc_kernels
from gpaw.response.coulomb_kernels import CoulombKernel
from gpaw.response.density_kernels import DensityXCKernel
from gpaw.response.df import Chi0DysonEquations, DielectricFunction

KERNELS = ['RPA', 'ALDA']
SCISSOR = 0                      # eV added to every empty band (to correct the gap)
ETA = 0.1                          # broadening, eV
OMEGA_MAX = 40                    # highest energy, eV
ECUT_RESPONSE = 50                # eV; momenta up to 3.62 per Angstrom (7.1 keV)
MOLECULE = True                    # one molecule: no images, no macroscopic field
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
df = DielectricFunction('gs.gpw', frequencies={'type': 'nonlinear', 'domega0': ETA / 2, 'omega2': 8, 'omegamax': OMEGA_MAX}, eta=ETA, ecut=ECUT_RESPONSE,
                        nbands=NBANDS, eshift=SCISSOR, nblocks=world.size, txt='response.txt')   # response matrix: about 2.4 GB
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


made = {}


def respond(chi0, kernel, axis='x'):
    """Diagonal of sqrt(v) chi sqrt(v): [frequency, G]. Minus its imaginary part is the energy-loss function at the momentum q + G."""
    if kernel not in made:
        made[kernel] = make_kernel(kernel)
    dyson = Chi0DysonEquations(chi0, CoulombKernel.from_gs(df.gs, truncation='0D' if MOLECULE else None), made[kernel], df.gs.cd)
    chi = dyson.calculate_vchi_symm(direction=axis, modified=MOLECULE)[1]
    return dyson.wblocks.all_gather(np.einsum('wGG->wG', chi))


def f_sum(loss):
    """Electrons counted by the f-sum rule: V / (2 pi^2 a) int w L(w) dw with e^2 = 14.3996 eV A, hbar^2/m = 7.61996 eV A^2."""
    return volume * np.trapezoid(w * loss.T, w) / (2 * np.pi**2 * 14.3996448 * 7.61996424)


progress(1, STEPS, 'Response at long wavelength')
chi0 = df.get_chi0([0, 0, 0])
out = {'w': w.tolist(), 'eta': ETA, 'scissor': SCISSOR, 'molecule': MOLECULE, 'nbands': NBANDS, 'ecut': ECUT_RESPONSE, 'kernels': {}}
for kernel in KERNELS:
    if kernel == 'BSE':
        continue
    name = kernel
    if kernel == 'LR':                # long-range kernel -alpha/q^2, strength from the dielectric constant (Botti et al., Phys. Rev. B 69, 155112 (2004))
        eps = np.mean([out['kernels']['RPA'][a]['eps1'][0] for a in out['kernels']['RPA']])
        out['alpha'] = 0.0 or float(max(0.0, 4.615 / eps - 0.213))
        name = f"LR{out['alpha']:.4f}"
    out['kernels'][kernel] = {}
    for axis in ['x', 'y', 'z']:
        c = respond(chi0, name, axis)[:, 0]
        if MOLECULE:                  # polarisability in A^3
            a = -c * volume / (4 * np.pi)
            out['kernels'][kernel][axis] = {'alpha1': a.real.tolist(), 'alpha2': a.imag.tolist(), 'f_sum': float(f_sum(-c.imag))}
        else:
            eps = 1 / (1 + c)
            out['kernels'][kernel][axis] = {'eps1': eps.real.tolist(), 'eps2': eps.imag.tolist(), 'elf': (-c.imag).tolist(), 'f_sum': float(f_sum(-c.imag))}
    save(tddft=out)

# ---- the loss function at every momentum q + G: what dark-matter scattering rates are made of
qs, weights = calc.get_ibz_k_points(), calc.get_k_point_weights()
b = 2 * np.pi * np.linalg.inv(atoms.cell[:]).T
table = {'w': w, 'q': [], 'weight': []}
names = [n for n in KERNELS if n in ('RPA', 'ALDA')]
rotations = [np.linalg.inv(atoms.cell[:]) @ U @ atoms.cell[:] for U in calc.wfs.kd.symmetry.op_scc]
if not np.allclose([R @ R.T for R in rotations], np.eye(3), atol=1e-4):
    raise ValueError('the symmetry operations are not rotations')
table['ops'] = np.array(rotations)      # W(R q) = W(q) for each of these
table.update({n: [] for n in names})
for i, q in enumerate(qs):
    progress(2 + i, STEPS, f'Loss function at momentum {i + 1} of {len(qs)}')
    chi = chi0 if np.allclose(q, 0) else df.get_chi0(q)
    Q = chi.qpd.get_reciprocal_vectors(add_q=True) / 0.529177210903
    table['q'].append(Q)
    table['weight'].append(np.full(len(Q), weights[i]))
    for n in names:
        table[n].append(-respond(chi, n).imag.T)
    if world.rank == 0:
        np.savez_compressed('loss_q.tmp.npz', **{k: v if k in ('w', 'ops') else np.concatenate(v).astype('f4') for k, v in table.items()})
        os.replace('loss_q.tmp.npz', 'loss_q.npz')
Q, m = np.linalg.norm(np.concatenate(table['q']), axis=1), np.concatenate(table['weight'])
check = {}
for n in names:                       # the f-sum rule holds for every kernel: a large drop against RPA means the kernel failed
    s = f_sum(np.concatenate(table[n]).T)
    check[n] = [[float(a), float(np.average(s[k], weights=m[k]))] for a in np.arange(0.5, Q.max(), 0.5) if (k := (Q > a - 0.25) & (Q <= a + 0.25)).any()]
out['momenta'] = {'qmax': float(Q.max()), 'n': len(Q), 'f_sum': check, 'done': True}
save(tddft=out)

# ---- excited states one by one, bright and dark: the Casida equation in the space of filled -> empty orbitals (singlets, local kernel)
from gpaw.lrtddft import LrTDDFT
progress(STEPS - 1, STEPS, 'Excited states one by one')
nocc = int(round(nel / 2))
last = nocc + 12 - 1                 # highest empty orbital used
box = atoms.copy()
box.pbc = False
fd = GPAW(mode='fd', h=0.22, xc=XC, nbands=last + 8, convergence={'density': 1e-5, 'bands': last + 2}, symmetry='off', legacy_gpaw=True, txt='states.txt')
box.calc = fd
box.get_potential_energy()
levels = fd.get_eigenvalues()
start = int(np.argmax(levels[:nocc] > levels[nocc - 1] - 4))         # filled orbitals this close (eV) to the highest one take part
states = LrTDDFT(fd, xc='LDA', restrict={'istart': start, 'jend': last}, txt='casida.txt')
states.diagonalize()


def orbital(i):
    d = i - nocc
    return 'H' + (f'-{-1 - d}' if d < -1 else '') if d < 0 else 'L' + (f'+{d}' if d else '')


strength = [float(x.get_oscillator_strength()[0]) for x in states]
listed = set(range(min(12, len(strength)))) | {int(i) for i in np.argsort(strength)[-6:]}       # the lowest states and the brightest ones
rows = []
for n in sorted(listed):
    x = states[n]
    f = np.asarray(x.f) ** 2
    main = [k for k in np.argsort(-f)[:3] if f[k] > 0.1 * f.max()]
    rows.append({'E': float(x.get_energy() * 27.211386), 'f': strength[n],
                 'text': ', '.join(f'{orbital(x.kss[int(k)].i)} -> {orbital(x.kss[int(k)].j)} ({100 * f[k] / f.sum():.0f} %)' for k in main)})
save(casida=sorted(rows, key=lambda x: x['E']), orbital_energies=(levels - levels[nocc - 1])[start:last + 1].tolist())

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
