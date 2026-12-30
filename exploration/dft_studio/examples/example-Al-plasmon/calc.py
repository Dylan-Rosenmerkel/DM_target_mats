"""Al: Plasmons with GPAW and PBE. Written by DFT Studio.

Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py
Text output goes to gpaw.txt (further calculations: gpaw_2.txt, ...), numbers to results.json.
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
ECUT = 500                    # plane-wave cutoff, eV
KPTS = (16, 16, 16)              # k-points along each reciprocal vector
SMEARING = 0.1               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-06, 'bands': 20}
EMPTY = 0.5                     # empty bands for each atom, besides four
EXTRA = {'nbands': 24}

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

# ---- structure: cell vectors in Angstrom, positions as fractions of them
atoms = Atoms(['Al'], pbc=True,
    cell=[[0.0, 2.025, 2.025],
         [2.025, 0.0, 2.025],
         [2.025, 2.025, 0.0]],
    scaled_positions=[[0.0, 0.0, 0.0]])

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


# ---- ground state
progress(0, 1, 'Self-consistent ground state')
calc = attach(atoms)
energy = atoms.get_potential_energy()
nel = calc.get_number_of_electrons()
nspin = calc.get_number_of_spins()
e, k = eigenvalues(calc)
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
save(energy_eV=float(energy), nelectrons=float(nel), gap=gap, nk_ibz=len(k))

NBANDS, STEPS = 20, 18

# ---- excitations: linear-response time-dependent DFT
#   chi = chi0 + chi0 (v + f_xc) chi          chi0: independent electrons, v: Coulomb repulsion, f_xc: exchange-correlation kernel
# Every kernel uses the same chi0, so comparing them costs almost nothing. RPA leaves f_xc out.
from gpaw.response import fxc_kernels
from gpaw.response.coulomb_kernels import CoulombKernel
from gpaw.response.density_kernels import DensityXCKernel
from gpaw.response.df import Chi0DysonEquations, DielectricFunction

KERNELS = ['RPA', 'ALDA']
SCISSOR = 0
ETA = 0.2                          # broadening, eV
OMEGA_MAX = 60                    # highest energy, eV
ECUT_RESPONSE = 60                # eV; momenta up to 3.97 per Angstrom (7.8 keV)
MOLECULE = False                    # one molecule: no images, no macroscopic field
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
df = DielectricFunction('gs.gpw', frequencies={'type': 'nonlinear', 'domega0': ETA / 2, 'omega2': 15, 'omegamax': OMEGA_MAX}, eta=ETA, ecut=ECUT_RESPONSE,
                        nbands=NBANDS, eshift=SCISSOR, rate=ETA, nblocks=1, txt='response.txt')   # response matrix: about 0.0 GB. rate: the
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


made = {}


def respond(chi0, kernel, axis='x', truncation='0D' if MOLECULE else None):
    """Diagonal of sqrt(v) chi sqrt(v): [frequency, G]. Minus its imaginary part is the energy-loss function at the momentum q + G."""
    if kernel not in made:
        made[kernel] = make_kernel(kernel)
    dyson = Chi0DysonEquations(chi0, CoulombKernel.from_gs(df.gs, truncation=truncation), made[kernel], df.gs.cd)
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
    for axis in ['x']:
        c = respond(chi0, name, axis)[:, 0]
        if MOLECULE:                  # polarisability in A^3
            a = -c * volume / (4 * np.pi)
            out['kernels'][kernel][axis] = {'alpha1': a.real.tolist(), 'alpha2': a.imag.tolist(), 'f_sum': float(f_sum(-c.imag))}
        else:
            eps = 1 / (1 + c)
            out['kernels'][kernel][axis] = {'eps1': eps.real.tolist(), 'eps2': eps.imag.tolist(), 'elf': (-c.imag).tolist(), 'f_sum': float(f_sum(-c.imag))}
    save(tddft=out)

# ---- the same at growing momentum, along straight lines through the points of the k-point grid. Beyond the edge of the zone q + G continues them
LINES = [('111', [1, 1, 1], 16), ('100', [0, 1, 1], 16)]          # name: reciprocal cell vectors to add up, number of steps to the end of this vector
QMAX = 3                            # per Angstrom
TRUNCATION = None                      # '2D': a single layer, whose copies above and below must not take part
b = 2 * np.pi * np.linalg.inv(atoms.cell[:]).T
names = [n for n in KERNELS if n in ('RPA', 'ALDA')]
todo, lines, done = sum(n // 2 for _, _, n in LINES), [], 0
for name, d, n in LINES:
    line = {'name': name, 'step': d, 'q': [], 'loss': {k: [] for k in names}}
    unit = np.array(d) @ b / np.linalg.norm(np.array(d) @ b)
    for j in range(1, n // 2 + 1):
        progress(2 + done, STEPS, f'Loss function at momentum {done + 1} of {todo}')
        chi0 = df.get_chi0([j * x / n for x in d])
        Q = chi0.qpd.get_reciprocal_vectors(add_q=True) / 0.529177210903
        on = np.flatnonzero((np.linalg.norm(Q - np.outer(Q @ unit, unit), axis=1) < 1e-6) & (abs(Q @ unit) < QMAX))
        new = [i for i in on if not any(abs(abs(Q[i] @ unit) - q) < 1e-6 for q in line['q'])]
        for i in new:
            line['q'].append(float(abs(Q[i] @ unit)))
        for k in names:
            loss = -respond(chi0, k, truncation=TRUNCATION).imag[:, new]
            if TRUNCATION:                 # per layer instead of per cell: the potential of a charged sheet is 2 pi / q
                qL = np.array(line['q'][len(line['q']) - len(new):]) * 1.00000000
                loss *= qL / (2 * (1 - np.exp(-qL / 2)))
            line['loss'][k] += np.round(loss.T, 6).tolist()
        done += 1
        save(plasmon={'lines': lines + [line]})
    lines.append(line)

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
