"""Si: gw: quasiparticle gap (gw) with GPAW and PBE. Written by DFT Studio.

Run it anywhere GPAW is installed:   mpirun -n 4 gpaw python calc.py
Text output goes to gpaw.txt, numbers to results.json.
"""

import json
import os
import shutil
import time

import numpy as np
from ase import Atoms
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world
from gpaw.response.g0w0 import G0W0, EXXVXCCalculator
from scipy.ndimage import map_coordinates

# ---- settings
XC = 'PBE'
ECUT = 350                    # plane-wave cutoff, eV
KPTS = (5, 5, 5)              # k-points along each reciprocal vector
SMEARING = 0.02               # Fermi-Dirac width, eV
CONVERGENCE = {'density': 1e-05, 'bands': -4}
EXTRA = {'nbands': -12, 'parallel': {'domain': 1}}

def DISPERSION(calc):
    return calc                                              # no van der Waals correction in this job

# ---- structure: cell vectors in Angstrom, positions as fractions of them
atoms = Atoms(['Si'] * 2, pbc=True,
    cell=[[0.0, 2.7155, 2.7155],
         [2.7155, 0.0, 2.7155],
         [2.7155, 2.7155, 0.0]],
    scaled_positions=[[0.0, 0.0, 0.0],
         [0.25, 0.25, 0.25]])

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
    p = dict(mode=PW(ECUT), xc=XC, kpts={'size': KPTS, 'gamma': True}, occupations=FermiDirac(SMEARING), convergence=dict(CONVERGENCE), txt='gpaw.txt')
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


# ---- ground state
progress(0, 100, 'Self-consistent ground state')
calc = attach(atoms)
energy = atoms.get_potential_energy()
nel = calc.get_number_of_electrons()
nspin = calc.get_number_of_spins()
e, k = eigenvalues(calc)
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
save(energy_eV=float(energy), nelectrons=float(nel), gap=gap, nk_ibz=len(k))

# ---- GW settings
NV, NC = 4, 4                                # filled and empty bands to correct
ECUT_GW = 80                              # plane waves in the screened interaction, eV
BANDS = 83                                # empty states included
EXTRAPOLATE = True                        # to infinite cutoff, from three cutoffs
EVERY_K = True                          # correct every k-point of the grid, or only the band edges
FREQUENCIES = {'ppa': True}                    # plasmon-pole model for the frequency dependence

# ---- the starting point must have a gap: GW corrects it, but cannot open one that is not there
if gap['metal'] or gap['gap'] < 0.02:
    raise ValueError(f"{XC} finds no band gap here (overlap {max(0.0, -gap['gap']):.2f} eV), and one-shot GW needs one to start from")
nocc = int(round(nel / 2))
FIRST, LAST = max(0, nocc - NV), nocc + NC                    # bands to correct: FIRST ... LAST - 1


# ---- the k-points to correct (every one on the grid, or those that matter for the gap)
if EVERY_K:
    points = list(range(len(k)))
else:
    direct = int(np.argmin(e[0, :, nocc] - e[0, :, nocc - 1]))
    points = sorted({int(np.argmax(e[0, :, nocc - 1])), int(np.argmin(e[0, :, nocc])), direct, int(np.argmin(np.linalg.norm(k, axis=1)))})

# ---- empty states: as many bands as there are plane waves below the cutoff of the response
calc.write('ground.gpw', 'all')                               # few bands: enough for the exchange part
progress(1, 100, f'Computing {BANDS} bands')
calc.diagonalize_full_hamiltonian(nbands=BANDS)
calc.write('empty.gpw', 'all')

# ---- G0W0:  E = e + Z <n| Sigma(e) - v_xc |n>,  Sigma = i G W
# 'WS': the bare Coulomb interaction is cut off at the edge of the k-point supercell, as in the exchange part. In silicon this gives with
# 4 x 4 x 4 points what the usual treatment of q = 0 does not reach with 8 x 8 x 8.
if world.rank == 0:                                           # left over from an earlier run, perhaps with other settings
    shutil.rmtree('qcache_gw', ignore_errors=True)
world.barrier()
gw = G0W0('empty.gpw', filename='gw', bands=(FIRST, LAST), kpts=points, ecut=ECUT_GW, ecut_extrapolation=EXTRAPOLATE, integrate_gamma='WS', **FREQUENCIES)
gw.exx_vxc_calculator = EXXVXCCalculator('ground.gpw', world=world, snapshotfile_prefix='gw')
for iq in range(gw.nqpts):                                    # one momentum at a time
    progress(2 + iq, gw.nqpts + 4, f'Screened interaction, momentum {iq + 1} of {gw.nqpts}')
    gw.calculate(qpoints=[iq])
r = gw.calculate()
qp, start, Z = (np.asarray(r[x])[0] for x in ('qp', 'eps', 'Z'))
shift = qp - start                                           # eV
names = {int(np.argmax(e[0, :, nocc - 1])): 'valence band top', int(np.argmin(e[0, :, nocc])): 'conduction band bottom'}
out = {'bands': [FIRST, LAST], 'nocc': nocc, 'ecut': ECUT_GW, 'empty_bands': int(gw.nbands), 'extrapolated': EXTRAPOLATE, 'every_k': EVERY_K, 'points': []}
for i, ik in enumerate(points):
    out['points'].append({'index': ik, 'k': k[ik].tolist(), 'name': names.get(ik, ''), 'dft': start[i].tolist(), 'gw': qp[i].tolist(), 'Z': Z[i].tolist(),
                          **{x: np.asarray(r[x])[0, i].tolist() for x in ('vxc', 'exx', 'sigma')}})
if EXTRAPOLATE:                                               # what the largest cutoff alone would have given
    alone = qp + Z * (np.asarray(r['sigma_eskn'])[-1, 0] - np.asarray(r['sigma'])[0])
    opening = lambda x: x[:, nocc - FIRST:].min() - x[:, :nocc - FIRST].max()
    out['gap_change_extrapolation'] = float(opening(qp) - opening(alone))

# ---- from the corrected states to all bands
# A weight Z outside 0 ... 1 means that the self-energy has a pole near this state (deep valence bands, where plasmons can be excited): its
# energy cannot be trusted and is not used.
good = (Z > 0.4) & (Z < 1.05)
out['bad'] = [[points[i], FIRST + int(n)] for i, n in zip(*np.nonzero(~good))]
m = nocc - FIRST
if not (good[:, m - 1].all() and good[:, m].all()):
    raise ValueError('the self-energy has a pole at the band edges themselves (Z = %s): one-shot GW gives no sound answer here' % np.round(Z[:, m - 1:m + 1], 2).tolist())


def line(x, y):
    """Straight line through the shifts, held constant outside the energies that were computed."""
    slope, middle = np.polyfit(x - x.mean(), y, 1) if np.ptp(x) > 0.2 else (0.0, y.mean())
    return lambda v: middle + slope * (np.clip(v, x.min(), x.max()) - x.mean())


filled = line(start[:, :m][good[:, :m]], shift[:, :m][good[:, :m]])
empty = line(start[:, m:][good[:, m:]], shift[:, m:][good[:, m:]])
miss = np.where(good, shift - np.concatenate([filled(start[:, :m]), empty(start[:, m:])], axis=1), 0.0)      # what the lines miss at each k-point
out['fit'] = {'valence': float(np.sqrt(np.mean(miss[:, :m] ** 2))), 'conduction': float(np.sqrt(np.mean(miss[:, m:] ** 2)))}
table = np.zeros((*KPTS, LAST - FIRST))
if EVERY_K:                                                   # ... on the full grid, to interpolate between the k-points
    for q, ik in zip(calc.get_bz_k_points(), calc.wfs.kd.bz2ibz_k):
        table[tuple(np.round(q * KPTS).astype(int) % KPTS)] = miss[ik]


def corrected(x, kpts):
    """GW energies from DFT energies x[spin, k, band]: the shift is a line in energy, plus what the line misses, interpolated in k."""
    y = np.concatenate([x[..., :nocc] + filled(x[..., :nocc]), x[..., nocc:] + empty(x[..., nocc:])], axis=-1)
    at = (np.asarray(kpts) % 1).T * np.array(KPTS)[:, None]
    for n in range(LAST - FIRST):
        y[:, :, FIRST + n] += map_coordinates(table[..., n], at, order=1, mode='grid-wrap')
    return np.sort(y, axis=-1)


exact = corrected(e, k)[:, :, :LAST]
if not EVERY_K:                                               # where the correction itself was computed, use it
    for i, ik in enumerate(points):
        exact[0, ik, FIRST:LAST] = np.where(good[i], qp[i], exact[0, ik, FIRST:LAST])
save(gw=out, gap_dft=gap, gap=edges(exact, k, nel, calc.get_fermi_level(), 2))

# ---- the bands along the standard path, before and after
progress(98, 100, 'Bands along the path')
fresh = GPAW('ground.gpw', txt=None, parallel={'domain': 1})
path = atoms.cell.bandpath(npoints=120)
x, ticks, labels = path.get_linear_kpoint_axis()
b = fresh.fixed_density(kpts=path.kpts, symmetry='off', nbands=LAST + 8, convergence={'bands': LAST + 2}, txt='bands.txt')
ep = np.array([[b.get_eigenvalues(kpt=i)[:LAST + 2] for i in range(len(path.kpts))]])
eg = corrected(ep, path.kpts)
axis = {'x': x.tolist(), 'ticks': [[float(a), str(l)] for a, l in zip(ticks, labels)], 'kpts': path.kpts.tolist()}
save(bands_dft=dict(axis, e=ep[:, :, :LAST].tolist(), electrons_per_band=2), bands=dict(axis, e=eg[:, :, :LAST].tolist(), electrons_per_band=2),
     gap_path_dft=edges(ep, path.kpts, nel, calc.get_fermi_level(), 2), gap_path=edges(eg, path.kpts, nel, calc.get_fermi_level(), 2))

save(finished=True, wall_s=time.time() - T0)
progress(1, 1, 'Finished')
