"""Si wannier: overlaps and starting orbitals for wannier90, from the Bloch states in grid.gpw. Written by DFT Studio.

Run after calc.py and `wannier90.x -pp wannier` (which lists the neighbouring k-points in wannier.nnkp):   gpaw python overlaps.py"""
import json
import re

import numpy as np
from gpaw import GPAW
from scipy.linalg import qr
from scipy.special import erfc

FIRST, NUM_BANDS, NUM_WANN = 0, 4, 4       # the first band used, how many bands, how many Wannier functions
ORBITALS = False                                 # also write the wavefunctions, so that wannier90 can draw the orbitals

with open('results.json') as f:
    window = json.load(f)['window']
calc = GPAW('grid.gpw', txt=None)
kpts, wfs, spos = calc.get_bz_k_points(), calc.wfs, calc.get_atoms().get_scaled_positions()
nk, volume = len(kpts), calc.get_atoms().get_volume()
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
rows = re.search(r'begin nnkpts\s+(\d+)\n(.*?)end nnkpts', text, re.S)
pairs = np.array([[int(v) for v in line.split()] for line in rows[2].strip().splitlines()])
with open('wannier.mmn', 'w') as f:
    f.write(f'GPAW\n{NUM_BANDS} {nk} {int(rows[1])}\n')
    for k1, k2, *G in pairs:
        phase = np.exp(-2j * np.pi * (frac @ np.array(G)))
        M = np.einsum('mxyz,nxyz->mn', u[k1 - 1].conj(), u[k2 - 1] * phase, optimize=True) * dv
        shift = kpts[k2 - 1] + np.array(G) - kpts[k1 - 1]             # the projections belong to psi = exp(ikr) u, so the whole step b counts
        M += P[k1 - 1].conj() @ (dO * np.exp(-2j * np.pi * (spos[atom] @ shift))) @ P[k2 - 1].T
        f.write('%d %d %d %d %d\n' % (k1, k2, *G))
        f.write(''.join(f'{v.real:.12f} {v.imag:.12f}\n' for v in M.T.ravel()))

# ---- starting orbitals from the density matrix itself (SCDM): pick the grid points where the states at Gamma are most independent
occupation = np.ones_like(E) if window['isolated'] else 0.5 * erfc((E - window['scdm_mu']) / window['scdm_sigma'])
gamma = int(np.argmin(np.linalg.norm(kpts, axis=1)))
psi = occupation[gamma][:, None] * u[gamma].reshape(NUM_BANDS, -1).conj()
columns = qr(psi, mode='r', pivoting=True)[1][:NUM_WANN]
where = frac.reshape(-1, 3)[columns]
with open('wannier.amn', 'w') as f:
    f.write(f'SCDM\n{NUM_BANDS} {nk} {NUM_WANN}\n')
    for k in range(nk):
        A = occupation[k][:, None] * u[k].reshape(NUM_BANDS, -1)[:, columns].conj() * np.exp(-2j * np.pi * (where @ kpts[k])) * np.sqrt(dv)
        for m in range(NUM_WANN):
            f.write(''.join(f'{n + 1} {m + 1} {k + 1} {A[n, m].real:.12f} {A[n, m].imag:.12f}\n' for n in range(NUM_BANDS)))

# ---- wavefunctions for drawing (Fortran unformatted records)
if ORBITALS:
    def record(f, data):
        n = np.array([data.nbytes], np.int32)
        n.tofile(f)
        data.tofile(f)
        n.tofile(f)

    for k in range(nk):
        with open(f'UNK{k + 1:05d}.1', 'wb') as f:
            record(f, np.array([*shape, k + 1, NUM_BANDS], np.int32))
            for n in range(NUM_BANDS):
                record(f, u[k][n].astype(np.complex128).ravel(order='F'))
print('overlaps written:', len(pairs), 'pairs of k-points,', NUM_BANDS, 'bands')
