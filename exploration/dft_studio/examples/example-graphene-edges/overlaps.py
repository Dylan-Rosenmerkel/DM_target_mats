"""C: overlaps and starting orbitals for wannier90, from the Bloch states in grid.gpw. Written by DFT Studio.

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

FIRST, NUM_BANDS, NUM_WANN = 0, 32, 8       # the first band used, how many bands, how many Wannier functions
ECUT = 500.0 / Ha                                # plane-wave cutoff
START = 'atoms'                                 # 'atoms': from the valence orbitals of the atoms; 'bands': from the states themselves (SCDM)
ORBITALS = False                                 # also write the wavefunctions, so that wannier90 can draw the orbitals

with open('results.json') as f:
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
    f.write(f'Studio\n{NUM_BANDS} {nk} {NUM_WANN}\n')
    for k in range(nk):
        A = start(k)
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
print('overlaps written:', len(pairs), 'pairs of k-points,', NUM_BANDS, 'bands, start from the', 'bands' if chosen is None else 'atoms')



# ---- the states that take part
def settle(window, fixed=False, least=0.02, clear=0.5):
    """Looks at how much of every state the orbitals of the atoms hold (wannier.amn, for orthogonal orbitals), and settles which states take part.

    A free wave in the vacuum next to a layer holds next to nothing of them. States above the gap with less than `least` are left out, or the choice of
    the best subspace would trade antibonding orbitals for such waves: they move behind the others, to energies outside the window. The part that is
    reproduced exactly ends below the first state with less than `clear`, unless its end was chosen by hand (fixed). States of one energy stay together, or
    the orbitals would lose the symmetry of the crystal; the highest ones at every k-point are left out, because their partners may be missing.
    The same idea: Qiao, Pizzi and Marzari, npj Comput. Mater. 9, 208 (2023)."""
    if window['isolated']:
        return window
    with open('wannier.amn') as f:
        title = f.readline()
        nb, nk, nw = (int(v) for v in f.readline().split())
        a = np.loadtxt(f)
    A = np.empty((nk, nw, nb, 2))
    A[a[:, 2].astype(int) - 1, a[:, 1].astype(int) - 1, a[:, 0].astype(int) - 1] = a[:, 3:]
    E = np.loadtxt('wannier.eig')[:, 2].reshape(nk, nb)
    share = (A**2).sum(axis=(1, 3))
    highest = np.zeros(E.shape, bool)
    for k in range(nk):
        group = np.r_[0, np.cumsum(np.diff(E[k]) > 2e-3)]
        share[k] = (np.bincount(group, share[k]) / np.bincount(group))[group]
        highest[k] = group == group[-1]
    out = dict(window)
    low = E[(share < clear) & (E > window['vbm'] + 1e-3)]
    if len(low) and not fixed:
        out['froz_max'] = max(min(window['froz_max'], float(low.min()) - 0.05), window['vbm'] + 1e-3)
    drop = ((share < least) | highest) & (E > out['froz_max'])
    for k in range(nk):                                            # as many as there are orbitals must stay
        best = np.argsort(-share[k], kind='stable')[:nw]
        drop[k, best] = False
    out['left_out'] = float(drop.mean())
    # near 0 where one orbital cannot be made of the states that are there: the antibonding ones lie above the highest band
    held = A[..., 0] + 1j * A[..., 1]
    out['weakest'] = min(float(np.linalg.svd(held[k][:, ~drop[k]], compute_uv=False)[-1]) for k in range(nk))
    top = float(E.max()) + 1
    lines = []
    with open('wannier.win') as f:
        for x in f.read().splitlines():
            if x.startswith('dis_froz_max'):
                x = f"dis_froz_max = {out['froz_max']:.6f}\ndis_win_max = {top:.6f}"
            if not x.startswith('dis_win_max'):
                lines.append(x)
    with open('wannier.win', 'w') as f:
        f.write('\n'.join(lines) + '\n')
    if not drop.any():
        return out

    order = np.argsort(drop, axis=1, kind='stable')
    np.save('order.npy', order)                                    # for spin.py
    E[drop] = top + 1000
    with open('wannier.eig', 'w') as f:
        f.writelines(f'{n + 1} {k + 1} {E[k, order[k, n]]:.12f}\n' for k in range(nk) for n in range(nb))
    with open('wannier.amn', 'w') as f:
        f.write(title + f'{nb} {nk} {nw}\n')
        for k in range(nk):
            f.writelines(f'{n + 1} {m + 1} {k + 1} {x:.12f} {y:.12f}\n' for m in range(nw) for n, (x, y) in enumerate(A[k, m, order[k]]))
    with open('wannier.mmn') as old, open('new.mmn', 'w') as f:    # lines run over the first state, then over the second one
        f.write(old.readline() + old.readline())
        for head in old:
            i, j = (int(v) - 1 for v in head.split()[:2])
            block = np.array([old.readline() for _ in range(nb * nb)], dtype=object).reshape(nb, nb)
            f.write(head)
            f.writelines(block[order[j]][:, order[i]].ravel())
    os.replace('new.mmn', 'wannier.mmn')
    for name in glob.glob('UNK*'):                                 # the wave functions for drawing: Fortran records
        with open(name, 'rb') as f:
            data = f.read()
        records, at = [], 0
        while at < len(data):
            size = 8 + int(np.frombuffer(data, np.int32, 1, at)[0])
            records.append(data[at:at + size])
            at += size
        each = (len(records) - 1) // nb                            # two per state with spin-orbit coupling
        k = int(np.frombuffer(records[0], np.int32, 6)[4]) - 1
        with open(name, 'wb') as f:
            f.write(records[0])
            for n in order[k]:
                f.write(b''.join(records[1 + each * n:1 + each * (n + 1)]))
    return out


if chosen is not None:
    with open('results.json') as f:
        results = json.load(f)
    results['window'] = settle(results['window'], fixed=False)
    with open('results.json', 'w') as f:
        json.dump(results, f)

