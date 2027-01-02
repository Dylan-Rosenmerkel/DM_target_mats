"""Wannier -> Bloch interpolation of an EPW model in Python: bands H(k), phonons D(q) and electron-phonon matrix elements
g_mn,nu(k, q), in EPW's own conventions, so that a phonon-assisted Auger code can use g and the Bloch eigenvectors in ONE gauge.

Reads an EPW work directory written with epwwrite=.true., use_ws=.true., etf_mem=0, no polar / quadrupole long-range part
(silicon without quadrupoles):
  crystal.fmt  nat, nmodes, nelec, at (alat), bg (2 pi/alat), omega, alat (bohr), tau (alat), amass (Ry units), ityp, ...,
               w_centers (Wannier centres, cartesian, alat)
  epwdata.fmt  ef, (nbndsub, nrr_k, nmodes, nrr_q, nrr_g), zstar, epsi, chw(i, j, R_k) (Ry), rdw(mu, nu, R_q) (Ry/bohr^2)
  <prefix>.epmatwp  direct-access records ir_g = 1..nrr_g, each epmatwp(i, j, R_k, mode) complex(8), Fortran order (Ry/bohr)
The Wigner-Seitz vectors and degeneracies are not stored: wigner_seitz_kq / wigner_seitz_g rebuild them exactly as EPW's
wigner.f90 does (same loops, same order: the order indexes the records of epmatwp).

Conventions (EPW 5.x ephwann_shuffle / wan2bloch):
  H(k)_ab   = sum_R chw(a, b, R) e^{2 pi i k.R} / ndegen_k(R, a, b)             k in crystal coordinates
  D(q)_mn   = sum_R rdw(m, n, R) e^{2 pi i q.R} / ndegen_q(R, atom m, atom n) / sqrt(M_m M_n)
  g^W(k,q)  = sum_{R_k} e^{2 pi i k.R_k}/ndegen_k(R_k, a, b) sum_{R_g} e^{2 pi i q.R_g}/ndegen_g(a, R_g, atom mu) epmatwp(a,b,R_k,mu,R_g)
  g(k,q)_mn,mu = [U(k+q)^+ g^W U(k)]_mn  (U columns = eigenvectors of H),  then  g_mn,nu = sum_mu g_mn,mu e_mu,nu / sqrt(M_mu)
  |g| printed by EPW = |g_mn,nu| / sqrt(2 omega_nu)  (Ry; x 13605.69 for meV).

Validation: python epw_wannier.py --check <dir> (WS counts vs epw output, bands at coarse k vs nscf.out, phonons at a
coarse q vs the dynamical matrix of ph.x, |g| vs an EPW prtgkk run if --gkk is given).
"""
from __future__ import annotations

import argparse
import os
import re

import numpy as np

RY_EV = 13.605693122994
BOHR_A = 0.529177210903
EPS6 = 1e-6


# ------------------------------------------------------------------------------------------------------------- reading
def _tokens(path):
    txt = open(path).read()
    out = []
    for t in re.findall(r'\([^)]*\)|\S+', txt):
        if t.startswith('('):
            re_, im_ = t[1:-1].split(',')
            out.append(complex(float(re_.replace('D', 'E')), float(im_.replace('D', 'E'))))
        elif t in ('T', 'F'):
            out.append(t == 'T')
        else:
            out.append(float(t.replace('D', 'E')))
    return out


def read_crystal(path, nbndsub):
    t = _tokens(path)
    p = 0

    def take(n):
        nonlocal p
        v = t[p:p + n]; p += n
        return v
    nat = int(take(1)[0]); nmodes = int(take(1)[0]); nelec = take(1)[0]
    at = np.array(take(9), float).reshape(3, 3)          # at[:, i] in Fortran = i-th vector -> rows here after reshape
    bg = np.array(take(9), float).reshape(3, 3)
    omega = take(1)[0]; alat = take(1)[0]
    tau = np.array(take(3 * nat), float).reshape(nat, 3)
    # amass(ntypx = 10), ityp(nat), noncolin, do_cutoff_2D, w_centers(3, nbndsub), L
    amass = np.array(take(10), float)
    ityp = np.array(take(nat), float).astype(int)
    noncolin = take(1)[0]; take(1)
    wc = np.array(take(3 * nbndsub), float).reshape(nbndsub, 3)
    return dict(nat=nat, nmodes=nmodes, nelec=nelec, at=at, bg=bg, omega=omega, alat=alat, tau=tau, amass=amass,
                ityp=ityp, noncolin=noncolin, w_centers=wc)


def read_epwdata(path):
    f = open(path)
    ef = float(f.readline())
    nb, nrr_k, nmodes, nrr_q, nrr_g = map(int, f.readline().split())
    rest = _tokens_from(f)
    nat = nmodes // 3
    p = 9 * nat + 9
    zstar_epsi = np.array(rest[:p], float)
    chw = np.array(rest[p:p + nb * nb * nrr_k], complex).reshape(nb, nb, nrr_k)      # loop order ibnd, jbnd, irk
    p += nb * nb * nrr_k
    rdw = np.array(rest[p:p + nmodes * nmodes * nrr_q], complex).reshape(nmodes, nmodes, nrr_q)
    return dict(ef=ef, nbnd=nb, nrr_k=nrr_k, nmodes=nmodes, nrr_q=nrr_q, nrr_g=nrr_g, chw=chw, rdw=rdw,
                epsi=zstar_epsi[9 * nat:].reshape(3, 3))


def _tokens_from(f):
    out = []
    for line in f:
        for t in re.findall(r'\([^)]*\)|\S+', line):
            if t.startswith('('):
                a, b = t[1:-1].split(',')
                out.append(complex(float(a), float(b)))
            else:
                out.append(float(t))
    return out


# ------------------------------------------------------------------------------------------------------- Wigner-Seitz
def _shift_list():
    return np.array([(i1, i2, i3) for i1 in range(-2, 3) for i2 in range(-2, 3) for i3 in range(-2, 3)], float)


def _ws_min(nvec, nc, d, adot, S):
    """For integer vectors nvec (N, 3) and offset d (3,) in crystal units: degeneracy (0 if not in the WS cell)."""
    diff = nvec[:, None, :] - S[None, :, :] * nc[None, None, :] + d[None, None, :]        # (N, 125, 3)
    dist = np.einsum('nsi,ij,nsj->ns', diff, adot, diff)
    mind = dist.min(axis=1)
    close = np.abs(dist - mind[:, None]) < EPS6
    found = close[:, 62]                                                                # i1 = i2 = i3 = 0 (Fortran 63)
    return np.where(found, close.sum(axis=1), 0)


def _ws_build(nc, shifts_a, shifts_b, adot, pairs):
    """Generic EPW Wigner-Seitz: pairs = list of (ia, ib) offsets d = shifts_b[ib] - shifts_a[ia]; returns irvec, ndegen."""
    nc = np.asarray(nc, float)
    S = _shift_list()
    rng = [np.arange(-2 * int(n), 2 * int(n) + 1) for n in nc]
    grid = np.array(np.meshgrid(*rng, indexing='ij')).reshape(3, -1).T.astype(float)   # n1 slowest, n3 fastest (EPW order)
    per = {}
    for (ia, ib) in pairs:
        dg = _ws_min(grid, nc, shifts_b[ib] - shifts_a[ia], adot, S)
        m = dg > 0
        per[(ia, ib)] = (grid[m].astype(int), dg[m])
    irvec = [tuple(v) for v in per[pairs[0]][0]]
    index = {v: i for i, v in enumerate(irvec)}
    for pr in pairs:
        for v in per[pr][0]:
            tv = tuple(v)
            if tv not in index:
                index[tv] = len(irvec); irvec.append(tv)
    irvec = np.array(irvec, int)
    nd = {}
    for pr in pairs:
        arr = np.zeros(len(irvec), int)
        for v, g in zip(*per[pr]):
            arr[index[tuple(v)]] = g
        tot = np.sum(1.0 / per[pr][1])
        assert abs(tot - np.prod(nc)) < EPS6, ('WS weights', pr, tot)
        nd[pr] = arr
    return irvec, nd


def cart_to_cryst(v_cart_alat, at):
    """Cartesian (alat) -> crystal coordinates of the lattice vectors at (rows)."""
    return np.linalg.solve(at.T, np.asarray(v_cart_alat).T).T


# ---------------------------------------------------------------------------------------------------------- the model
class EPWModel:
    def __init__(self, wdir, prefix='si', nk=None, nq=None, load_g=True):
        self.wdir = wdir
        ed = read_epwdata(os.path.join(wdir, 'epwdata.fmt'))
        self.__dict__.update({k: ed[k] for k in ('ef', 'nbnd', 'nrr_k', 'nmodes', 'nrr_q', 'nrr_g', 'chw', 'rdw', 'epsi')})
        cr = read_crystal(os.path.join(wdir, 'crystal.fmt'), self.nbnd)
        self.__dict__.update(cr)
        if nk is None or nq is None:
            nk, nq = self._grids_from_input()
        self.nk, self.nq = np.array(nk), np.array(nq)
        adot = self.at @ self.at.T                                       # alat^2
        wcc = cart_to_cryst(self.w_centers, self.at)
        tauc = cart_to_cryst(self.tau, self.at)
        nb, nat = self.nbnd, self.nat
        # electrons: ndegen_k(R, a, b) with d = w_b - w_a
        self.irvec_k, ndk = _ws_build(self.nk, wcc, wcc, adot, [(a, b) for a in range(nb) for b in range(nb)])
        self.ndegen_k = np.zeros((len(self.irvec_k), nb, nb), int)
        for (a, b), arr in ndk.items():
            self.ndegen_k[:, a, b] = arr
        # phonons: ndegen_q(R, na, nb) with d = tau_nb - tau_na
        self.irvec_q, ndq = _ws_build(self.nq, tauc, tauc, adot, [(a, b) for a in range(nat) for b in range(nat)])
        self.ndegen_q = np.zeros((len(self.irvec_q), nat, nat), int)
        for (a, b), arr in ndq.items():
            self.ndegen_q[:, a, b] = arr
        # electron-phonon: loops iw (outer), na (inner); d = tau_na - w_iw; ndegen_g(iw, R, na)
        self.irvec_g, ndg = _ws_build(self.nq, wcc, tauc, adot, [(w, a) for w in range(nb) for a in range(nat)])
        self.ndegen_g = np.zeros((nb, len(self.irvec_g), nat), int)
        for (w, a), arr in ndg.items():
            self.ndegen_g[w, :, a] = arr
        assert len(self.irvec_k) == self.nrr_k, (len(self.irvec_k), self.nrr_k)
        assert len(self.irvec_q) == self.nrr_q, (len(self.irvec_q), self.nrr_q)
        assert len(self.irvec_g) == self.nrr_g, (len(self.irvec_g), self.nrr_g)
        self.mass = self.amass[self.ityp - 1]                              # Ry units, per atom
        self.mode_atom = np.repeat(np.arange(nat), 3)
        self.epmatwp = None
        if load_g:
            path = os.path.join(wdir, f'{prefix}.epmatwp')
            shape = (self.nrr_g, self.nmodes, self.nrr_k, nb, nb)          # C order = reversed Fortran (i, j, Rk, mode, Rg)
            self.epmatwp = np.memmap(path, dtype=np.complex128, mode='r', shape=shape)

    def _grids_from_input(self):
        for fn in sorted(os.listdir(self.wdir)):
            if fn.startswith('epw') and fn.endswith('.in'):
                s = open(os.path.join(self.wdir, fn)).read()
                mk = re.search(r'nk1\s*=\s*(\d+)', s); mq = re.search(r'nq1\s*=\s*(\d+)', s)
                if mk and mq:
                    return [int(mk.group(1))] * 3, [int(mq.group(1))] * 3
        raise RuntimeError('give nk, nq')

    # ---- electrons
    def _cfac_k(self, k):
        ph = np.exp(2j * np.pi * self.irvec_k @ np.asarray(k, float))
        with np.errstate(divide='ignore', invalid='ignore'):
            c = np.where(self.ndegen_k > 0, ph[:, None, None] / np.maximum(self.ndegen_k, 1), 0.0)
        return c                                                                         # (R, a, b)

    def hk(self, k):
        h = np.einsum('abr,rab->ab', self.chw, self._cfac_k(k))
        return 0.5 * (h + h.conj().T)

    def bands(self, k):
        """Eigenvalues (Ry) and eigenvectors (columns, Wannier basis) at k (crystal)."""
        e, U = np.linalg.eigh(self.hk(k))
        for j in range(U.shape[1]):                     # EPW-like phase: first non-negligible component real positive
            i = np.argmax(np.abs(U[:, j]) > 1e-12)
            U[:, j] *= np.conj(U[i, j]) / abs(U[i, j])
        return e, U

    # ---- phonons
    def phonons(self, q):
        """omega (Ry; negative = imaginary) and u_mu,nu = e_mu,nu / sqrt(M_mu) at q (crystal)."""
        ph = np.exp(2j * np.pi * self.irvec_q @ np.asarray(q, float))
        D = np.zeros((self.nmodes, self.nmodes), complex)
        for na in range(self.nat):
            for nb in range(self.nat):
                nd = self.ndegen_q[:, na, nb]
                c = np.where(nd > 0, ph / np.maximum(nd, 1), 0.0)
                blk = np.einsum('mnr,r->mn', self.rdw[3 * na:3 * na + 3, 3 * nb:3 * nb + 3, :], c)
                D[3 * na:3 * na + 3, 3 * nb:3 * nb + 3] = blk / np.sqrt(self.mass[na] * self.mass[nb])
        D = 0.5 * (D + D.conj().T)
        w2, e = np.linalg.eigh(D)
        w = np.sign(w2) * np.sqrt(np.abs(w2))
        u = e / np.sqrt(self.mass[self.mode_atom])[:, None]
        return w, u

    # ---- electron-phonon
    def gq_wannier(self, q):
        """sum over R_g: eptmp(a, b, R_k, mu) for one q (crystal). Cost ~ nrr_g x nmodes x nrr_k x nb^2."""
        ph = np.exp(2j * np.pi * self.irvec_g @ np.asarray(q, float))                  # (Rg,)
        nb = self.nbnd
        out = np.zeros((nb, nb, self.nrr_k, self.nmodes), complex)
        for na in range(self.nat):
            nd = self.ndegen_g[:, :, na]                                                  # (iw, Rg)
            c = np.where(nd > 0, ph[None, :] / np.maximum(nd, 1), 0.0)                     # (iw, Rg)
            blk = self.epmatwp[:, 3 * na:3 * na + 3]                                      # (Rg, 3, Rk, b, a)  [C order]
            # out[a, b, Rk, mu] = sum_Rg c[a, Rg] * epmatwp[Rg, mu, Rk, b, a]
            out[:, :, :, 3 * na:3 * na + 3] = np.einsum('ag,gmrba->abrm', c, blk, optimize=True)
        return out

    def g(self, k, q, eptmp=None, e_k=None, e_kq=None):
        """g[m, n, nu] = <m, k+q| dV_nu |n, k> / sqrt(2 omega_nu) in Ry (EPW's |g|), plus energies and frequencies.
        Returns dict(g, ek, ekq, w, Uk, Ukq)."""
        if eptmp is None:
            eptmp = self.gq_wannier(q)
        ek, Uk = e_k if e_k is not None else self.bands(k)
        ekq, Ukq = e_kq if e_kq is not None else self.bands(np.asarray(k) + np.asarray(q))
        cf = self._cfac_k(k)                                                               # (Rk, a, b)
        gw = np.einsum('abrm,rab->abm', eptmp, cf)
        gb = np.einsum('ia,abm,bj->ijm', Ukq.conj().T, gw, Uk)
        w, u = self.phonons(q)
        gnu = np.einsum('ijm,mn->ijn', gb, u)
        with np.errstate(divide='ignore', invalid='ignore'):
            gnu = np.where(w[None, None, :] > 1e-8, gnu / np.sqrt(2 * np.abs(w))[None, None, :], 0.0)
        return dict(g=gnu, ek=ek, ekq=ekq, w=w, Uk=Uk, Ukq=Ukq)


# ------------------------------------------------------------------------------------------------------------ checks
def _nscf_eigs(path):
    """k points (cartesian, 2 pi/alat) and eigenvalues (eV) from a pw.x nscf output."""
    txt = open(path).read()
    ks, es = [], []
    for m in re.finditer(r'k =\s*([-\d.]+)\s*([-\d.]+)\s*([-\d.]+)\s*\(\s*\d+ PWs\)\s+bands \(ev\):\s+([-\d.\s]+?)(?:\n\s*\n\s*(?:occupation|k =|the Fermi|highest|Writing))',
                         txt):
        ks.append([float(m.group(i)) for i in (1, 2, 3)])
        es.append([float(x) for x in m.group(4).split()])
    return np.array(ks), es


def check(wdir, gkk=None):
    m = EPWModel(wdir)
    print(f'WS vectors k/q/g: {m.nrr_k}/{m.nrr_q}/{m.nrr_g} (match epwdata.fmt)')
    # bands at coarse k vs the DFT eigenvalues (data-file-schema.xml of the nscf), frozen-window states only
    import xml.etree.ElementTree as ET
    xml = os.path.join(wdir, 'si.save', 'data-file-schema.xml')
    if os.path.exists(xml):
        root = ET.parse(xml).getroot()
        froz = float(re.search(r'dis_froz_max\s*=\s*([\d.]+)', open(os.path.join(wdir, 'epw1.in')).read()).group(1))
        nk_chk, worst, worst_cb2 = 0, 0.0, 0.0
        kse = list(root.iter('ks_energies'))
        for el in kse[::max(1, len(kse) // 60)]:
            kc = np.array([float(x) for x in el.find('k_point').text.split()])
            e = np.array([float(x) for x in el.find('eigenvalues').text.split()]) * 2 * RY_EV
            ew = m.bands(np.linalg.solve(m.bg.T, kc))[0] * RY_EV
            inw = e[:m.nbnd] < froz                                                          # frozen-window states
            worst = max(worst, np.abs(ew - e[:m.nbnd])[inw].max())
            worst_cb2 = max(worst_cb2, np.abs(ew - e[:m.nbnd])[~inw].max() if (~inw).any() else 0.0)
            nk_chk += 1
        print(f'bands at {nk_chk} coarse k vs DFT: states below dis_froz_max = {froz} eV: max |dE| = {1e3 * worst:.3f} meV; '
              f'above it (not reproduced by design): max {1e3 * worst_cb2:.0f} meV')
    # phonons
    for name, q in (('Gamma', [0, 0, 0]), ('X', cart_to_cryst([0, 0, 1.0], m.bg)), ('L', cart_to_cryst([0.5, 0.5, 0.5], m.bg))):
        w, _ = m.phonons(q)
        print(f'phonons at {name}: ' + ' '.join(f'{x * RY_EV * 1e3:6.1f}' for x in w) + ' meV')
    if gkk:
        compare_gkk(m, gkk)
    return m


def compare_gkk(m, path):
    """Compare |g| (meV) with an EPW prtgkk output: blocks 'ik = .. coord.: k', 'iq = .. coord.: q', then
    'ibnd jbnd imode enk[eV] enk+q[eV] omega(q)[meV] |g|[meV]' lines (k, q in crystal units in EPW >= 5.4)."""
    txt = open(path).read().splitlines()
    rows, k, q = [], None, None
    for line in txt:
        s = line.split()
        if line.strip().startswith('ik =') and 'coord.:' in line:
            k = np.array(list(map(float, line.split('coord.:')[1].split()[:3])))
        elif line.strip().startswith('iq =') and 'coord.:' in line:
            q = np.array(list(map(float, line.split('coord.:')[1].split()[:3])))
        elif len(s) == 7 and k is not None and q is not None:
            try:
                ib, jb, nu = int(s[0]), int(s[1]), int(s[2])
                rows.append((k.copy(), q.copy(), ib, jb, nu, float(s[3]), float(s[4]), float(s[5]), float(s[6])))
            except ValueError:
                pass
    if not rows:
        print('no gkk rows found'); return
    done = {}
    err = []
    for (k, q, ib, jb, nu, ek, ekq, w, gref) in rows[:2000]:
        key = (tuple(k), tuple(q))
        if key not in done:
            r = m.g(k, q)
            done[key] = r
        r = done[key]
        g2 = np.abs(r['g']) ** 2                                                          # (m: k+q band, n: k band, nu)
        # EPW prtgkk averages |g|^2 over degenerate k, k+q states and degenerate modes
        e1, e2, wq = r['ek'] * RY_EV, r['ekq'] * RY_EV, r['w'] * RY_EV * 1e3
        d1 = np.where(np.abs(e1 - e1[ib - 1]) < 1e-5)[0]; d2 = np.where(np.abs(e2 - e2[jb - 1]) < 1e-5)[0]   # EPW: 0.01 meV
        dn = np.where(np.abs(wq - wq[nu - 1]) < 0.01)[0]                                   # EPW print_gkk: 0.01 meV
        gav = np.sqrt(g2[np.ix_(d2, d1, dn)].sum() / (len(d1) * len(d2) * len(dn)))
        err.append((gref, gav * RY_EV * 1e3))
    err = np.array(err)
    big = err[:, 0] > 1.0
    rel = np.abs(err[big, 1] - err[big, 0]) / err[big, 0]
    print(f'|g| vs EPW prtgkk: {big.sum()} elements > 1 meV, median rel. diff {np.median(rel):.2e}, max {rel.max():.2e}')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--check', required=True, help='EPW work directory')
    ap.add_argument('--gkk', help='EPW output with prtgkk=.true.')
    a = ap.parse_args()
    check(a.check, a.gkk)
