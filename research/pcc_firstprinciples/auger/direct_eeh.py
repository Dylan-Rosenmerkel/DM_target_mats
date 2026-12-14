"""Direct (phonon-less) eeh Auger coefficient of n-type Si from DFT wavefunctions, for degenerate electrons at low T.

Process: two conduction electrons (1, 2) collide; 1 drops into an empty valence state 3 (the hole), 2 goes up to a high
conduction state 4. Crystal momentum is conserved exactly, k4 = k1 + k2 - k3 (no umklapp bookkeeping is needed because k4 is
passed to the DFT code unfolded), and energy E1 + E2 = E3 + E4.

Rate (derived in README.md, section "Counting"): with M_d = <3 4|W|1 2>, M_x = <3 4|W|2 1> (spatial orbitals) and Fermi's
golden rule, summing over spins and counting each electron pair once,
    R = (1/V) (2 pi/hbar) sum_{1,2 ordered; 3 in VB; 4 in CB} f1 f2 (1-f3)(1-f4) [ |M_d-M_x|^2 + |M_d|^2 + |M_x|^2 ] delta(E1+E2-E3-E4)
and with n = (2/V) sum f, p = (2/V) sum (1-f), M = m/V (m = sum_G W rho rho, eV A^3):
    C = R/(n^2 p) = (pi / (4 hbar)) < sum_{n4} (1-f4) [ |m_d-m_x|^2 + |m_d|^2 + |m_x|^2 ] delta(E1+E2-E3-E4) >,
the average running over (k1,n1) and (k2,n2) drawn from the electron distribution f and (k3,n3) from the hole distribution 1-f.
By cubic symmetry electron 1 is put in the +x valley and electron 2 is averaged over the six valleys: same (+x), opposite
(-x) and the four perpendicular ones (represented by +y), weights 1/6, 1/6, 4/6.
    m_d = sum_G W(|k1-k3+G|) rho_31(G) rho_42(-G),   m_x = sum_G W(|k2-k3+G|) rho_32(G) rho_41(-G),
    rho_ab(G) = (1/Omega) int_cell u_a^* u_b e^{-iG.r},   W(Q) = 4 pi e^2 / (eps_v(Q) Q^2 + kappa^2)
eps_v: Cappellini et al., PRB 47, 9892 (1993) model of the valence dielectric function (eps_inf, valence plasma frequency,
alpha = 1.563); kappa^2 = 4 pi e^2 dn/dmu: static free-carrier (Thomas-Fermi/Debye) screening, optional.

Band energies: Wannier-interpolated PBE (18 s/p/d functions on a 12^3 grid; si_bands.py), valence-band maximum = 0, conduction
bands rigidly shifted so that the gap equals --eg (scissor; for degenerate doping pass the narrowed gap). Wavefunctions: QE
nscf at exactly the sampled k (PBE, SG15 Si, a = 5.431 A, 40 Ry), only for the triples that matter.

Monte Carlo: large pools of electron and hole states (uniform in boxes, Wannier energies, weights f) -> triples drawn with
probability proportional to the occupations -> energy-conserving weight sum_n4 delta_sigma(dE) for every triple (Gaussian
delta) -> a subset drawn proportional to that weight gets exact matrix elements from QE wavefunctions. The estimator is
unbiased for each sigma: E[X] = mean_all(P) * mean_subset(X / P). Error bars: bootstrap over the subset.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from si_bands import WannierBands, read_wfc, A_EXP  # noqa: E402

HBAR = 6.582119569e-16      # eV s
E2 = 14.399645              # e^2 in eV A
KB = 8.617333262e-5         # eV/K
BOHR = 0.529177210903
TPA = 2 * np.pi / A_EXP     # 1/A
XPT = np.array([1.0, 0, 0]) * TPA


def eps_cappellini(q, eps0=11.7, a=A_EXP):
    """Valence dielectric function of Si, Cappellini et al. model; q in 1/A."""
    qa = np.asarray(q) * BOHR
    nv = 32.0 / (a / BOHR) ** 3                     # 8 atoms x 4 electrons per cubic cell, bohr^-3
    kf = (3 * np.pi ** 2 * nv) ** (1 / 3)
    qtf2 = 4 * kf / np.pi
    wp2 = 4 * np.pi * nv
    return 1 + 1 / (1 / (eps0 - 1) + 1.563 * qa ** 2 / qtf2 + qa ** 4 / (4 * wp2))


def coulomb_w(q, kappa2=0.0, eps0=11.7):
    q = np.maximum(q, 1e-8)
    return 4 * np.pi * E2 / (eps_cappellini(q, eps0) * q ** 2 + kappa2)


def fermi(x):
    return 0.5 * (1 - np.tanh(0.5 * x))            # 1/(1+e^x), overflow-safe


class Bands:
    """Wannier bands with VBM = 0 and a scissored conduction band. Band indices 0-3 valence, 4- conduction."""

    def __init__(self, wb, eg):
        self.wb = wb
        self.evbm = wb.eig(np.zeros((1, 3)))[0, 3]
        x = np.linspace(0.75, 0.95, 201)[:, None] * XPT
        e = wb.eig(x)[:, 4]
        k0 = x[np.argmin(e)]
        for h in (2e-3, 4e-4, 8e-5):                  # refine along Delta (the minimum is on the Delta line by symmetry)
            xs = k0 + np.linspace(-10, 10, 41)[:, None] * h * np.array([1, 0, 0])
            es = wb.eig(xs)[:, 4]
            k0 = xs[np.argmin(es)]
        self.kmin = k0
        self.ecbm = wb.eig(k0[None])[0, 4]
        self.eg_dft = self.ecbm - self.evbm
        self.dsc = eg - self.eg_dft
        self.eg = eg

    def E(self, k):
        e = self.wb.eig(k) - self.evbm
        e[:, 4:] += self.dsc
        return e

    def masses(self, h=0.01):
        """Effective masses (m0) at the CB minimum (l, t) and the band curvatures at Gamma, from finite differences."""
        hb2m = 7.619964                                 # hbar^2/m0 in eV A^2
        k0 = self.kmin
        def m(d, band, kc):
            e = self.E(np.array([kc - h * d, kc, kc + h * d]))[:, band]
            return hb2m / ((e[0] - 2 * e[1] + e[2]) / h ** 2)
        return dict(ml=m(np.array([1., 0, 0]), 4, k0), mt=m(np.array([0, 1., 0]), 4, k0),
                    gamma_100=[m(np.array([1., 0, 0]), b, np.zeros(3)) for b in (1, 2, 3)],
                    gamma_111=[m(np.array([1., 1, 1]) / np.sqrt(3), b, np.zeros(3)) for b in (1, 2, 3)])


ROT = {'xx': np.eye(3), 'x-x': -np.eye(3), 'xy': np.array([[0, 1., 0], [1, 0, 0], [0, 0, 1]])}   # +x valley -> v2


def electron_pool(bands, n, bl, bt, rng):
    """Uniform points in the +x half-box: kx in [kmin-bl, X] (the X plane splits the +x and -x pockets), |ky|,|kz| <= bt."""
    lo = bands.kmin[0] - bl
    k = np.column_stack([rng.uniform(lo, XPT[0], n), rng.uniform(-bt, bt, n), rng.uniform(-bt, bt, n)])
    vol = (XPT[0] - lo) * (2 * bt) ** 2
    return k, bands.E(k)[:, 4:6], vol


def hole_pool(bands, n, bh, rng):
    k = rng.uniform(-bh, bh, (n, 3))
    return k, bands.E(k)[:, 1:4], (2 * bh) ** 3


def solve_ef(E, vol, n_cm3, T):
    """E_F (eV above the VBM) giving n electrons per cm^3: n = 2 spins x 6 valleys x vol x mean(sum f) / (2 pi)^3."""
    def n_of(ef):
        return 12 * vol * fermi((E - ef) / (KB * T)).sum(1).mean() / (2 * np.pi) ** 3 * 1e24
    lo, hi = -1.0, 3.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if n_of(mid) < n_cm3 else (lo, mid)
    return 0.5 * (lo + hi), n_of(0.5 * (lo + hi))


def dn_dmu(E, vol, ef, T):
    x = (E - ef) / (KB * T)
    return 12 * vol * (fermi(x) * (1 - fermi(x))).sum(1).mean() / (2 * np.pi) ** 3 / (KB * T)   # 1/(eV A^3)


def draw(weights, m, rng):
    """Draw m (point, band) pairs with probability proportional to weights (npts, nb)."""
    p = weights.ravel() / weights.sum()
    idx = rng.choice(len(p), size=m, p=p)
    return np.unravel_index(idx, weights.shape)


# ---------------------------------------------------------------------------------------------- QE wavefunctions
def qe_nscf(kpts, wd, nbnd, scf_dir, np_=1, tries=2):
    """Run pw.x nscf at the given Cartesian k (1/A) in wd, reusing the SCF charge density in scf_dir/tmp. Returns save path.
    Retried once after a minute: a transient write error (disk briefly full while another queue cleans up) killed one run."""
    for i in range(tries):
        try:
            return _qe_nscf(kpts, wd, nbnd, scf_dir, np_)
        except RuntimeError:
            if i == tries - 1:
                raise
            print(f'  nscf failed in {wd}; retrying in 60 s', flush=True)
            time.sleep(60)


def _qe_nscf(kpts, wd, nbnd, scf_dir, np_=1):
    os.makedirs(wd, exist_ok=True)
    if os.path.exists(os.path.join(wd, 'tmp')):
        shutil.rmtree(os.path.join(wd, 'tmp'))
    shutil.copytree(os.path.join(scf_dir, 'tmp'), os.path.join(wd, 'tmp'))
    for f in os.listdir(os.path.join(wd, 'tmp', 'si.save')):
        if f.startswith('wfc'):
            os.remove(os.path.join(wd, 'tmp', 'si.save', f))
    inp = open(os.path.join(scf_dir, 'scf.in')).read().replace("'scf'", "'nscf'")
    inp = inp.replace("pseudo_dir='./'", f"pseudo_dir='{scf_dir}'")
    inp = inp.replace('ecutwfc=40', f'ecutwfc=40, nbnd={nbnd}, nosym=.true., noinv=.true.')
    inp = inp.replace('conv_thr=1d-12', 'conv_thr=1d-12, diago_full_acc=.true.')
    inp = inp.split('K_POINTS')[0] + f'K_POINTS tpiba\n{len(kpts)}\n' + ''.join(
        '%.12f %.12f %.12f 1\n' % tuple(k / TPA) for k in kpts)
    open(os.path.join(wd, 'nscf.in'), 'w').write(inp)
    qe = os.environ.get('QE_BIN', os.path.expanduser('~/opt/qe/bin'))
    mpi = os.environ.get('DMT_MPIRUN', 'mpirun --allow-run-as-root')
    cmd = f'cd {wd} && OMP_NUM_THREADS=1 ' + (f'{qe}/pw.x' if np_ == 1 else f'{mpi} -np {np_} {qe}/pw.x') + ' -in nscf.in > nscf.out 2>&1'
    if subprocess.run(cmd, shell=True).returncode != 0 or 'JOB DONE' not in open(os.path.join(wd, 'nscf.out')).read():
        raise RuntimeError(f'nscf failed in {wd}')
    return os.path.join(wd, 'tmp', 'si.save')


class Grid:
    def __init__(self, n=32):
        self.n = n
        self.neg = (-np.arange(n)) % n
        f = np.fft.fftfreq(n, 1.0 / n).astype(int)
        self.m = np.stack(np.meshgrid(f, f, f, indexing='ij'), -1)            # Miller indices of each FFT slot

    def u(self, w, band):
        c = np.zeros((self.n,) * 3, complex)
        mi = w['mill'] % self.n
        c[mi[:, 0], mi[:, 1], mi[:, 2]] = w['evc'][band]
        return np.fft.ifftn(c) * self.n ** 3

    def rho(self, ua, ub):
        return np.fft.fftn(np.conj(ua) * ub) / self.n ** 3

    def flip(self, r):
        return r[np.ix_(self.neg, self.neg, self.neg)]


def matrix_elements(wf, n1, n2, n3, n4s, k1, k2, k3, grid, bvec, kappa2, eps0):
    """[|m_d-m_x|^2 + |m_d|^2 + |m_x|^2] (eV^2 A^6) for each final band in n4s; wf = wavefunctions at k1, k2, k3, k4."""
    u1, u2, u3 = grid.u(wf[0], n1), grid.u(wf[1], n2), grid.u(wf[2], n3)
    G = grid.m @ bvec                                                       # (n,n,n,3) in 1/A; bvec rows = b_i
    Wd = coulomb_w(np.linalg.norm(k1 - k3 + G, axis=-1), kappa2, eps0)
    Wx = coulomb_w(np.linalg.norm(k2 - k3 + G, axis=-1), kappa2, eps0)
    r31, r32 = grid.rho(u3, u1), grid.rho(u3, u2)
    out = []
    for n4 in n4s:
        u4 = grid.u(wf[3], n4)
        md = np.sum(Wd * r31 * grid.flip(grid.rho(u4, u2)))
        mx = np.sum(Wx * r32 * grid.flip(grid.rho(u4, u1)))
        out.append(abs(md - mx) ** 2 + abs(md) ** 2 + abs(mx) ** 2)
    return np.array(out)


def run(a):
    t0 = time.time()
    rng = np.random.default_rng(a.seed)
    wb = WannierBands(os.path.expanduser(a.hr), os.path.expanduser(a.wsvec))
    bands = Bands(wb, a.eg)
    kT = KB * a.T
    res = dict(args=vars(a), eg_dft=bands.eg_dft, kmin_over_X=bands.kmin[0] / TPA, masses=bands.masses())
    # pools
    ke, Ee, vole = electron_pool(bands, a.npool, a.bl, a.bt, rng)
    kh, Eh, volh = hole_pool(bands, a.npool, a.bh, rng)
    ef, nchk = solve_ef(Ee, vole, a.n, a.T)
    fe = fermi((Ee - ef) / kT)                       # Fermi-Dirac electrons
    fh = np.exp(np.minimum(Eh, 0.0) / kT)            # Boltzmann holes (minority); E <= 0 below the VBM, normalisation cancels
    kappa2 = 4 * np.pi * E2 * dn_dmu(Ee, vole, ef, a.T) if a.screen == 'static' else 0.0
    edge_e = fe[np.abs(ke[:, 1]) > 0.95 * a.bt].max() / fe.max()
    edge_h = fh[np.abs(kh).max(1) > 0.95 * a.bh].max() / fh.max()
    res.update(E_F_above_VBM=ef, E_F_above_CBM=ef - bands.eg, n_check=nchk, kappa=float(np.sqrt(kappa2)),
               box_edge_weight_e=float(edge_e), box_edge_weight_h=float(edge_h))
    print(json.dumps({k: res[k] for k in ('eg_dft', 'kmin_over_X', 'masses', 'E_F_above_CBM', 'n_check', 'kappa',
                                          'box_edge_weight_e', 'box_edge_weight_h')}, default=float), flush=True)
    # final-state bands: an 8-function sp3 model has only 4 conduction bands (validate_bands.py checks that they hold every DFT
    # state in the Auger final-state window), so cap --nfinal at what the model has
    nfin = min(a.nfinal, bands.E(np.zeros((1, 3))).shape[1] - 4)
    res.update(nfinal_used=nfin)
    sigmas = [float(s) for s in a.sigmas.split(',')]
    s_sel = sigmas[len(sigmas) // 2]
    grid = Grid(a.ngrid)
    classes = {}
    for cls in ('xx', 'x-x', 'xy'):
        i1, b1 = draw(fe, a.m, rng)
        i2, b2 = draw(fe, a.m, rng)
        i3, b3 = draw(fh, a.m, rng)
        k1 = ke[i1]
        k2 = ke[i2] @ ROT[cls].T
        k3 = kh[i3]
        E1, E2_, E3 = Ee[i1, b1], Ee[i2, b2], Eh[i3, b3]
        k4 = k1 + k2 - k3
        E4 = bands.E(k4)[:, 4:4 + nfin]                                     # conduction bands 5 .. 4+nfin
        dE = (E1 + E2_ - E3)[:, None] - E4
        pauli4 = 1 - fermi((E4 - ef) / kT)
        gauss = lambda s: np.exp(-0.5 * (dE / s) ** 2) / (s * np.sqrt(2 * np.pi)) * pauli4
        P = gauss(s_sel).sum(1)
        cinfo = dict(mean_P={s: float(gauss(s).sum(1).mean()) for s in sigmas}, frac_P_pos=float((P > 1e-3 * P.max()).mean()))
        # subset for exact matrix elements
        sel = rng.choice(a.m, size=a.k, p=P / P.sum())
        n4_used = sorted(set(int(j) for t in sel for j in np.nonzero(gauss(s_sel)[t] > 1e-6 * P[t])[0]))
        X = {s: [] for s in sigmas}
        ediff = []
        # checkpoint after every batch (the container is reset every few hours): the draws are seeded, so a rerun with the same
        # arguments reproduces sel exactly; a checkpoint whose arguments or sel differ is ignored
        os.makedirs(a.work, exist_ok=True)
        ck = os.path.join(a.work, f'ckpt_{cls}.json')
        fp = dict(args={k: v for k, v in vars(a).items() if k not in ('np', 'out')}, sel=[int(t) for t in sel])
        b0 = 0
        if os.path.exists(ck):
            c = json.load(open(ck))
            if c['fp'] == fp:
                X = {float(s): v for s, v in c['X'].items()}
                b0 = c['next']
                print(f'  {cls}: resumed from checkpoint at {b0}/{a.k}', flush=True)
        for bstart in range(b0, a.k, a.batch):
            tb = sel[bstart:bstart + a.batch]
            kl = np.vstack([np.vstack([k1[t], k2[t], k3[t], k4[t]]) for t in tb])
            save = qe_nscf(kl, os.path.join(a.work, f'nscf_{cls}'), 4 + nfin + 2, os.path.expanduser(a.scf), a.np)
            for j, t in enumerate(tb):
                wf = [read_wfc(os.path.join(save, f'wfc{4 * j + i + 1}.dat')) for i in range(4)]
                for i, kk in enumerate((k1[t], k2[t], k3[t], k4[t])):
                    assert np.allclose(wf[i]['xk'] / BOHR, kk, atol=1e-6), (wf[i]['xk'] / BOHR, kk)
                bvec = wf[0]['b'] / BOHR
                gs = gauss(s_sel)[t]
                n4s = [n for n in range(nfin) if gs[n] > 1e-6 * P[t]]
                mm = matrix_elements(wf, 4 + b1[t], 4 + b2[t], 1 + b3[t], [4 + n for n in n4s], k1[t], k2[t], k3[t],
                                     grid, bvec, kappa2, a.eps0)
                for s in sigmas:
                    X[s].append(float(np.sum(gauss(s)[t, n4s] * mm) / P[t]))
            shutil.rmtree(os.path.join(a.work, f'nscf_{cls}', 'tmp'), ignore_errors=True)
            json.dump(dict(fp=fp, next=bstart + a.batch, X={str(s): v for s, v in X.items()}), open(ck + '.tmp', 'w'))
            os.replace(ck + '.tmp', ck)
            print(f'  {cls}: {min(bstart + a.batch, a.k)}/{a.k} matrix elements, {time.time() - t0:.0f} s', flush=True)
        est = {}
        for s in sigmas:
            x = np.array(X[s])
            boots = [x[rng.integers(0, len(x), len(x))].mean() for _ in range(400)]
            est[s] = dict(value=cinfo['mean_P'][s_sel] * x.mean(), err=cinfo['mean_P'][s_sel] * np.std(boots))
        cinfo.update(est=est, n4_used=n4_used)
        classes[cls] = cinfo
        print(f'{cls}: ' + ', '.join(f"sigma {s * 1e3:.0f} meV: {est[s]['value']:.4g} +- {est[s]['err']:.2g} eV A^6"
                                     for s in sigmas), flush=True)
    pref = np.pi / (4 * HBAR) * 1e-48
    C = {}
    for s in sigmas:
        v = (classes['xx']['est'][s]['value'] + classes['x-x']['est'][s]['value'] + 4 * classes['xy']['est'][s]['value']) / 6
        e = np.sqrt(classes['xx']['est'][s]['err'] ** 2 + classes['x-x']['est'][s]['err'] ** 2 + 16 * classes['xy']['est'][s]['err'] ** 2) / 6
        C[s] = dict(C_cm6_s=pref * v, err=pref * e,
                    by_class={c: pref * classes[c]['est'][s]['value'] * (4 if c == 'xy' else 1) / 6 for c in classes})
    res.update(classes=classes, C=C, seconds=time.time() - t0)
    print('C_direct_eeh: ' + ', '.join(f"sigma {s * 1e3:.0f} meV: {C[s]['C_cm6_s']:.3e} +- {C[s]['err']:.1e}" for s in sigmas),
          flush=True)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    json.dump(res, open(a.out, 'w'), indent=1, default=float)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--T', type=float, default=300.0)
    ap.add_argument('--n', type=float, default=1e18, help='free-electron density (cm^-3)')
    ap.add_argument('--eg', type=float, default=1.1245, help='gap used for the scissor (eV); BGN-narrowed for high n')
    ap.add_argument('--eps0', type=float, default=11.7)
    ap.add_argument('--screen', choices=['none', 'static'], default='none')
    ap.add_argument('--npool', type=int, default=200000)
    ap.add_argument('--m', type=int, default=200000, help='triples per valley class')
    ap.add_argument('--k', type=int, default=600, help='triples per class with exact matrix elements')
    ap.add_argument('--batch', type=int, default=150)
    ap.add_argument('--bl', type=float, default=0.30, help='electron box, Gamma-side half-length along the valley (1/A)')
    ap.add_argument('--bt', type=float, default=0.16, help='electron box, transverse half-width (1/A)')
    ap.add_argument('--bh', type=float, default=0.30, help='hole box half-width (1/A)')
    ap.add_argument('--nfinal', type=int, default=8, help='conduction bands considered for state 4')
    ap.add_argument('--sigmas', default='0.003,0.006,0.012')
    ap.add_argument('--ngrid', type=int, default=32)
    ap.add_argument('--np', type=int, default=1)
    ap.add_argument('--seed', type=int, default=7)
    ap.add_argument('--hr', default='~/work/pcc_fp/auger/wan12/si_hr.dat')
    ap.add_argument('--wsvec', default='~/work/pcc_fp/auger/wan12/si_wsvec.dat')
    ap.add_argument('--scf', default='~/work/pcc_fp/auger/si')
    ap.add_argument('--work', default=os.path.expanduser('~/work/pcc_fp/auger/run'))
    ap.add_argument('--out', default='auger_direct.json')
    run(ap.parse_args())


if __name__ == '__main__':
    main()
