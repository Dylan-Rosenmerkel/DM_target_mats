"""Normalization check of the phonon-assisted Auger code from its own resonant part.

When the virtual state of one leg is on shell, 1/(D^2 + eta^2) -> (pi/eta) delta(D), and averaging over the phonon momentum
turns |g|^2 delta into the golden-rule phonon scattering rate of that particle, Gamma = (2 pi/hbar) <sum occ |g|^2 delta>_Q.
So the resonant part of the phonon-assisted coefficient is
        C_pa(eta) -> a / eta,   a ~= C_direct x < hbar Gamma_1 + hbar Gamma_2 + hbar Gamma_3 + hbar Gamma_4 > / 2,
with Gamma_i the phonon scattering rates (no Pauli blocking, as in the virtual sum) of the four particles of a direct event.
This script computes those rates with the same g, phonons and bands as phonon_auger.py, for states drawn exactly as there
(electrons from the degenerate distribution, holes thermal, state 4 from energy conservation), and compares
a_pred / C_direct with the fitted a / C_direct. Agreement checks the units of g, the occupations and the prefactor of the
phonon-assisted code independently of any published number.

Run: python auger/check_resonant.py --T 135 --n 1e19 --eg 1.09 --ntrip 24 --nq 3000 --pa results/auger_pa_w12_135_1e19.json
     --direct results/auger_direct_w12_135_1e19.json
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from direct_eeh import KB, ROT, fermi, electron_pool, hole_pool, solve_ef, draw  # noqa: E402
from epw_wannier import RY_EV  # noqa: E402
from phonon_auger import AugerModel, NV, WMIN  # noqa: E402

HBAR = 6.582119569e-16      # eV s
_G = None


def _call(i):
    return _G(i)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--wdir', default=os.path.expandvars('$DMT_WORK/pcc_fp/epw_si12'))
    ap.add_argument('--T', type=float, default=135.0)
    ap.add_argument('--n', type=float, default=1e19)
    ap.add_argument('--eg', type=float, default=1.09)
    ap.add_argument('--ntrip', type=int, default=24)
    ap.add_argument('--nq', type=int, default=3000)
    ap.add_argument('--sigma', type=float, default=0.010, help='Gaussian width of the delta in Gamma (eV)')
    ap.add_argument('--pa', default=None)
    ap.add_argument('--direct', default=None)
    ap.add_argument('--seed', type=int, default=5)
    ap.add_argument('--nproc', type=int, default=4)
    ap.add_argument('--out', default=None)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    t0 = time.time()
    AM = AugerModel(os.path.expanduser(a.wdir), a.eg, build=False)
    AM._scale_g()
    kT = KB * a.T
    ke, Ee, vole = electron_pool(AM, 200000, 0.30, 0.16, rng)
    kh, Eh, volh = hole_pool(AM, 200000, 0.30, rng)
    ef, _ = solve_ef(Ee, vole, a.n, a.T)
    fe = fermi((Ee - ef) / kT)
    fh = np.exp(np.minimum(Eh, 0.0) / kT)

    # states of direct events: triples drawn as in phonon_auger.py, then (triple, n4) in proportion to the energy weight
    states, labels = [], []
    m = 200000
    for cls, wcls in (('xx', 1 / 6), ('x-x', 1 / 6), ('xy', 4 / 6)):
        nt = max(1, int(round(a.ntrip * wcls)))
        i1, b1 = draw(fe, m, rng)
        i2, b2 = draw(fe, m, rng)
        i3, b3 = draw(fh, m, rng)
        k1, k2, k3 = ke[i1], ke[i2] @ ROT[cls].T, kh[i3]
        E4 = AM.E(k1 + k2 - k3)[:, NV:]
        dE = (Ee[i1, b1] + Ee[i2, b2] - Eh[i3, b3])[:, None] - E4
        P = np.exp(-0.5 * (dE / 0.012) ** 2) * (1 - fermi((E4 - ef) / kT))
        idx = rng.choice(P.size, size=nt, p=(P / P.sum()).ravel())
        t, j4 = np.unravel_index(idx, P.shape)
        for tt, jj in zip(t, j4):
            states += [(k1[tt], NV + b1[tt]), (k2[tt], NV + b2[tt]), (k3[tt], 1 + b3[tt]), (k1[tt] + k2[tt] - k3[tt], NV + jj)]
            labels += ['1', '2', '3', '4']
    ns = len(states)
    kcs = np.array([AM.cryst(k)[0] for k, _ in states])
    bk = [AM.m.bands(kc) for kc in kcs]
    ek = np.array([(e * RY_EV - AM.evbm) + np.r_[np.zeros(NV), np.full(len(e) - NV, AM.dsc)] for e, _ in bk])
    E0 = np.array([ek[i, n] for i, (_, n) in enumerate(states)])
    print(f'model ready ({time.time() - t0:.0f} s); {ns} states; E_F - CBM = {(ef - a.eg) * 1e3:.1f} meV', flush=True)

    # Importance sampling of the final state: for electrons 1, 2 the on-shell final states (within ~0.1 eV of the band
    # bottom) lie in the six valley pockets; for hole 3 in a cube around Gamma; for the hot electron 4 anywhere (uniform Q).
    # Gamma = (2 pi/hbar) (V_region/V_zone) < sum occ |g|^2 delta >_{k' uniform in region},  Q = k' - k.
    vz = abs(np.linalg.det(AM.bvec))
    lo = AM.kmin[0] - 0.30
    X = AM.tpa
    vbox = (X - lo) * (2 * 0.16) ** 2
    rots = [np.eye(3), -np.eye(3)] + [np.roll(np.eye(3), r, axis=0) * sg for r in (1, 2) for sg in (1, -1)]
    def draw_final(lab, rng):
        if lab == '4':
            return (rng.random(3) - 0.5) @ AM.bvec, 1.0
        if lab == '3':
            return rng.uniform(-0.30, 0.30, 3), 0.6 ** 3 / vz
        kk = np.array([rng.uniform(lo, X), rng.uniform(-0.16, 0.16), rng.uniform(-0.16, 0.16)])
        return rots[rng.integers(6)] @ kk, 6 * vbox / vz
    shift = np.r_[np.zeros(NV), np.full(AM.m.nbnd - NV, AM.dsc)]

    def gamma_one(i):
        k0, n = states[i]
        tot = 0.0
        rg = np.random.default_rng(1000 * a.seed + i)
        for _ in range(a.nq):
            kf, frac = draw_final(labels[i], rg)
            Q = kf - k0 if labels[i] != '4' else kf
            qc = AM.cryst(Q)[0]
            ekq, Ukq = AM.m.bands(kcs[i] + qc)
            r = AM.m.g(kcs[i], qc, eptmp=AM.gq(Q), e_k=bk[i], e_kq=(ekq, Ukq))
            g = r['g'][:, n, :] * RY_EV
            w = np.abs(r['w']) * RY_EV
            Em = ekq * RY_EV - AM.evbm + shift
            N = 1 / np.expm1(np.maximum(w, 1e-12) / kT)
            ok = w >= WMIN
            for sgn, occ in ((+1, N), (-1, N + 1)):
                D = E0[i] + sgn * w[None, :] - Em[:, None]
                dl = np.exp(-0.5 * (D / a.sigma) ** 2) / (a.sigma * np.sqrt(2 * np.pi))
                tot += frac * np.sum((np.abs(g) ** 2 * dl * occ[None, :])[:, ok])
        return 2 * np.pi * tot / a.nq                                     # hbar Gamma, eV

    global _G
    _G = gamma_one
    from multiprocessing import Pool
    with Pool(a.nproc) as pool:
        hG = np.array(pool.map(_call, range(ns), chunksize=1))
    lab = np.array(labels)
    per = {L: float(hG[lab == L].mean()) for L in '1234'}
    tot = hG.reshape(-1, 4).sum(1)
    res = dict(args=vars(a), hbarGamma_meV={L: 1e3 * v for L, v in per.items()},
               half_sum_meV=float(0.5e3 * tot.mean()), half_sum_err_meV=float(0.5e3 * tot.std() / np.sqrt(len(tot))),
               E_states_eV=E0.tolist(), labels=labels, seconds=time.time() - t0)
    if a.pa and a.direct:
        pa, di = json.load(open(a.pa)), json.load(open(a.direct))
        s = pa['eta_fit']['sigma']
        cdir = di['C'][str(s)]['C_cm6_s'] if str(s) in di['C'] else di['C'][f'{s}']['C_cm6_s']
        res['a_over_Cdir_fit_meV'] = 1e3 * pa['eta_fit']['a'] / cdir
        print(f"fitted a / C_direct = {res['a_over_Cdir_fit_meV']:.1f} meV;  predicted <sum hbar Gamma>/2 = "
              f"{res['half_sum_meV']:.1f} +- {res['half_sum_err_meV']:.1f} meV", flush=True)
    print('hbar*Gamma per particle (meV): ' + ', '.join(f'{L}: {v * 1e3:.2f}' for L, v in per.items()), flush=True)
    if a.out:
        json.dump(res, open(a.out, 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
