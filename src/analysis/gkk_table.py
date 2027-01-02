"""State-to-state transition table from an EPW prtgkk run (dft/Si_epw/run_si_epw_soc_gkk.sh), for the full-band Monte Carlo
(hole_field_mc_fullband.py, S2S=<table.npz>).  2026-12-08.

EPW prints, for every fine q, initial k, band pair (ibnd, jbnd) and mode nu: the electron energies e_k, e_k+q [eV], the phonon
energy w [meV] and |g| [meV] (averaged over degenerate states). For holes (valence bands fully occupied, nondegenerate holes) the
rate of each transition is
    W = (2 pi / hbar) w_q |g|^2 [ (N+1) delta(e_k - e_k+q + w)  +  N delta(e_k - e_k+q - w) ]
          (hole emission: hole energy -w)   (hole absorption: hole energy +w)
with delta a Gaussian of width DEG (the EPW degaussw) and w_q = 1/NQF^3. Summed over transitions (with EPW's Fermi factor instead
of f = 1) this reproduces EPW's linewidth.elself to 1-2 % (prototype, 9 states).

Output npz (energies in meV above the VBM, i.e. hole energies; k, q cartesian in 2pi/a):
  k[s,3], band[s] (0 HH, 1 LH, 2 SO by energy order), e[s], tot_<T>[s] (1/s, f = 1), epw_<T>[s] (1/s, EPW linewidth, for the check)
  start[s+1] (CSR into transitions), q[t,3], jf[t] (final band 0-2), de[t] (hole energy change, meV), mode[t], rate_<T>[t] (1/s)
Only one state of each Kramers pair is kept as an initial state (identical rates); both are kept as final states.

  python gkk_table.py <run dir> [--nqf 24] [--deg 0.0025] [--prune 1e-4]
"""
import argparse, os, sys, time
import numpy as np

QE = 1.602176634e-19; HBAR = 1.054571817e-34; KB = 8.617333262e-2   # meV/K
B = np.array([[-1, -1, 1], [1, 1, 1], [-1, 1, -1]], float)           # fcc reciprocal vectors (2pi/a), QE ibrav=2 (crystal -> cart)
TEMPS = (135, 185)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('run'); ap.add_argument('--nqf', type=int, default=24)
    ap.add_argument('--deg', type=float, default=0.0025); ap.add_argument('--prune', type=float, default=1e-4)
    a = ap.parse_args()
    run = a.run; deg = a.deg * 1e3; wq = 1.0 / a.nqf ** 3; t0 = time.time()
    vbm = None
    for l in open(os.path.join(run, 'epw.out')):
        if 'Fermi energy is read from the input file' in l:
            vbm = float(l.split('=')[1].split()[0]) * 1e3; break
    assert vbm is not None, 'no Fermi energy line in epw.out'
    # ---- parse: keep only rows whose emission or absorption delta is non-negligible (|x| < 5 deg)
    K = {}; cols = {k: [] for k in ('ik', 'ib', 'jb', 'mode', 'q', 'de', 'em', 'ab', 'ek')}
    qc = None; ik = None; nrow = 0
    pref = np.pi * 2 * wq * 1e-3 * QE / HBAR          # rate [1/s] = 2 pi w_q g^2 [meV^2] delta [1/meV] * (1e-3 QE / hbar)
    with open(os.path.join(run, 'epw.out')) as f:
        for l in f:
            if 'coord.:' in l:
                p = l.split()
                c = np.array([float(x) for x in p[-3:]])
                if l.lstrip().startswith('iq ='):
                    qc = c @ B
                else:
                    ik = int(p[2]); K.setdefault(ik, c @ B)
                continue
            p = l.split()
            if len(p) != 7 or qc is None or ik is None:
                continue
            try:
                ib, jb, mo = int(p[0]), int(p[1]), int(p[2])
            except ValueError:
                continue
            nrow += 1
            if ib % 2 == 0:                                 # Kramers partner of ib-1: same rates
                continue
            g = float(p[6])
            if g == 0.0:
                continue
            ek, ekq, w = float(p[3]) * 1e3, float(p[4]) * 1e3, float(p[5])
            if w < 1e-3:
                continue
            xe = ek - ekq + w; xa = ek - ekq - w           # emission / absorption delta arguments (meV)
            de_ = de_a = None
            if abs(xe) < 5 * deg:
                cols['ik'].append(ik); cols['ib'].append(ib); cols['jb'].append(jb); cols['mode'].append(mo); cols['q'].append(qc)
                cols['de'].append(-w); cols['em'].append(1); cols['ab'].append(g * g * np.exp(-(xe / deg) ** 2)); cols['ek'].append(ek)
            if abs(xa) < 5 * deg:
                cols['ik'].append(ik); cols['ib'].append(ib); cols['jb'].append(jb); cols['mode'].append(mo); cols['q'].append(qc)
                cols['de'].append(+w); cols['em'].append(0); cols['ab'].append(g * g * np.exp(-(xa / deg) ** 2)); cols['ek'].append(ek)
    print(f'parsed {nrow} rows, kept {len(cols["ik"])} transitions in {time.time() - t0:.0f} s', flush=True)
    ik_ = np.array(cols['ik']); ib_ = np.array(cols['ib']); jb_ = np.array(cols['jb']); mo_ = np.array(cols['mode'], np.int8)
    q_ = np.array(cols['q'], np.float32); de_ = np.array(cols['de']); em_ = np.array(cols['em'], bool)
    g2d = np.array(cols['ab']) / (deg * np.sqrt(np.pi)); ek_ = np.array(cols['ek'])
    w_ = np.abs(de_)
    rates = {}
    for T in TEMPS:
        N = 1 / np.expm1(w_ / (KB * T))
        rates[T] = pref * g2d * np.where(em_, N + 1, N)       # (2pi/hbar) w_q g^2 delta = 2 ImSigma / hbar  (pi w_q g^2 delta = ImSigma)
    # ---- initial states: (ik, ib) -> band index by energy order at that k (ib 7 -> HH, 5 -> LH, 3 -> SO)
    ibs = np.unique(ib_); bmap = {b: i for i, b in enumerate(sorted(ibs, reverse=True))}
    key = ik_ * 100 + ib_
    order = np.argsort(key, kind='stable'); key = key[order]
    u, first = np.unique(key, return_index=True)
    start = np.r_[first, len(key)]
    ks = np.array([K[x // 100] for x in u]); band = np.array([bmap[x % 100] for x in u], np.int8)
    e_s = vbm - ek_[order][first]
    jf = np.array([bmap.get(j - (j % 2 == 0), 0) for j in jb_[order]], np.int8)   # final Kramers pair -> band index
    out = dict(k=ks.astype(np.float32), band=band, e=e_s.astype(np.float32), start=start.astype(np.int64),
               q=q_[order], jf=jf, de=de_[order].astype(np.float32), mode=mo_[order], vbm_meV=vbm, nqf=a.nqf, deg_meV=deg)
    # de: hole energy change. Emission term delta(e_k - e_k+q + w): the electron energy rises by w, so the hole energy
    # (vbm - e) drops by w -> de = -w with N+1; absorption -> de = +w with N.
    # ---- check: totals vs EPW linewidth (EPW uses the Fermi factor at the VBM; we use f = 1 -> compare far from the VBM)
    for T in TEMPS:
        r = rates[T][order]; tot = np.add.reduceat(r, start[:-1]) if len(r) else np.zeros(len(u))
        keep = np.zeros(len(r), bool)
        for s in range(len(u)):
            sl = slice(start[s], start[s + 1]); keep[sl] |= r[sl] > a.prune * tot[s]
        out[f'rate_{T}'] = r.astype(np.float32); out[f'tot_{T}'] = tot
        lw = np.loadtxt(os.path.join(run, f'linewidth.elself.{T}.000K'), comments='#')
        if lw.shape[1] == 5:
            kk = lw[:, 0].astype(int) * 100 + lw[:, 1].astype(int)
            uu, inv = np.unique(kk, return_inverse=True); im = np.bincount(inv, weights=lw[:, 4])
            epw = dict(zip(uu, im * 2 * 1e-3 * QE / HBAR))
        else:
            epw = {int(x[0]) * 100 + int(x[1]): x[3] * 2 * 1e-3 * QE / HBAR for x in lw}
        out[f'epw_{T}'] = np.array([epw.get(x, np.nan) for x in u])
        rat = tot / out[f'epw_{T}']; m = (e_s > 3 * KB * T) & np.isfinite(rat)
        print(f'T {T}: {len(u)} initial states; table total / EPW linewidth (hole energy > 3kT, {m.sum()} states): '
              f'median {np.median(rat[m]):.3f}, 5-95% {np.percentile(rat[m], 5):.3f}-{np.percentile(rat[m], 95):.3f}', flush=True)
        out[f'keep_{T}'] = keep
    keep = out['keep_135'] | out['keep_185']
    # prune and rebuild CSR
    cnt = np.add.reduceat(keep.astype(int), start[:-1]); out['start'] = np.r_[0, np.cumsum(cnt)].astype(np.int64)
    for c in ('q', 'jf', 'de', 'mode', 'rate_135', 'rate_185'):
        out[c] = out[c][keep]
    for T in TEMPS:
        del out[f'keep_{T}']
    # sign check: absorption must raise the hole energy (de > 0) and carry N, emission lower it and carry N+1
    em_k = em_[order][keep]
    assert np.all((out['de'] > 0) == ~em_k), 'hole energy sign convention broken'
    np.savez_compressed(os.path.join(run, 'gkk_table.npz'), **out)
    print(f'wrote {run}/gkk_table.npz: {len(u)} states, {keep.sum()} transitions (pruned at {a.prune:g} of each state total), '
          f'{time.time() - t0:.0f} s', flush=True)


if __name__ == '__main__':
    main()
