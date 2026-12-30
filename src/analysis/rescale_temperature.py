"""Hole-MC inputs at new temperatures by Bose-factor rescaling of existing EPW results (2026-12-14).

The electron-phonon couplings |g|^2, phonon energies and the energy-conserving deltas do not depend on T; only the phonon
occupations do. Each state-to-state transition (gkk_table.py) carries its phonon energy w = |de| and its type (de < 0: emission,
weight N+1; de > 0: absorption, weight N), so
    rate_T = rate_Tref * f_T(w) / f_Tref(w),     f = N(w) + 1 (emission) or N(w) (absorption)
is exact for the table (up to the pruning of transitions below 1e-4 of each state total at 135 / 185 K).
The EPW linewidth files (production run_epw_hlw_gamma and the converged LW_CONV run) are rescaled per band and hole energy by
S_b(E; T) = <tot_T / tot_Tref> of the table states of band b near energy E (running median, 6 meV windows), which is exact
when the states of a (band, energy) cell share their phonon spectrum (they do to a few % -- see the 185 K validation below).

Output tree (OUT): epw/ (si_hr.dat, si_wsvec.dat, run_epw_hlw_gamma/ with the new linewidth.elself.<T>.000K), conv/ (LW_CONV
with the new files), gkk_table.npz (all rate_<T>, tot_<T>). Every other file is a symlink to the originals.

    python rescale_temperature.py --table T.npz --epw-dir D --lw-conv C --tref 135 --temps 300,100,250 --out OUT [--validate 185]
  --validate 185: build 185 K from 135 K instead of linking the real 185 K files, and compare with them (MC check: run the MC
  on OUT with MC_TEMPS=185 and compare with the real 185 K run).
Run: MC_TEMPS=300,100,250 LW_CONV=OUT/conv S2S=OUT/gkk_table.npz ... hole_field_mc_fullband.py OUT/epw
"""
import argparse, glob, json, os
import numpy as np

KB = 8.617333262e-2   # meV / K


def occ(w, T, em):
    n = 1.0 / np.expm1(w / (KB * T))
    return np.where(em, n + 1.0, n)


def band_rows(a, soc=True):
    """band index (0 HH, 1 LH, 2 SO) of every linewidth row, by hole-energy order at each k (as hole_field_mc_fullband._band_points)"""
    ik, E = a[:, 0].astype(int), -a[:, 2]
    grp = 2 if soc else 1
    b = np.full(len(a), 9, int)
    for k in np.unique(ik):
        idx = np.nonzero(ik == k)[0]; o = idx[np.argsort(E[idx], kind='stable')]
        for j in range(3):
            b[o[j * grp:(j + 1) * grp]] = j
    return b


def scale_fn(tab, T, tref):
    """S_b(E [meV]) = running median over table states of tot_T / tot_Tref"""
    e = tab['e'].astype(float); band = tab['band'].astype(int)
    out = []
    for j in range(3):
        m = band == j; ee = e[m]; r = tab[f'tot_{T}'][m] / tab[f'tot_{tref}'][m]
        o = np.argsort(ee); ee, r = ee[o], r[o]
        grid = np.arange(0, ee.max() + 3, 1.0)
        med = np.array([np.median(r[np.abs(ee - g) <= 3.0]) if np.any(np.abs(ee - g) <= 3.0) else np.nan for g in grid])
        ok = np.isfinite(med)
        out.append((grid[ok], med[ok]))
    return lambda b, E: np.array([np.interp(x, out[bb][0], out[bb][1]) if bb < 3 else 1.0 for bb, x in zip(b, E)]), out


def _ratio_fn(e, band, r, emax=50.0):
    e = np.asarray(e, float); band = np.asarray(band, int); cur = []
    for j in range(3):
        m = (band == j) & np.isfinite(r) & (r > 0); g = np.arange(0, emax + 3, 1.0)
        med = np.array([np.median(r[m][np.abs(e[m] - x) <= 3]) if np.sum(np.abs(e[m] - x) <= 3) >= 3 else np.nan for x in g])
        ok = np.isfinite(med); cur.append((g[ok], med[ok]) if ok.sum() >= 3 else (np.array([0.0, 1.0]), np.array([1.0, 1.0])))
    return lambda b, E: np.array([np.interp(x, cur[bb][0], cur[bb][1]) if (bb < 3 and x < emax) else 1.0 for bb, x in zip(b, E)])


def link_tree(src, dst, skip):
    os.makedirs(dst, exist_ok=True)
    for f in os.listdir(src):
        if f in skip:
            continue
        t = os.path.join(dst, f)
        if not os.path.lexists(t):
            os.symlink(os.path.realpath(os.path.join(src, f)), t)


def write_lw(src_file, dst_file, S, header):
    a = np.loadtxt(src_file, comments='#')
    assert a.shape[1] == 4, f'{src_file}: expected 4 columns (ik ibnd E ImSigma)'
    b = band_rows(a); E = -a[:, 2] * 1e3
    a2 = a.copy(); a2[:, 3] = a[:, 3] * S(b, E)
    with open(dst_file, 'w') as f:
        f.write(header)
        for r in a2:
            f.write(f'{int(r[0]):9d} {int(r[1]):10d} {r[2]:23.14E} {r[3]:23.14E}\n')
    return a, a2, b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--table', required=True); ap.add_argument('--epw-dir', required=True); ap.add_argument('--lw-conv', required=True)
    ap.add_argument('--tref', type=int, default=135); ap.add_argument('--temps', default='300,100,250'); ap.add_argument('--out', required=True)
    ap.add_argument('--validate', type=int, default=0)
    a = ap.parse_args()
    temps = [a.validate] if a.validate else [int(x) for x in a.temps.split(',')]
    os.makedirs(a.out, exist_ok=True)
    d = dict(np.load(a.table))
    w = np.abs(d['de'].astype(float)); em = d['de'] < 0
    st = d['start']; ns = len(d['e'])
    info = dict(table=a.table, epw_dir=a.epw_dir, lw_conv=a.lw_conv, tref=a.tref, temps=temps, validate=a.validate, checks={})
    real = {}
    # the table keeps transitions above 1e-4 of each state total (at 135 or 185 K): kept sums are 91 % (135 K) / 89 % (185 K) of
    # the full totals. The pruned tail is only known at 135 and 185 K: c(T) = tot / kept per state, linear in T through those two
    # points (clamped >= 1); in --validate mode the 185 K value is not used (c = c(tref)), so the check is blind.
    kept = {T: np.add.reduceat(d[f'rate_{T}'].astype(float), st[:-1]) for T in (135, 185)}
    cT = {T: d[f'tot_{T}'] / np.maximum(kept[T], 1e-300) for T in (135, 185)}
    info['pruned_tail_c'] = {str(T): float(np.median(cT[T])) for T in (135, 185)}
    for T in temps:
        if T == a.validate:
            real['rate'] = d[f'rate_{T}'].astype(float).copy(); real['tot'] = d[f'tot_{T}'].copy()
            c = cT[a.tref]
        else:
            c = np.maximum(cT[135] + (cT[185] - cT[135]) * (T - 135) / 50.0, 1.0)
        r = d[f'rate_{a.tref}'].astype(float) * occ(w, T, em) / occ(w, a.tref, em)
        d[f'rate_{T}'] = r.astype(np.float32); d[f'tot_{T}'] = np.add.reduceat(r, st[:-1]) * c
        info.setdefault('pruned_tail_c_used', {})[str(T)] = float(np.median(c))
        # EPW linewidths carry a Fermi factor (f < 1 near the VBM) that the table (f = 1) does not; the synthetic linewidth files
        # below are EPW(tref) x S and so carry the tref artifact. Give the table the same artifact ratio at T, so that the MC's
        # LW_F1=1 correction (table / EPW) turns them into f = 1 rates: EPW(tref) S x tot_tref / epw_tref.
        if T == a.validate:
            real['epw'] = d[f'epw_{T}'].copy()
        d[f'epw_{T}'] = d[f'tot_{T}'] * d[f'epw_{a.tref}'] / d[f'tot_{a.tref}']
        if T == a.validate:
            m = real['rate'] > 0
            info['checks']['table_rate_rescaled_over_real'] = dict(median=float(np.median(r[m] / real['rate'][m])),
                                                                 max_abs_dev=float(np.max(np.abs(r[m] / real['rate'][m] - 1))))
            q = real['tot'] > 0
            info['checks']['table_tot_rescaled_over_real'] = dict(median=float(np.median(d[f'tot_{T}'][q] / real['tot'][q])),
                                                                p5=float(np.percentile(d[f'tot_{T}'][q] / real['tot'][q], 5)),
                                                                p95=float(np.percentile(d[f'tot_{T}'][q] / real['tot'][q], 95)))
    np.savez_compressed(os.path.join(a.out, 'gkk_table.npz'), **d)
    hdr = '# Electron linewidth = 2*Im(Sigma) (meV)\n#      ik       ibnd                 E(ibnd)      Im(Sigma)(meV)\n'
    # epw dir: bands + production linewidths
    os.makedirs(os.path.join(a.out, 'epw'), exist_ok=True)
    for f in ('si_hr.dat', 'si_wsvec.dat'):
        t = os.path.join(a.out, 'epw', f)
        if os.path.exists(os.path.join(a.epw_dir, f)) and not os.path.lexists(t):
            os.symlink(os.path.realpath(os.path.join(a.epw_dir, f)), t)
    targets = {'prod': (os.path.join(a.epw_dir, 'run_epw_hlw_gamma'), os.path.join(a.out, 'epw', 'run_epw_hlw_gamma')),
               'conv': (a.lw_conv, os.path.join(a.out, 'conv'))}
    for T in temps:
        S, curves = scale_fn(d, T, a.tref)
        info['checks'][f'S_{T}'] = {f'band{j}': {f'{int(e)}meV': float(np.interp(e, c[0], c[1])) for e in (2, 10, 20, 40, 60, 80, 120)}
                                     for j, c in enumerate(curves)}
        for name, (src, dst) in targets.items():
            fn = f'linewidth.elself.{T}.000K'
            link_tree(src, dst, skip={fn})
            a0, a1, b = write_lw(os.path.join(src, f'linewidth.elself.{a.tref}.000K'), os.path.join(dst, fn), S, hdr)
            if T == a.validate:
                rl = np.loadtxt(os.path.join(src, fn), comments='#')
                E = -rl[:, 2] * 1e3; rat = a1[:, 3] / np.maximum(rl[:, 3], 1e-12)
                # physical (f = 1) comparison: synthetic x R_tref vs real x R_T, R = table / EPW per band and energy
                Rr = _ratio_fn(d['e'], d['band'], real['tot'] / real['epw']); Rs = _ratio_fn(d['e'], d['band'], d[f'tot_{a.tref}'] / d[f'epw_{a.tref}'])
                rat = rat * Rs(b, E) / Rr(b, E)
                c = {}
                for j in range(3):
                    for lo, hi in ((5, 20), (20, 40), (40, 70), (70, 120)):
                        m = (b == j) & (E >= lo) & (E < hi) & (rl[:, 3] > 0)
                        if m.sum() > 5:
                            c[f'band{j}_{lo}-{hi}meV'] = dict(n=int(m.sum()), median=float(np.median(rat[m])),
                                                             p10=float(np.percentile(rat[m], 10)), p90=float(np.percentile(rat[m], 90)))
                info['checks'][f'linewidth_{name}_rescaled_over_real'] = c
    json.dump(info, open(os.path.join(a.out, 'rescale_info.json'), 'w'), indent=1)
    print(json.dumps(info['checks'], indent=1))


if __name__ == '__main__':
    main()
