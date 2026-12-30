"""Convergence / physics-variant comparison of the hot-carrier electron-phonon rates (registry item 13; SOC item 3).

Every run of dft/Si_epw/run_si_epw_hot_conv.sh writes mode-resolved self-energies at T = 1 K and 135 K on ONE fixed list of
300 random k points ($DMT_WORK/epw/conv_klist_300.txt), so the ratio  run / reference  per state is paired (same k, same band
index up to the band structure itself) and the k-sampling noise largely cancels.

Per state s (all phonon branches summed):
    Gamma_em(s) = (n + 1) * 2 Im Sigma_1K / hbar          (emission kernel, exactly as dmtargets.eph.epw_energy_tables)
    Gamma_ab(s) = 2 Im Sigma_135K / hbar - Gamma_em(s)
    P_loss(s)   = sum_nu hw_nu (Gamma_em,nu - Gamma_ab,nu)   (net energy-loss rate, eV/s): the quantity the cascade's
                                                            phonon loss per pair actually depends on.
Kinetic energies: electrons E - CBM, holes VBM - E, with VBM / CBM the extremes of the SAME 300-k sample in each run (the sample
misses the true extrema by a few 10 meV, the same way in every run; this cancels in ratios at the 0.25 eV bin level).

Comparisons (reference first):
    convergence: Si_hot/run_hot_base (8^3/4^3 sp3d, nqf 16^3, degaussw 0.02)
                 vs run_hot_q24 (nqf 24^3), run_hot_d01 / d04 (smearing 0.01 / 0.04 eV), Si_hot_q6/run_hot_base (12^3/6^3 coarse)
    SOC:         Si/run_hot_base (no SOC, sp3 8 WF)  vs Si_soc/run_hot_base (SOC, sp3 16 WF)       [same Wannier recipe]
    quadrupoles: Si_soc/run_hot_base vs Si_soc_qp/run_hot_base
    SOC coarse:  Si_soc/run_hot_base vs Si_soc_c6/run_hot_base
Bin-wise ratios R(E) = <Gamma>_run / <Gamma>_ref (state means in bins), 1 sigma from a paired bootstrap over the k points.
The sp3 sets describe electrons only to ~2-3 eV above the CBM: those comparisons are restricted to E_e < EMAX_SP3_E.

usage: python src/analysis/epw_conv_compare.py [bins=0.25] [nboot=400]
output: data/si_ionization/epw_conv_compare.json (+ .pdf figure)
"""
import os, sys, re, json
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
from dmtargets.paths import expand as dmt_expand  # noqa: E402
from dmtargets.eph import read_elself, HBAR_EVS, KB_EV  # noqa: E402

E = dmt_expand('$DMT_WORK/epw')
OUT = os.path.join(ROOT, 'data', 'si_ionization', 'epw_conv_compare.json')
T_HOT = 135.0
EMAX = 8.0
EMAX_SP3_E = 2.0
RUNS = dict(base='Si_hot/run_hot_base', q24='Si_hot/run_hot_q24', d01='Si_hot/run_hot_d01', d04='Si_hot/run_hot_d04',
            q6='Si_hot_q6/run_hot_base', sp3='Si/run_hot_base', soc='Si_soc/run_hot_base', soc_qp='Si_soc_qp/run_hot_base',
            soc_c6='Si_soc_c6/run_hot_base')
PAIRS = [('q24', 'base', 'fine q 16^3 -> 24^3'), ('d01', 'base', 'smearing 0.02 -> 0.01 eV'), ('d04', 'base', 'smearing 0.02 -> 0.04 eV'),
         ('q6', 'base', 'coarse 8^3/4^3 -> 12^3/6^3 (no SOC, sp3d)'), ('soc', 'sp3', 'spin-orbit (sp3 Wannier, 8^3/4^3)'),
         ('soc_qp', 'soc', 'dynamical quadrupoles (SOC)'), ('soc_c6', 'soc', 'coarse 8^3/4^3 -> 12^3/6^3 (SOC sp3)')]
SP3 = {'sp3', 'soc', 'soc_qp', 'soc_c6'}


def hw_modes(run_dir):
    """Branch-mean phonon energies (eV) for the Bose factor: the coarse set's own matdyn if present, else Si_hot's."""
    for d in (os.path.join(run_dir, '..', 'matdyn'), os.path.join(E, 'Si_hot', 'matdyn')):
        f = os.path.join(d, 'si.freq.gp')
        if os.path.exists(f):
            return np.clip(np.loadtxt(f)[:, 1:], 0, None).mean(0) * 1.23984e-4, f
    raise FileNotFoundError('no matdyn/si.freq.gp')


def load_run(key):
    d = os.path.join(E, RUNS[key])
    fc, fT = os.path.join(d, 'linewidth.elself.1.000K'), os.path.join(d, f'linewidth.elself.{T_HOT:.3f}K')
    if not (os.path.exists(os.path.join(d, 'epw2.done')) and os.path.exists(fc) and os.path.exists(fT)):
        return None
    c, h = read_elself(fc), read_elself(fT)
    if len(c['E']) != len(h['E']) or not np.allclose(c['E'], h['E'], atol=1e-6):
        raise ValueError(f'{key}: 1 K and {T_HOT} K files hold different states')
    nmode = c['mode'].max() + 1
    hw_all, hwsrc = hw_modes(d)
    if len(hw_all) != nmode:
        raise ValueError(f'{key}: {nmode} modes in elself vs {len(hw_all)} in {hwsrc}')
    hw = hw_all[c['mode']]
    nB = 1.0 / np.expm1(np.maximum(hw, 1e-6) / (KB_EV * T_HOT))
    g1 = 2e-3 * c['imsig'] / HBAR_EVS; gT = 2e-3 * h['imsig'] / HBAR_EVS
    em = (nB + 1) * g1
    ab = gT - em                                   # not clipped per mode here: summed below, then checked
    key_s = c['ik'] * 100000 + c['ibnd']
    us, inv = np.unique(key_s, return_inverse=True)
    S = dict(ik=us // 100000, ibnd=us % 100000, E=np.bincount(inv, c['E']) / np.bincount(inv),
             em=np.bincount(inv, em), ab=np.bincount(inv, ab), loss=np.bincount(inv, hw * (em - ab)))
    ef = float(re.search(r'fermi_energy=([-0-9.]+)', open(os.path.join(d, 'epw2.in')).read()).group(1))
    # energies in elself are relative to E_F (EPW writes ekk - ef0); split valence / conduction at the largest gap near 0
    Es = np.sort(np.unique(np.round(S['E'], 6)))
    gaps = np.diff(Es); mid = 0.5 * (Es[1:] + Es[:-1])
    win = np.abs(mid) < 2.0
    j = np.argmax(np.where(win, gaps, -1))
    vbm_s, cbm = Es[j], Es[j + 1]
    # exact VBM (Gamma, not in a random sample): the run sets EF = VBM_scf + 0.3 (run_si_epw_hot_conv.sh); elself E is E - EF
    base = os.path.dirname(d) if os.path.basename(d).startswith('run_hot_') else d
    scf = next((f for f in (os.path.join(base, 'scf.out'), os.path.join(E, 'Si', 'scf.out')) if os.path.exists(f)), None)
    vbm = float(re.findall(r'highest occupied(?:, lowest unoccupied)? level \(ev\):\s+([-0-9.]+)', open(scf).read())[-1]) - ef
    if not (vbm - 0.3 < vbm_s <= vbm + 0.005):                         # 300 random k miss Gamma by up to ~0.2 eV
        raise ValueError(f'{key}: sample VBM {vbm_s:.4f} inconsistent with scf VBM {vbm:.4f} (relative to EF)')
    # CBM: the lower of the sample minimum and the nscf grid CBM (8^3 / 12^3 grids contain points near the Delta minimum)
    nscf = next((f for f in (os.path.join(d, 'nscf.out'), os.path.join(base, 'nscf.out')) if os.path.exists(f)), None)
    if nscf:
        m_ = re.findall(r'highest occupied, lowest unoccupied level \(ev\):\s+([-0-9.]+)\s+([-0-9.]+)', open(nscf).read())
        if m_:
            cbm = min(cbm, float(m_[-1][1]) - ef)
    if not (0.3 < cbm - vbm < 1.5):
        raise ValueError(f'{key}: implausible sample gap {cbm - vbm:.3f} eV')
    S['kind'] = np.where(S['E'] >= cbm - 1e-9, 0, 1)
    S['kin'] = np.where(S['kind'] == 0, S['E'] - cbm, vbm - S['E'])
    return dict(S=S, vbm=vbm, cbm=cbm, ef=ef, nk=len(np.unique(S['ik'])), nmode=int(nmode), dir=d, hw=hw_all.tolist())


def binned(S, kind, edges, ik_weights=None):
    sel = (S['kind'] == kind) & (S['kin'] >= edges[0]) & (S['kin'] < edges[-1])
    idx = np.digitize(S['kin'][sel], edges) - 1
    w = np.ones(sel.sum()) if ik_weights is None else ik_weights[S['ik'][sel]]
    n = np.bincount(idx, w, minlength=len(edges) - 1)
    out = {}
    for q in ('em', 'ab', 'loss'):
        out[q] = np.bincount(idx, w * S[q][sel], minlength=len(edges) - 1) / np.maximum(n, 1e-300)
    out['n'] = n
    return out


def compare(A, B, kind, edges, nboot, rng):
    """Ratio A/B of bin-mean rates with a paired bootstrap over k points (both runs share the k list)."""
    nk = max(A['S']['ik'].max(), B['S']['ik'].max()) + 1
    a, b = binned(A['S'], kind, edges), binned(B['S'], kind, edges)
    R = {q: a[q] / np.where(b[q] != 0, b[q], np.nan) for q in ('em', 'ab', 'loss')}
    boots = {q: [] for q in R}
    for _ in range(nboot):
        w = np.bincount(rng.integers(1, nk, nk - 1), minlength=nk).astype(float)    # EPW ik is 1-based
        ab_, bb_ = binned(A['S'], kind, edges, w), binned(B['S'], kind, edges, w)
        for q in R:
            boots[q].append(ab_[q] / np.where(bb_[q] != 0, bb_[q], np.nan))
    err = {q: np.nanstd(np.array(boots[q]), 0) for q in R}
    ok = (a['n'] >= 3) & (b['n'] >= 3)
    return dict(R=R, err=err, ok=ok, ref=b, run=a)


def main():
    D = dict(bins=0.25, nboot=400)
    for tok in sys.argv[1:]:
        k, v = tok.split('=', 1); D[k] = type(D[k])(v)
    edges = np.arange(0.0, EMAX + 1e-9, D['bins']); Ec = 0.5 * (edges[1:] + edges[:-1])
    runs = {k: load_run(k) for k in RUNS}
    print('runs:', {k: (None if v is None else f"nk {v['nk']}, gap(sample) {v['cbm'] - v['vbm']:.3f}") for k, v in runs.items()})
    rng = np.random.default_rng(1217)
    res = dict(E=Ec.tolist(), bins=D['bins'], T=T_HOT, runs={k: (None if v is None else dict(dir=v['dir'], nk=v['nk'],
               vbm=v['vbm'], cbm=v['cbm'], ef=v['ef'], nmode=v['nmode'])) for k, v in runs.items()}, pairs=[])
    for (k, ref, label) in PAIRS:
        if runs.get(k) is None or runs.get(ref) is None:
            res['pairs'].append(dict(run=k, ref=ref, label=label, status='missing')); continue
        row = dict(run=k, ref=ref, label=label, status='done')
        for kind, name in ((0, 'e'), (1, 'h')):
            c = compare(runs[k], runs[ref], kind, edges, D['nboot'], rng)
            emax = EMAX_SP3_E if (kind == 0 and (k in SP3 or ref in SP3)) else EMAX
            ok = c['ok'] & (Ec < emax)
            row[name] = {q: dict(R=np.where(ok, c['R'][q], np.nan).tolist(), err=np.where(ok, c['err'][q], np.nan).tolist())
                         for q in ('em', 'ab', 'loss')}
            row[name]['ref_em'] = c['ref']['em'].tolist(); row[name]['ref_loss'] = c['ref']['loss'].tolist()
            row[name]['n'] = c['ref']['n'].tolist(); row[name]['emax'] = emax
            r = np.array(row[name]['loss']['R'], float)
            # loss-rate-weighted summary over the window the cascade uses (phonon loss competes with ii above E_th)
            wgt = np.where(np.isfinite(r), np.array(c['ref']['n'], float), 0)
            row[name]['loss_mean'] = float(np.nansum(wgt * r) / max(wgt.sum(), 1e-300))
            row[name]['loss_maxdev'] = float(np.nanmax(np.abs(r - 1))) if np.isfinite(r).any() else None
            print(f"{k:7s}/{ref:5s} {name}: loss ratio mean {row[name]['loss_mean']:.3f}, max |dev| {row[name]['loss_maxdev']}")
        res['pairs'].append(row)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(res, open(OUT, 'w'), indent=1, default=float)
    print('wrote', OUT)
    plot(res)


def plot(res):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    done = [p for p in res['pairs'] if p['status'] == 'done']
    if not done:
        return
    Ec = np.array(res['E'])
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    for i, name in enumerate(('e', 'h')):
        for p in done:
            r = np.array(p[name]['loss']['R'], float); e = np.array(p[name]['loss']['err'], float)
            ax[i].errorbar(Ec, r, e, lw=1.2, capsize=0, label=p['label'])
        ax[i].axhline(1, color='0.5', lw=0.8); ax[i].set_xlabel(f"{'electron' if name == 'e' else 'hole'} kinetic energy (eV)")
        ax[i].set_xlim(0, EMAX)
    ax[0].set_ylabel('net phonon energy-loss rate / reference'); ax[0].set_ylim(0.6, 1.4)
    ax[1].legend(fontsize=7, frameon=False)
    fig.suptitle(f"EPW hot-carrier phonon rates at {res['T']:.0f} K: convergence and physics variants (paired, same 300 k)", fontsize=10)
    fig.tight_layout(); fig.savefig(OUT.replace('.json', '.pdf')); print('wrote', OUT.replace('.json', '.pdf'))


if __name__ == '__main__':
    main()
