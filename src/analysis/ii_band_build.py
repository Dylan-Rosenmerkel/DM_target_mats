"""Build the band-resolved impact-ionization tables of Si for the cascade (dmtargets.ii_band; plan doc section 10).
Variants (loss function used in the rate integrand):
  base            shell-averaged RPA+LFE W, on-shell
  dir             W x direction factor A(q, w) from the Wannier pair spectrum (w <= 6 eV)
  brd{T}          collision broadening, Lorentzian HWHM gamma_kind(T) = hbar <Gamma_em + Gamma_ab> (EPW, 1.5-4 eV)
  dirbrd{T}       both
Outputs $DMT_WORK/ii_band/Si_band_tables.npz (+ a JSON summary in data/benchmarks/ii_band_tables.json).
Usage: python src/analysis/ii_band_build.py [--nk 24] [--per-shell 30] [--temps 163,213,233,300]
"""
import argparse, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402
import dmtargets.ii_band as B                              # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--nk', type=int, default=24); ap.add_argument('--per-shell', type=int, default=30)
    ap.add_argument('--temps', default='163,213,233,300'); ap.add_argument('--first-samples', type=int, default=1200)
    a = ap.parse_args()
    t0 = time.time()
    import yield_si_temperature as Y
    from dmtargets.material_response import MaterialResponse
    wdir = dmt_expand(os.environ.get('EPW_HOT', '~/work/epw/Si_hot'))
    model = B.wannier_model(wdir)
    import abinitio_switch as AB                          # DMT_ABINITIO=1: PBE package + ab initio gap, '_ab' outputs
    m = MaterialResponse.load(dmt_expand(AB.PKG))
    Eg = AB.eg(163.0, Y.eg_varshni)
    N = a.nk
    if AB.QPBANDS:                                         # G0W0 band energies for every tb_bands call below (BandRate, optical)
        from dmtargets.qp_bands import levels
        E0 = B.tb_bands(model, B.grid_frac(N))[0]; vbm0, cbm0 = E0[:, :4].max(), E0[:, 4:].min(); _tb = B.tb_bands

        def _tb_qp(model, kf, velocity=False):
            r = _tb(model, kf, velocity)
            return (levels(r[0], 4, vbm0, cbm0),) + tuple(r[1:])
        B.tb_bands = _tb_qp
        print(f'QP bands: Wannier edges vbm {vbm0:.4f} cbm {cbm0:.4f} eV kept, kinetic energies remapped', flush=True)
    R = B.BandRate(model, N, None, Eg)
    print(f'bands N={N}: gap(W) {R.cbm - R.vbm:.3f} scissor {R.scissor:+.3f} ({time.time() - t0:.0f} s)', flush=True)
    # ---- phonon broadening per T and kind from the EPW tables
    temps = [float(x) for x in a.temps.split(',')]
    _, tables = Y.epw_inputs()
    gam = {}
    for T in temps:
        Tf, tab = tables(T)
        for k in (0, 1):
            Et, em, ab, hw = (np.asarray(x, float) for x in tab[k])
            sel = (Et >= 1.5) & (Et <= 4.0)
            gam[(int(T), k)] = float(B.HBAR_EVS * np.mean(em[sel] + ab[sel]))
    print('gamma (eV):', {f'{T}K_{k}': round(g, 4) for (T, k), g in gam.items()}, flush=True)
    # ---- pair spectrum by symmetry-distinct displacement
    w_edges = np.arange(0.0, 14.0 + 1e-9, 0.05); f_edges = np.linspace(0, 1, 21); q_edges = np.arange(0.0, 1.65, 0.05)
    keys = {}
    disp = np.array(np.meshgrid(*[np.arange(N)] * 3, indexing='ij')).reshape(3, -1).T
    kid = np.zeros(len(disp), int); reps = []
    for t, d in enumerate(disp):
        kk = B.oh_key(R.Qv[d[0], d[1], d[2]])
        if kk not in keys:
            keys[kk] = len(reps); reps.append(d)
        kid[t] = keys[kk]
    mult = np.bincount(kid, minlength=len(reps))
    S = B.pair_spectrum(R.E, R.V, R.nv, R.cbm, R.scissor, R.Qv, w_edges, f_edges, None, reps)
    print(f'pair spectrum: {len(reps)} symmetry-distinct q ({time.time() - t0:.0f} s)', flush=True)
    qn_rep = np.array([R.Qn[d[0], d[1], d[2]] for d in reps])
    qb_rep = np.clip(np.searchsorted(q_edges, qn_rep) - 1, 0, len(q_edges) - 2)
    Stot = S.sum(-1)                                                           # (key, w)
    Sbar = np.zeros((len(q_edges) - 1, len(w_edges) - 1)); cnt = np.zeros(len(q_edges) - 1)
    for t in range(len(reps)):
        Sbar[qb_rep[t]] += mult[t] * Stot[t]; cnt[qb_rep[t]] += mult[t]
    Sbar /= np.maximum(cnt, 1)[:, None]
    A_key = np.where(Sbar[qb_rep] > 1e-6 * Sbar.max(), Stot / np.maximum(Sbar[qb_rep], 1e-300), 1.0)
    A_key[:, 0.5 * (w_edges[1:] + w_edges[:-1]) > B.W_DIR_MAX] = 1.0
    R.set_direction_factor(A_key[kid].reshape(N, N, N, -1), w_edges)
    split = np.zeros((len(w_edges) - 1, len(q_edges) - 1, len(f_edges) - 1))
    for t in range(len(reps)):
        split[:, qb_rep[t], :] += mult[t] * S[t]
    # ---- loss-function variants per kind
    base = B.Loss(m.q_invA, m.omega_eV, m.elf, float(m.E_gap_eV or 1.11))
    # NOTE: the package edge (scissored E_gap) is 1.11 eV; the Wannier scissor sets the band edges to Eg(163 K)
    losses = {k: {'base': (base, False), 'dir': (base, True)} for k in (0, 1)}
    for T in temps:
        for k in (0, 1):
            L = B.Loss(m.q_invA, m.omega_eV, m.elf, float(m.E_gap_eV or 1.11), gamma=gam[(int(T), k)])
            losses[k][f'brd{int(T)}'] = (L, False); losses[k][f'dirbrd{int(T)}'] = (L, True)
    variants = list(losses[0].keys())
    print(f'losses ready: {variants} ({time.time() - t0:.0f} s)', flush=True)
    # ---- shells
    E_sh = np.round(np.arange(Eg + 0.1, 8.0 + 1e-9, 0.1), 3)
    rng = np.random.default_rng(7)
    out = dict(E_shell=E_sh, w_edges=w_edges, q_edges=q_edges, f_edges=f_edges, split_wq_f=split, Eg=Eg,
               variants=np.array(variants), A_key=A_key, qn_key=qn_rep, mult_key=mult)
    summary = dict(Eg=Eg, gamma={f'{T}K_{k}': g for (T, k), g in gam.items()}, n_keys=len(reps), rates={})
    for kind in (0, 1):
        Ek = R.sets[kind][0]
        rate = {v: np.zeros(len(E_sh)) for v in variants}; spread = {v: np.zeros((len(E_sh), 2)) for v in variants}
        lossH = {v: np.zeros((len(E_sh), len(w_edges) - 1, len(q_edges) - 1)) for v in variants}
        for i, Es in enumerate(E_sh):
            sel = np.argwhere(np.abs(Ek - Es) < 0.05)
            if not len(sel):
                continue
            pick = sel[rng.choice(len(sel), min(a.per_shell, len(sel)), replace=False)]
            vals = {v: [] for v in variants}
            for p in pick:
                e0, w, q, res = R.state(kind, p[:3], p[3], losses[kind])
                for v, (G, g) in res.items():
                    vals[v].append(G)
                    H, _, _ = np.histogram2d(w.ravel(), q.ravel(), bins=[w_edges, q_edges], weights=g.ravel())
                    lossH[v][i] += H
            for v in variants:
                rate[v][i] = np.mean(vals[v]); spread[v][i] = np.percentile(vals[v], [10, 90])
            if i % 5 == 0:
                print(f'kind {kind} E {Es:.2f}: ' + ' '.join(f'{v} {rate[v][i]:.2e}' for v in variants) + f' ({time.time() - t0:.0f} s)', flush=True)
        for v in variants:
            out[f'rate_{v}_{kind}'] = rate[v]; out[f'p1090_{v}_{kind}'] = spread[v]; out[f'loss_{v}_{kind}'] = lossH[v].astype(np.float32)
            summary['rates'][f'{v}_{kind}'] = rate[v].tolist()
    # ---- first-collision ratio for optically excited carriers
    kf = B.grid_frac(N)
    Ew, Vw, vel = B.tb_bands(model, kf, velocity=True)
    nv = R.nv
    wopt = (np.abs(vel[:, nv:, :nv, :]) ** 2).sum(-1) / 3.0                    # (k, c, v) |v_cv|^2 averaged over polarisation
    dE = Ew[:, nv:, None] - Ew[:, None, :nv] + R.scissor
    for kind in (0, 1):
        sel = np.argwhere((dE > 2.0) & (dE < 9.0))
        p = wopt[sel[:, 0], sel[:, 1], sel[:, 2]]; p = p / p.sum()
        pick = sel[rng.choice(len(sel), a.first_samples, replace=False, p=p)]
        Ekin, G = [], []
        for kk, c, v in pick:
            idx = np.unravel_index(kk, (N, N, N)); n = c if kind == 0 else v
            e0, w, q, res = R.state(kind, idx, n, {'base': losses[kind]['base']})
            Ekin.append(e0); G.append(res['base'][0])
        Ekin = np.array(Ekin); G = np.array(G)
        shell = np.interp(Ekin, E_sh, rate['base'] if False else out[f'rate_base_{kind}'])
        eb = np.arange(0.0, 8.01, 0.25); Rb = np.full(len(eb) - 1, np.nan)
        for j in range(len(eb) - 1):
            s = (Ekin >= eb[j]) & (Ekin < eb[j + 1]) & (shell > 0)
            if s.sum() >= 8:
                Rb[j] = G[s].sum() / shell[s].sum()
        ok = np.isfinite(Rb)
        out[f'first_E_{kind}'] = 0.5 * (eb[1:] + eb[:-1])[ok]; out[f'first_R_{kind}'] = Rb[ok]
        summary[f'first_R_{kind}'] = dict(E=out[f'first_E_{kind}'].tolist(), R=Rb[ok].tolist())
        print(f'first-collision ratio kind {kind}: ' + ' '.join(f'{e:.2f}:{r:.2f}' for e, r in zip(out[f'first_E_{kind}'], Rb[ok])), flush=True)
    od = dmt_expand('~/work/ii_band'); os.makedirs(od, exist_ok=True)
    np.savez_compressed(dmt_expand(AB.BAND_TABLES), **out)
    summary['E_shell'] = E_sh.tolist()
    json.dump(summary, open(os.path.join(ROOT, 'data', 'benchmarks', f'ii_band_tables{AB.TAG}.json'), 'w'), indent=1)
    print(f'done ({time.time() - t0:.0f} s)', flush=True)


if __name__ == '__main__':
    main()
