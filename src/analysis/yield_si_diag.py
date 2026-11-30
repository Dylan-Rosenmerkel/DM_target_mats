"""Si near-threshold yield diagnostics (user 2026-11-25: "queue them"; ideas 1-4 after the item-g results). Base model: kcC_vert_loss
(momentum-conserving threshold with screened Coulomb, vertical photon first pair, momentum-conserving loss), D = 7.65e8 eV/cm.
Modes (python yield_si_diag.py <mode> ...):
  holes  : hole ionization scaled by s = 1, 0.5, 0.25, 0.1, 0  -> are holes why p2 is too high? (electron-injection fit must stay)
  temp   : each photon dataset at its own temperature (Canfield 300 K, WFC3 224 K, Lewis 163 K): Varshni gap
           Eg(T) = 1.170 - 4.73e-4 T^2 / (T + 636) eV, discrete phonon quanta with absorption at T
  joint  : one shared physics model (D) + a surface-escape probability per photon experiment (first-pair carriers above the Si/SiO2
           barrier, 3.15 eV electrons / 4.6 eV holes, lost with probability p before ionizing; UV absorption depth ~5-10 nm), fitted
           jointly to every Si dataset (Lewis p2 + eta, Canfield, WFC3 eta; Skipper eps 3.73 and Fano 0.119; Bauer & Ludeke electron
           injection): are all Si data consistent with one bulk model plus detector-specific surface losses?
  alda   : the base model with the ALDA-kernel loss function (specs/Si_alda.yaml package) instead of RPA
Output: data/benchmarks/yield_si_diag.json (one key per mode)
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
import yield_variants as yv                                    # noqa: E402
from dmtargets.ionization import CascadeELF                    # noqa: E402
from dmtargets.first_pair import QSplit                        # noqa: E402

OUT = os.path.join(ROOT, 'data', 'benchmarks', 'yield_si_diag.json')
NEV = int(os.environ.get('N_EVENTS', 2000))
D0 = 7.65e8
DATA = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))
LEW = DATA['lewis2025_pn']
LE = sorted({r['E_eV'] for rows in LEW.values() for r in rows if r['E_eV'] > 4.5})
P2L = {e: float(np.mean([r['p2'] for rows in LEW.values() for r in rows if r['E_eV'] == e])) for e in LE}
SG = {e: max(0.5 * float(np.ptp([r['p2'] for rows in LEW.values() for r in rows if r['E_eV'] == e])), 0.03) for e in LE}
BEEM = np.array(DATA['electron_injection_qy']['BauerLudeke1994_BEEM'])
BE = np.round(np.arange(2.0, 7.01, 0.5), 2)
PHOTON = {'Canfield1998_300K': 300.0, 'WFC3_Borders2010_224K': 224.0, 'Lewis2025_VUV4_IV_163K': 163.0}


def gap(T):
    return 1.170 - 4.73e-4 * T ** 2 / (T + 636.0)


_CACHE = {}


def inputs(pkg=None):
    key = pkg or 'rpa'
    if key not in _CACHE:
        pk = pkg or dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')
        E, nv, recip, Eg, f0, fC, lt = yv.si_inputs()
        _CACHE[key] = (yv.MaterialResponse.load(pk), yv.load('Si'), E, nv, fC, lt)
    return _CACHE[key]


def model(D=D0, T=None, hole_scale=1.0, escape=None, pkg=None, seed=7):
    m, d, E, nv, fC, lt = inputs(pkg)
    Eg = gap(T) if T else 1.16
    f = {0: fC[0], 1: (fC[1][0], fC[1][1] * hole_scale)}
    vert = QSplit(E, nv, Eg, mode='vertical', seed=11)
    kw = dict(discrete_phonons=True, T_K=T) if T else {}
    return CascadeELF(m, d['Ev'], d['gv'], d['Ec'], d['gc'], Eg, 0.063, D, d['V'], 2.329, seed=seed, effective_mass=True,
                      ii_factor=f, first_pair=vert, loss_table=lt, first_escape=escape, **kw)


def scores(mc, n=NEV):
    p2 = {e: float((mc.pairs(e, n) == 2).mean()) for e in LE}
    hi = mc.pairs(150.0, n)
    beem = [float(mc.pairs(e, n // 2, inject=0).mean()) for e in BE]
    bl = np.interp(BE, BEEM[:, 0], BEEM[:, 1])
    return dict(p2=p2, chi2_p2=float(sum(((p2[e] - P2L[e]) / SG[e]) ** 2 for e in LE)), eps=float(150.0 / hi.mean()),
                fano=float(hi.var() / hi.mean()), beem_rms=float(np.sqrt(np.mean((np.array(beem) - bl) ** 2))))


def save(key, val):
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    res[key] = val
    json.dump(res, open(OUT, 'w'), indent=1)


def holes():
    out = {}
    for s in (1.0, 0.5, 0.25, 0.1, 0.0):
        sc = scores(model(hole_scale=s))
        out[f'{s:g}'] = sc
        print(f'holes x{s:<5g} p2 {[round(v, 3) for v in sc["p2"].values()]} chi2_p2 {sc["chi2_p2"]:.1f} eps {sc["eps"]:.3f} '
              f'fano {sc["fano"]:.3f} beem_rms {sc["beem_rms"]:.3f}', flush=True)
    save('holes', dict(lewis_p2=[P2L[e] for e in LE], results=out))


def eta_at(mc, Es, n=NEV // 2):
    return [float(mc.pairs(e, n).mean()) for e in Es]


def temp():
    out = {}
    for ds, T in PHOTON.items():
        pts = np.array(DATA['eta_vs_E'][ds]); pts = pts[pts[:, 0] > 4.5]
        eta_T = eta_at(model(T=T), pts[:, 0]); eta_0 = eta_at(model(), pts[:, 0])
        out[ds] = dict(T_K=T, Eg=gap(T), E=pts[:, 0].tolist(), data=pts[:, 1].tolist(), model_T=eta_T, model_T0=eta_0,
                       mean_diff_T=float(np.mean(np.array(eta_T) - pts[:, 1])), mean_diff_T0=float(np.mean(np.array(eta_0) - pts[:, 1])))
        print(f'temp {ds:28s} T {T:5.0f} K  mean(model - data): at T {out[ds]["mean_diff_T"]:+.3f}, at 0 K-like {out[ds]["mean_diff_T0"]:+.3f}',
              flush=True)
    save('temp', out)


def joint():
    Ds = np.geomspace(5e8, 1.2e9, 5)
    ps = np.round(np.arange(0.0, 0.91, 0.1), 2)
    res = {}
    best = None
    for D in Ds:
        base = scores(model(D=D))
        c_bulk = ((base['eps'] - 3.73) / 0.04) ** 2 + ((base['fano'] - 0.119) / 0.010) ** 2 + (base['beem_rms'] / 0.05) ** 2 * len(BE)
        per = {}
        for ds, T in PHOTON.items():
            pts = np.array(DATA['eta_vs_E'][ds]); pts = pts[pts[:, 0] > 4.5]
            sig = 0.05
            trial = []
            for p in ps:
                mc = model(D=D, escape=(float(p), 3.15, 4.6))
                c = float(np.sum(((np.array(eta_at(mc, pts[:, 0])) - pts[:, 1]) / sig) ** 2))
                if ds.startswith('Lewis'):
                    p2 = {e: float((mc.pairs(e, NEV) == 2).mean()) for e in LE}
                    c += sum(((p2[e] - P2L[e]) / SG[e]) ** 2 for e in LE)
                trial.append(c)
            i = int(np.argmin(trial))
            per[ds] = dict(p_escape=float(ps[i]), chi2=float(trial[i]), chi2_p0=float(trial[0]))
        tot = c_bulk + sum(v['chi2'] for v in per.values())
        res[f'{D:.3g}'] = dict(D=float(D), bulk=base, chi2_bulk=float(c_bulk), datasets=per, chi2_total=float(tot),
                               chi2_total_no_escape=float(c_bulk + sum(v['chi2_p0'] for v in per.values())))
        print(f'joint D {D:.3g}: chi2 total {tot:.1f} (no escape {res[f"{D:.3g}"]["chi2_total_no_escape"]:.1f}); bulk {c_bulk:.1f}; '
              f'p_escape {[(k.split("_")[0], v["p_escape"]) for k, v in per.items()]}', flush=True)
        if best is None or tot < best[1]:
            best = (f'{D:.3g}', tot)
        save('joint', dict(results=res, best=best[0]))
    print('joint BEST', best, flush=True)


def alda():
    pk = dmt_expand('~/work/dmchain/Si/darkelf_recipe_alda/Si_darkelf_recipe_alda_lq.mrp.h5')
    if not os.path.exists(pk):
        print('alda: package missing', pk); return
    out = {'rpa': scores(model()), 'alda': scores(model(pkg=pk))}
    for k, v in out.items():
        print(f'alda {k:4s} p2 {[round(x, 3) for x in v["p2"].values()]} chi2_p2 {v["chi2_p2"]:.1f} eps {v["eps"]:.3f} fano {v["fano"]:.3f} '
              f'beem_rms {v["beem_rms"]:.3f}', flush=True)
    save('alda', out)


if __name__ == '__main__':
    for mode in sys.argv[1:] or ['holes', 'temp', 'joint']:
        t = time.time(); {'holes': holes, 'temp': temp, 'joint': joint, 'alda': alda}[mode](); print(f'{mode}: {time.time() - t:.0f} s', flush=True)
