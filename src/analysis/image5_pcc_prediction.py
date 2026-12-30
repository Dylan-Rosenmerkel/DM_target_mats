"""Predicted Image_5 back-window Fe-55 PCC tail for each candidate collection profile (2026-12-02), in the observables of
the detector analysis: tail events per full-energy back-window K-alpha in
0.05-0.25, 0.25-0.5, 0.5-1, 1-2, 2-5.3 keV.

Model (light Monte Carlo, no fit):
  photons   Mn K-alpha 5.895 keV and K-beta 6.490 keV (K-beta/K-alpha 0.136); attenuation lengths in Si 29.0 / 37.6 um
            (NIST XCOM, as round 1). Wide-angle strip-foil illumination: incidence cosines mu drawn from
            f(mu) ~ mu (1 - exp(-TAU/mu)), TAU = 1.4 (self-absorption in the 25 um activated Fe foil, round 2); <cos> of absorbed
            photons is printed (round 2: 0.67-0.69). Depth below the Si back surface z = mu * Exp(lambda).
  dead stack absorbs ~1.5 um x (density ratio) of oxide/poly/nitride: a constant flux factor, it cancels in the per-K-alpha ratio.
  charge    n = E / 3.75 eV, Fano 0.119; collected k ~ Binomial(n, eta(z)).
  window    back-window events = z < Z_WIN (30 um: sigma within the round-2 back band); full-energy K-alpha = 5.7-6.1 keV.
Profiles: H0-H3 (cce_models.json), H4 135/185 K (cce_h4_manybody.json), P diffusion (cce_pdiff.json), linear 3.1 um ramp (user
round 2), Gumbel 1.7/3.1/4.0 um (user physics model), pysimdamicm table (DAMIC) stretched by k = 0.54 (round 2 best stretch).
    python src/analysis/image5_pcc_prediction.py   -> data/pcc/image5_pcc_prediction.json
"""
import json, os
import numpy as np

R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
P = os.path.join(R, 'data', 'pcc')
EPS, FANO, TAU, Z_WIN, NPH = 3.75, 0.119, 1.4, 30.0, 4_000_000
LINES = [(5.895, 29.0, 1.0), (6.490, 37.6, 0.136)]
BANDS = [(0.05, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 5.3)]
PYSIM_D = np.arange(0, 8.0, 0.5)
PYSIM_EPS = np.array([0.00781727, 0.027572, 0.0789126, 0.157685, 0.247863, 0.34214, 0.437597, 0.533334, 0.629258, 0.725383, 0.821692,
                      0.918136, 0.991682, 0.999804, 0.999997, 1.0])


def profiles():
    out = {}
    for f in ('cce_models.json', 'cce_h4_manybody.json', 'cce_pdiff.json'):
        d = json.load(open(os.path.join(P, f)))
        z = np.array(d['z_um'])
        for k, v in d['cce'].items():
            out[k] = (z, np.clip(np.array(v, float), 0, 1))
    z = np.linspace(0, 40, 4001)
    out['linear_3.1um'] = (z, np.clip(z / 3.1, 0, 1))
    c = np.log(-np.log(1 - np.array([0.1, 0.5, 0.9]))); beta, mu = np.polyfit(c, [1.7, 3.1, 4.0], 1)
    out['gumbel_1.7_3.1_4.0'] = (z, 1 - np.exp(-np.exp((z - mu) / beta)))
    out['pysim_table_k0.54'] = (z, np.interp(z, PYSIM_D * 0.54, PYSIM_EPS, right=1.0))
    return out


def main():
    rng = np.random.default_rng(7)
    # incidence cosines: f(mu) ~ mu (1 - exp(-TAU/mu)) on (0, 1], by rejection
    mu = rng.uniform(1e-3, 1, 3 * NPH); w = mu * (1 - np.exp(-TAU / mu))
    mu = mu[rng.uniform(0, w.max(), mu.size) < w][:NPH]
    res = {}
    for name, (zg, eta) in profiles().items():
        Etot, Zall = [], []
        for E0, lam, rel in LINES:
            n_ph = int(mu.size * rel / (1 + 0.136))
            m = mu[:n_ph]
            z = m * rng.exponential(lam, n_ph)
            keep = z < Z_WIN
            z = z[keep]
            n0 = E0 * 1e3 / EPS
            n = np.maximum(np.round(rng.normal(n0, np.sqrt(FANO * n0), z.size)), 0).astype(np.int64)
            k = rng.binomial(n, np.interp(z, zg, eta))
            Etot.append(k * EPS / 1e3); Zall.append(z)
        E = np.concatenate(Etot)
        nka = int(((E > 5.7) & (E < 6.1)).sum())
        row = {f'tail_{lo}_{hi}': float(((E >= lo) & (E < hi)).sum() / nka) for lo, hi in BANDS}
        row['eta_at_0'] = float(eta[0]); row['z50_um'] = float(np.interp(0.5, eta, zg)) if eta.max() >= 0.5 else None
        res[name] = row
    cos_abs = float(np.mean(mu))
    out = dict(doc=__doc__.split('\n\n')[0], mean_cos_incident=cos_abs, bands=BANDS, z_win_um=Z_WIN, predictions=res)
    json.dump(out, open(os.path.join(P, 'image5_pcc_prediction.json'), 'w'), indent=1)
    print(f'<cos> of incident photons {cos_abs:.3f}')
    print(f'{"profile":24s} {"eta(0)":>7s} {"z50":>5s} | ' + ' '.join(f'{lo:4.2f}-{hi:<4.2f}' for lo, hi in BANDS) + '  (tail events per back K-alpha)')
    for k, r in res.items():
        print(f'{k:24s} {r["eta_at_0"]:7.4f} {r["z50_um"] or float("nan"):5.2f} | ' + ' '.join(f'{r[f"tail_{lo}_{hi}"]:9.4f}' for lo, hi in BANDS))


if __name__ == '__main__':
    main()
