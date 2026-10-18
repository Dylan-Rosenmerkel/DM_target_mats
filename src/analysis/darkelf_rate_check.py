"""Cross-check of rates.py against DarkELF (arXiv:2104.12786) with the SAME loss function (DarkELF's own tables).

Run with a Python that has DarkELF installed (isolated venv, see docs/theory/rate_validation_darkelf.md):
    ~/work/venv_darkelf/bin/python src/analysis/darkelf_rate_check.py Si  [Ge GaAs ...]  -> data/benchmarks/darkelf_rate_check_<T>.json
    python src/analysis/darkelf_rate_check.py --merge                                       -> data/benchmarks/darkelf_rate_check.json

Halo "ours" (default): DarkELF is set to OUR SHM (v0 220, vE 232, vesc 544 km/s, rho 0.3 GeV/cm^3).
Halo "darkelf": our rates.py is given DarkELF's defaults (v0 220, vE 240, vesc 500 km/s, rho 0.4 GeV/cm^3); totals only.
Each code keeps its own physical constants (alpha 1/137 vs 1/137.036, m_e 511 vs 510.999 keV, yr 365 vs 365.25 d);
the expected ratio from constants alone is printed as `const_ratio`.
"""
import os, sys, json, time, warnings
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
from dmtargets import constants as C, rates as R, halo                 # noqa: E402
from dmtargets.reference_elf import ReferenceELF                       # noqa: E402

OUT = os.path.join(ROOT, "data", "benchmarks")
MASSES_MEV = [0.5, 1, 3, 10, 100, 1000]
SIGMA = 1e-37  # cm^2
HALOS = {"ours": dict(v0=220.0, vE=232.0, vesc=544.0, rho=0.3), "darkelf": dict(v0=220.0, vE=240.0, vesc=500.0, rho=0.4)}


def const_ratio(mchi, med):
    """ours/DarkELF expected purely from the different constants (alpha, m_e, hbar c, year)."""
    a_o, a_d = C.alpha, 1 / 137.0
    me_o, me_d = C.m_e, 511e3
    mu = lambda me: mchi * me / (mchi + me)
    r = (a_d / a_o) * (mu(me_d) / mu(me_o)) ** 2 * (3.15576e7 / (86400 * 365.0)) * (1.9732e-5 / C.hbarc_eVcm) ** 2
    if med == "light":
        r *= ((a_o * me_o) / (a_d * me_d)) ** 4
    return r


def ours_rate(ref, m, med, rhoT, lo, hi, halo_key="ours", nw=300, nq=400, dense=False):
    h = HALOS[halo_key]
    eta_fn = lambda v: halo.eta(v, v0=C.kms(h["v0"]), vE=C.kms(h["vE"]), vesc=C.kms(h["vesc"]))
    # rates.py hard-codes vmax = C.vE + C.vesc for its default grids; with a non-default halo we pass explicit grids
    vmax = C.kms(h["vE"] + h["vesc"])
    wmax = min(hi, 0.5 * m * vmax**2)
    if wmax <= lo:
        return 0.0
    wg = np.linspace(lo, wmax, 1000 if dense else nw)
    qlo, qhi = max(lo / vmax, 1e-3), 2 * m * vmax
    if dense:
        qg = np.union1d(np.geomspace(qlo, qhi, 4000), ref.k[(ref.k > qlo) & (ref.k < qhi)])
    else:
        qg = np.geomspace(qlo, qhi, nq)
    r = R.scatter_rate_per_sigma(ref, m, rhoT, med, q_grid=qg, w_grid=wg, eta_fn=eta_fn)
    return r * SIGMA * h["rho"] / 0.3 * (0.3 * C.GeV / C.cm**3) / C.rho_chi


def ours_rate_default(ref, m, med, rhoT, lo, hi):
    """rates.py exactly as used in production: its own default q grid (400 log points) for the given omega grid."""
    wg = np.linspace(lo, hi, 300)
    return R.scatter_rate_per_sigma(ref, m, rhoT, med, w_grid=wg) * SIGMA


def ours_dRdw(ref, m, med, rhoT, w0, dense=False):
    """dR/domega from rates.py: a 2-point omega grid of width 2e-4 w0 around w0, divided by the width."""
    d = 1e-4 * w0
    wg = np.array([w0 - d, w0 + d])
    if dense:
        vmax = C.vE + C.vesc
        qlo, qhi = wg[0] / vmax, 2 * m * vmax
        qg = np.union1d(np.geomspace(qlo, qhi, 20000), ref.k[(ref.k > qlo) & (ref.k < qhi)])
        return R.scatter_rate_per_sigma(ref, m, rhoT, med, w_grid=wg, q_grid=qg) * SIGMA / (2 * d)
    return R.scatter_rate_per_sigma(ref, m, rhoT, med, w_grid=wg) * SIGMA / (2 * d)


def run_target(T):
    warnings.filterwarnings("ignore")
    import contextlib, io
    from darkelf import darkelf
    ref = ReferenceELF.from_darkelf(T)
    Eg, e0, rhoT = ref.meta["E_gap"], ref.meta["e0"], ref.meta["rhoT"]
    with contextlib.redirect_stdout(io.StringIO()):
        de = darkelf(target=T, mX=1e6)
    res = dict(target=T, elf_file=ref.meta["file"], E_gap=Eg, e0=e0, rhoT=rhoT, omega_max_table=ref.ommax,
               k_max_table=ref.kmax, sigma_e_cm2=SIGMA, rows=[])
    for med in ["heavy", "light"]:
        for mM in MASSES_MEV:
            m = mM * 1e6
            t0 = time.time()
            row = dict(mediator=med, m_chi_MeV=mM, const_ratio=const_ratio(m, med))
            for hk in ["ours", "darkelf"]:
                h = HALOS[hk]
                de.update_params(mX=m, mMed=(0.0 if med == "light" else 1e3 * m), v0kms=h["v0"], vekms=h["vE"],
                                 vesckms=h["vesc"])
                de.rhoX = h["rho"] * 1e9
                vmax = C.kms(h["vE"] + h["vesc"])
                wmax = min(ref.ommax, 0.5 * m * vmax**2)
                tot = {}
                # total omega > E_gap (DarkELF: 200-point linspace trapezoid, quad over k)
                tot["R_gt_Egap"] = (float(de.R_electron(threshold=Eg, sigmae=SIGMA)), ours_rate(ref, m, med, rhoT, Eg, wmax, hk),
                                    ours_rate(ref, m, med, rhoT, Eg, wmax, hk, dense=True))
                # DarkELF default: 2e- threshold E_gap + e0
                tot["R_ge_2e"] = (float(de.R_electron(sigmae=SIGMA)), ours_rate(ref, m, med, rhoT, Eg + e0, wmax, hk),
                                  ours_rate(ref, m, med, rhoT, Eg + e0, wmax, hk, dense=True))
                if hk == "ours":
                    # production call of rates.py (its own default q grid)
                    row["R_gt_Egap_rates_default_grid"] = float(ours_rate_default(ref, m, med, rhoT, Eg, wmax)) if wmax > Eg else 0.0
                    # float Q: DarkELF dRdQ_electron allocates np.zeros_like(Q), so integer Q truncates the rates to integers
                    dq = de.dRdQ_electron([1.0, 2.0, 3.0, 4.0], sigmae=SIGMA)
                    bins = []
                    for Q in range(1, 5):
                        lo, hi = Eg + (Q - 1) * e0, Eg + Q * e0
                        bins.append((float(dq[Q - 1]), ours_rate(ref, m, med, rhoT, lo, hi, hk, nw=200),
                                     ours_rate(ref, m, med, rhoT, lo, hi, hk, dense=True)))
                    tot["Q_bins"] = bins
                    ws = [w for w in [Eg + 0.3, 3.0, 5.0, 10.0, 20.0, 40.0] if w < 0.98 * wmax]
                    tot["dRdw"] = [(w, float(de.dRdomega_electron(w, sigmae=SIGMA)), float(ours_dRdw(ref, m, med, rhoT, w)),
                                    float(ours_dRdw(ref, m, med, rhoT, w, dense=True))) for w in ws]
                row[hk] = tot
            row["seconds"] = round(time.time() - t0, 1)
            res["rows"].append(row)
            o = row["ours"]["R_gt_Egap"]
            print(T, med, mM, "R>Eg DarkELF %.4g ours %.4g dense %.4g ratio %.4f" % (o[0], o[1], o[2], o[1] / o[0] if o[0] else np.nan),
                  row["seconds"], "s", flush=True)
    with open(os.path.join(OUT, f"darkelf_rate_check_{T}.json"), "w") as f:
        json.dump(res, f, indent=1)


def _ratio(a, b):
    return None if not b else a / b


def merge(targets=("Si", "Ge", "GaAs")):
    out = dict(description="rates.py vs DarkELF with identical ELF (DarkELF tables via dmtargets.reference_elf). "
               "Tuples are (DarkELF, ours, ours_dense). Ratios ours/DarkELF. sigma_e = 1e-37 cm^2, events/(kg yr).",
               halos=HALOS, targets={})
    for T in targets:
        p = os.path.join(OUT, f"darkelf_rate_check_{T}.json")
        if not os.path.exists(p):
            continue
        d = json.load(open(p))
        summ = []
        for r in d["rows"]:
            s = dict(mediator=r["mediator"], m_chi_MeV=r["m_chi_MeV"], const_ratio=r["const_ratio"])
            for hk in ["ours", "darkelf"]:
                for key in ["R_gt_Egap", "R_ge_2e"]:
                    a = r[hk][key]
                    s[f"{hk}_halo:{key}:DarkELF"] = a[0]
                    s[f"{hk}_halo:{key}:ratio"] = _ratio(a[1], a[0])
                    s[f"{hk}_halo:{key}:ratio_dense"] = _ratio(a[2], a[0])
            s["R_gt_Egap_rates_default_grid:ratio"] = _ratio(r["R_gt_Egap_rates_default_grid"], r["ours"]["R_gt_Egap"][0])
            s["Q_bins:DarkELF"] = [b[0] for b in r["ours"]["Q_bins"]]
            s["Q_bins:ratio"] = [_ratio(b[1], b[0]) for b in r["ours"]["Q_bins"]]
            s["Q_bins:ratio_dense"] = [_ratio(b[2], b[0]) for b in r["ours"]["Q_bins"]]
            s["dRdw:omega"] = [x[0] for x in r["ours"]["dRdw"]]
            s["dRdw:DarkELF"] = [x[1] for x in r["ours"]["dRdw"]]
            s["dRdw:ratio"] = [_ratio(x[2], x[1]) for x in r["ours"]["dRdw"]]
            s["dRdw:ratio_dense"] = [_ratio(x[3], x[1]) for x in r["ours"]["dRdw"]]
            summ.append(s)
        out["targets"][T] = dict(meta={k: d[k] for k in d if k != "rows"}, summary=summ, raw=d["rows"])
    with open(os.path.join(OUT, "darkelf_rate_check.json"), "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    if sys.argv[1:] == ["--merge"]:
        merge()
    else:
        for T in sys.argv[1:]:
            run_target(T)
