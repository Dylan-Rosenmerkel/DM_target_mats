"""Diagnostics for data/benchmarks/darkelf_rate_check.json["diagnostics"]: re-integrate DarkELF's own integrand densely.
Run: ~/work/venv_darkelf/bin/python src/analysis/darkelf_quad_diag.py Si|Ge   (prints; numbers copied into the json)."""
import sys, io, contextlib, warnings, numpy as np
warnings.filterwarnings("ignore")
from scipy import integrate
from darkelf import darkelf
T = sys.argv[1]
with contextlib.redirect_stdout(io.StringIO()):
    de = darkelf(target=T, mX=1e6)
de.rhoX = 0.3e9
S = 1e-37


def setm(m, med):
    de.update_params(mX=m * 1e6, mMed=(0.0 if med == "light" else 1e3 * m * 1e6), v0kms=220, vekms=232, vesckms=544)


def dRdw_dense(w, n=20000):
    kmin, kmax = de.qmin(w), min(de.qmax(w), de.kmax)
    if kmin >= kmax:
        return 0.0
    ks = np.union1d(np.linspace(kmin, kmax, n), de._eps1_interp.grid[1][(de._eps1_interp.grid[1] > kmin) & (de._eps1_interp.grid[1] < kmax)])
    v = np.array([de.dRdomegadk_electron(w, k, S) for k in ks])
    return np.trapezoid(v, ks)


cases_w = [("light", 1, 1.41), ("light", 3, 1.41), ("heavy", 100, 1.41), ("heavy", 10, 1.41), ("heavy", 1000, 40.0)] if T == "Si" else \
          [("light", 1, 0.97), ("heavy", 100, 0.97), ("heavy", 1000, 40.0)]
for med, m, w in cases_w:
    setm(m, med)
    q = float(de.dRdomega_electron(w, sigmae=S))
    d = dRdw_dense(w)
    print(f"dRdw {T} {med} {m} MeV w={w}: DarkELF quad {q:.5g}  dense-trapz same integrand {d:.5g}  quad/dense {q/d:.4f}", flush=True)

Eg, e0 = de.E_gap, de.e0
cases_q = [("heavy", 0.5, 1), ("light", 0.5, 1), ("heavy", 100, 1)] if T == "Si" else [("heavy", 0.5, 1), ("light", 0.5, 1)]
for med, m, Q in cases_q:
    setm(m, med)
    lo, hi = Eg + (Q - 1) * e0, Eg + Q * e0
    q20 = float(de.dRdQ_electron([float(Q)], sigmae=S)[0])
    ws = np.linspace(lo, min(hi, de.omegaDMmax), 200)
    r = np.trapezoid(de.dRdomega_electron(ws, sigmae=S), ws)
    print(f"Qbin {T} {med} {m} MeV Q={Q}: DarkELF dRdQ (20 pts) {q20:.5g}  DarkELF dRdomega on 200 pts {r:.5g}  ratio200/20 {r/q20:.4f}", flush=True)
if T == "Ge":
    for med, m in [("light", 1), ("heavy", 1)]:
        setm(m, med)
        Eg = de.E_gap; wmax = min(de.ommax, de.omegaDMmax)
        ol = np.linspace(Eg, wmax, 200)
        dense = np.array([dRdw_dense(w, 4000) for w in ol])
        print(f"total {T} {med} {m} MeV: DarkELF R_electron {de.R_electron(threshold=Eg, sigmae=S):.5g}  dense-k same 200 omegas {np.trapezoid(dense, ol):.5g}", flush=True)
