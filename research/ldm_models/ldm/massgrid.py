"""Adaptive mass grids, so that no limit curve has a kink that comes from sampling rather than physics (2026-12-15).

A limit curve is drawn as straight segments in log-log. It looks smooth when every segment follows the true curve: at the geometric
midpoint of each interval, the true value must match the mean of the two end values in log to within `tol`. refine() starts from a
base grid (kept, so benchmark masses such as 10, 100 and 1000 MeV stay), evaluates every interval's midpoint and bisects again
wherever the test fails. Thresholds (a component switches between no signal and a signal) are bisected until the interval is
narrower than `thr_ratio`, so each curve starts within a few per cent of its true threshold mass. Physical kinks (thresholds, charge
bins entering, data-grid edges) remain kinks; they are only resolved, not smoothed.

f(m) returns a float, a sequence of floats (all must stay below tol), or None; None, NaN and values <= 0 mean "no signal/limit".
"""
import numpy as np


def _arr(v):
    if v is None:
        return None
    a = np.array([np.nan if x is None else float(x) for x in np.atleast_1d(v)], float)
    a[~(a > 0)] = np.nan
    return a


def refine(f, masses, tol=0.02, max_depth=5, thr_ratio=1.03, thr_depth=8):
    """Returns (sorted masses evaluated, {mass: f(mass)} as given by f)."""
    raw, val = {}, {}

    def F(m):
        if m not in val:
            raw[m] = f(m)
            val[m] = _arr(raw[m])
        return val[m]

    def both(a, b):
        fa, fb = F(a), F(b)
        n = max(len(x) for x in (fa, fb) if x is not None) if (fa is not None or fb is not None) else 1
        full = lambda x: np.full(n, np.nan) if x is None else (x if len(x) == n else np.resize(x, n))
        return full(fa), full(fb), n

    def go(a, b, depth):
        fa, fb, n = both(a, b)
        sa, sb = np.isfinite(fa), np.isfinite(fb)
        if not (sa.any() or sb.any()):
            return                                         # no signal at either end: nothing to resolve
        threshold = bool(np.any(sa != sb))
        if threshold:
            if b / a < thr_ratio or depth >= thr_depth:
                return
        elif depth >= max_depth:
            return
        mid = float(np.sqrt(a * b))
        fm = F(mid)
        fm = np.full(n, np.nan) if fm is None else (fm if len(fm) == n else np.resize(fm, n))
        ok = sa & sb & np.isfinite(fm)
        err = np.abs(np.log(fm[ok]) - 0.5 * (np.log(fa[ok]) + np.log(fb[ok]))) if ok.any() else np.array([0.0])
        gap = np.any((sa & sb) & ~np.isfinite(fm))           # signal at both ends but not in between: resolve it
        if threshold or gap or err.max() > np.log1p(tol):
            go(a, mid, depth + 1)
            go(mid, b, depth + 1)

    ms = sorted(float(m) for m in masses)
    for m in ms:
        F(m)
    for a, b in zip(ms[:-1], ms[1:]):
        go(a, b, 0)
    out = sorted(val)
    return out, {m: raw[m] for m in out}


def kink_report(m, u, tol=0.05):
    """Diagnostic for an existing curve: largest relative deviation of each interior point from the log-log chord of its neighbours
    (a sampling kink shows up as a large value away from a threshold). Returns (max deviation, mass where it occurs)."""
    m, u = np.asarray(m, float), np.array([np.nan if x is None else x for x in u], float)
    ok = np.isfinite(u) & (u > 0)
    m, u = np.log(m[ok]), np.log(u[ok])
    if len(m) < 3:
        return 0.0, None
    t = (m[1:-1] - m[:-2]) / (m[2:] - m[:-2])
    d = np.abs(u[1:-1] - (u[:-2] + t * (u[2:] - u[:-2])))
    i = int(np.argmax(d))
    return float(np.expm1(d[i])), float(np.exp(m[i + 1]))
