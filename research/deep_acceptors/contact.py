"""Dark holes from the back contact of a frozen p-type target.

A hole-blocking back contact (n+ silicon, or a metal) leaves a thin depleted sheet of ionised acceptors in the target. When the target
freezes, the sheet freezes too. Its field points towards the CCD, so it ADDS to the exposure field, and at the edge of the sheet there
are still neutral acceptors sitting in that field. They lose their holes by field-assisted emission, and those holes go to the CCD.

    u = band bending / kT_f;   ionised fraction  f = 1/(1 + K e^-u),  K = N_A/N_D - 1     (Fermi level pinned on the acceptor)
    F^2 = (2 kT_f/eps) [N_A ln((K + e^u)/(K + 1)) - N_D u]                                (first integral of Poisson's equation)

`emit` then follows the neutral acceptors in time with the field recomputed at every step (each lost hole leaves a fixed negative
charge, which raises the field behind it). Cures tested: a brief over-bias before the exposure, and a lightly doped spacer.
Units: V, cm, s, K, eV.
"""
import numpy as np

import dark_model as K_
import device as D
import model as M


def sheet(N_A, N_D, T_f, V_bi=1.1, n=4000):
    """Depth x (cm, growing towards the contact), sheet field F (V/cm) and neutral acceptors n0 (1/cm3) after freezing at T_f."""
    kT = M.KB * T_f
    K = N_A / N_D - 1
    u = np.geomspace(1e-2, V_bi / kT, n)
    lg = np.logaddexp(np.log(K), u) - np.log(K + 1)
    F = np.sqrt(2 * D.Q * kT / D.EPS * np.clip(N_A * lg - N_D * u, 1e-300, None))
    f = 1 / (1 + K * np.exp(-np.minimum(u, 700)))
    x = np.concatenate([[0], np.cumsum(0.5 * (1 / F[1:] + 1 / F[:-1]) * np.diff(u) * kT)])
    return x, F, N_A * (1 - f)


def rate(E_A, T, F, m=0.16):
    """Emission of a neutral acceptor (1/s): thermal over the field-lowered barrier, plus tunnelling."""
    return M.emission_rate(E_A, T, np.minimum(F, 0.98 * (E_A / M.poole_frenkel(1.0)) ** 2)) + K_.tunnel_rate(E_A, F, m)


def emit(E_A, T, x, F, n0, F_bulk, times, m=0.16):
    """Holes per pixel emitted by the sheet up to each of `times` (s) at bulk field F_bulk; returns (cumulative, n0 left, F left)."""
    n, Fs, out, t0 = n0.copy(), F.copy(), [], 0.0
    w = np.gradient(x)
    tot = 0.0
    for t in times:
        g = rate(E_A, T, Fs + F_bulk, m)
        dn = -n * np.expm1(-g * (t - t0))
        n -= dn
        Fs = Fs + D.Q / D.EPS * np.cumsum(dn * w)                    # x = 0 is the CCD side: charge at x' < x adds to F(x)
        tot += float(np.sum(dn * w)) * D.PIX
        out.append(tot); t0 = t
    return np.array(out), n, Fs


def exposure_dark(E_A, N_A, N_D, T, T_f, F_on, F_over=0.0, t_over=3600.0, wait=3600.0, days=7.0, V_bi=1.1, m=0.16, n=4000, nt=400):
    """Mean dark holes per pixel and day in an exposure of `days` at F_on, after t_over at F_on + F_over and `wait` at F_on (dumped)."""
    x, F, n0 = sheet(N_A, N_D, T_f, V_bi, n)
    if F_over > 0:
        _, n0, F = emit(E_A, T, x, F, n0, F_on + F_over, np.geomspace(1e-9, t_over, nt), m)
    t = np.concatenate([np.geomspace(1e-9, wait, nt), wait + np.geomspace(1.0, days * 86400, 200)])
    c, _, _ = emit(E_A, T, x, F, n0, F_on, t, m)
    return (c[-1] - c[nt - 1]) / days


def bulk_overbias(E_A, N_A, T, F):
    """Holes per pixel and day freed in the bulk of the target at field F."""
    return N_A * D.PIX * M.T_UM * 1e-4 * rate(E_A, T, F) * 86400


def barrier_needed(T, F, goal=M.DARK_1E, m=0.16):
    """Smallest barrier (eV) between a conducting contact and the valence band: thermionic (image-lowered) plus tunnelling < goal."""
    J = lambda p: D.A_STAR * T**2 / D.Q * D.PIX * 86400 * (1e-300 + np.exp(-(p - 0.5 * M.poole_frenkel(F)) / (M.KB * T)) + np.exp(  # noqa: E731
        -4 * np.sqrt(2 * m * M.C.m_e) * p**1.5 / (3 * F * D.C_HBARC)))
    return M.brentq(lambda p: np.log(J(p) / goal), 1e-3, 2.0)
