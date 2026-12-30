"""Hole drift-diffusion in Si at the CCD fields from first-principles scattering rates: how large is kappa from field heating?
(2026-12-03)

Quantity: kappa = D_perp / (mu kT/e), the transverse diffusion in units of the Einstein value at the lattice temperature. Field
heating of the holes gives kappa > 1. The CCD measurements it is compared with are kept outside this public repository.

Model (ensemble Monte Carlo, holes, field F along z):
  bands     heavy (m 0.53) and light (m 0.16) holes, spherical parabolic (Si valence DOS masses; warping neglected)
  rates     acoustic deformation potential (~ T sqrt(E); energy exchange hbar*u_s*|k-k'| by a detailed-balance Metropolis step, see mc()) + non-polar optical phonon (hw = 63 meV, absorption ~ N,
            emission ~ N + 1 above threshold), detailed balance built in -> kappa = 1 at F -> 0 (checked).
            The two coupling strengths are FITTED to the EPW hole scattering rate 1/tau(E) = 2 Im Sigma / hbar of
            $DMT_WORK/epw/Si/{run_epw_hlw_gamma,.}/linewidth.elself.<T>K (dft/Si_epw/run_si_epw_holes2.sh), states within 0.3 eV
            below the VBM, at each temperature.
  output    drift velocity, mobility mu = v_d/F, transverse diffusion D_perp (from <dx^2 + dy^2>/4t), kappa = e D_perp / (mu k T)
            at F = 0 (check), 0.3, 0.6, 1.0, 1.4, 2.0 kV/cm, T = 135 and 185 K. Low-field mu vs measured (~2,700 cm^2/Vs at 135 K).
    python src/analysis/hole_field_mc.py [LINEWIDTH_DIR]   -> data/benchmarks/hole_field_mc.json
"""
import json, os, sys
import numpy as np
from scipy.optimize import least_squares

R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
HBAR, KB, QE, ME = 1.054571817e-34, 1.380649e-23, 1.602176634e-19, 9.1093837015e-31
MASS = np.array([0.53, 0.16]) * ME
HWOP = 0.063 * QE
US = 9.0e3                                                    # longitudinal sound velocity in Si [m/s] (inelastic acoustic exchange)
WORK = os.environ.get('DMT_WORK', os.path.expanduser('~/work'))
RATE_SCALE = float(os.environ.get('RATE_SCALE', 1.0))
MC_FIELDS = tuple(float(x) for x in os.environ.get('MC_FIELDS', '0,0.3,0.6,1.0,1.4,2.0').split(','))   # kV/cm; must include 0 and 0.3


def load_rates(T, d):
    f = os.path.join(d, f'linewidth.elself.{T}.000K')
    a = np.loadtxt(f, comments='#')
    E, im = -a[:, 2], a[:, 3]                                   # hole energy below the VBM, eV (positive)
    ok = (E > 0.002) & (E < 0.3) & (im > 0)
    return E[ok], 2 * im[ok] * 1e-3 * QE / HBAR               # 1/s


def dos_factor(E):                                             # sum over bands of m^{3/2} sqrt(E): final-state DOS weight
    return (MASS ** 1.5).sum() * np.sqrt(np.clip(E, 0, None))


def model_rate(E, ca, co, T):
    """total out-scattering rate of a hole at energy E (J): acoustic ca*T*g(E) + optical absorption co*N*g(E+hw) + emission co*(N+1)*g(E-hw)"""
    N = 1 / np.expm1(HWOP / (KB * T))
    return ca * T * dos_factor(E) + co * (N * dos_factor(E + HWOP) + (N + 1) * dos_factor(E - HWOP))


def fit_couplings(Ee, rate, T):
    E = Ee * QE
    f = lambda p: np.log(model_rate(E, np.exp(p[0]), np.exp(p[1]), T)) - np.log(rate)
    r = least_squares(f, [np.log(1e13 / (T * dos_factor(0.02 * QE))), np.log(1e13 / dos_factor(0.07 * QE))])
    return np.exp(r.x), float(np.sqrt(np.mean(r.fun ** 2)))


def mc(F_kVcm, T, ca, co, n=4000, t_end=2e-9, seed=1):
    """ensemble MC; returns v_d (m/s), D_perp (m^2/s), mean energy (meV)"""
    rng = np.random.default_rng(seed)
    F = F_kVcm * 1e5                                           # V/m
    N = 1 / np.expm1(HWOP / (KB * T))
    band = rng.choice(2, n, p=MASS ** 1.5 / (MASS ** 1.5).sum())
    m = MASS[band]
    k = rng.normal(0, 1, (n, 3)) * (np.sqrt(m * KB * T) / HBAR)[:, None]     # thermal start
    r = np.zeros((n, 3))
    Gmax = 1.2 * model_rate(np.array([0.6 * QE]), ca, co, T)[0]   # self-scattering ceiling (energies stay << 0.6 eV)
    t = 0.0; samples = []
    dt_rec = t_end / 400
    t_next = 0.2 * t_end
    while t < t_end:
        dt = rng.exponential(1 / Gmax)
        v = HBAR * k / m[:, None]
        r += v * dt + 0.5 * (QE * F / m)[:, None] * np.array([0, 0, 1.0]) * dt ** 2   # hole accelerates along +z (field direction)
        k[:, 2] += QE * F * dt / HBAR
        t += dt
        E = (HBAR * np.linalg.norm(k, axis=1)) ** 2 / (2 * m)
        g_ac = ca * T * dos_factor(E); g_ab = co * N * dos_factor(E + HWOP); g_em = co * (N + 1) * dos_factor(E - HWOP)
        u = rng.uniform(0, Gmax, n)
        Enew = np.where(u < g_ac, E, np.where(u < g_ac + g_ab, E + HWOP, np.where(u < g_ac + g_ab + g_em, E - HWOP, -1.0)))
        real = Enew >= 0
        ac = real & (u < g_ac)                                  # acoustic events: absorb/emit hbar*u_s*q, q = |k - k'|
        if ac.any():
            # Detailed balance by construction (Metropolis, 2026-12-03). The total acoustic rate stays the EPW-fitted ca*T*g(E)
            # (so the mobility is unchanged); each event proposes an exchange hw = hbar u_s q, q = k sqrt(2(1 - cos)), cos uniform
            # (p(hw|E) ~ hw/E), absorb or emit with probability 1/2, and is accepted with
            #   min(1, exp(-(E' - E)/kT))   [= pi_j(E') p(hw|E') / (pi_j(E) p(hw|E)) with the JUMP-chain target pi_j = rate(E) x
            #   sqrt(E) exp(-E/kT) ~ E exp(-E/kT): events occur at rate ~ sqrt(E), so the time-averaged distribution is pi_j / rate],
            # only if the reverse proposal is possible (hw <= 2 hbar u_s k(E')); otherwise the event is elastic. F = 0 then relaxes to
            # <E> = 3kT/2 exactly. Energy-relaxation rate is approximate (rejections slow it), the momentum relaxation is exact.
            # (Previous versions over-cooled: <E> 11.4 / 7.9 meV instead of 17.5 meV at 135 K.)
            mm_ = m[ac]; E0 = E[ac]
            kmag = np.sqrt(2 * mm_ * E0) / HBAR
            cth = rng.uniform(-1, 1, ac.sum())
            hw = HBAR * US * kmag * np.sqrt(2 * (1 - cth))
            E1 = E0 + np.where(rng.uniform(0, 1, ac.sum()) < 0.5, hw, -hw)
            okr = (E1 > 0) & (hw <= 2 * US * np.sqrt(2 * mm_ * np.clip(E1, 0, None)))
            acc = okr & (rng.uniform(0, 1, ac.sum()) < np.exp(-(E1 - E0) / (KB * T)))
            Enew[ac] = np.where(acc, E1, E0)
        if real.any():
            # final band by DOS weight, isotropic direction (non-polar mechanisms)
            nb = rng.choice(2, real.sum(), p=MASS ** 1.5 / (MASS ** 1.5).sum())
            band[real] = nb; m = MASS[band]
            kk = np.sqrt(2 * m[real] * Enew[real]) / HBAR
            c = rng.uniform(-1, 1, real.sum()); ph = rng.uniform(0, 2 * np.pi, real.sum()); s = np.sqrt(1 - c ** 2)
            k[real] = kk[:, None] * np.stack([s * np.cos(ph), s * np.sin(ph), c], 1)
        if t >= t_next:
            samples.append((t, r[:, 0].copy(), r[:, 1].copy(), r[:, 2].copy(), np.mean(E) / QE * 1e3))
            t_next += dt_rec
    ts = np.array([s[0] for s in samples])
    zs = np.array([s[3].mean() for s in samples])
    xy2 = np.array([np.var(s[1]) + np.var(s[2]) for s in samples])
    vd = np.polyfit(ts, zs, 1)[0]; Dp = np.polyfit(ts, xy2, 1)[0] / 4
    return vd, Dp, float(np.mean([s[4] for s in samples]))


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else None
    cands = [d] if d else [os.path.join(WORK, 'epw', 'Si', 'run_epw_hlw_gamma'), os.path.join(WORK, 'epw', 'Si')]
    d = next(c for c in cands if c and os.path.exists(os.path.join(c, 'linewidth.elself.135.000K')))
    out = dict(linewidth_dir=d, temps={})
    for T in (135, 185):
        Ee, rate = load_rates(T, d)
        (ca, co), rms = fit_couplings(Ee, rate, T)
        # RATE_SCALE (2026-12-04): multiply both fitted couplings, to test how strongly kappa depends on the absolute scattering scale
        # (EPW mobilities miss the measured ones by up to ~2x); the energy dependence stays the EPW one.
        ca, co = ca * RATE_SCALE, co * RATE_SCALE
        row = dict(n_states=int(len(Ee)), fit_rms_log=rms, couplings=[float(ca), float(co)], rate_scale=RATE_SCALE, fields={})
        print(f'T = {T} K: {len(Ee)} EPW hole states (0-0.3 eV), rate fit rms(log) {rms:.2f}')
        for Fk in MC_FIELDS:
            vd, Dp, Em = mc(max(Fk, 1e-6), T, ca, co)
            if Fk == 0.0:
                Dp0 = Dp
                mu = None; kap = None
                print(f'   F = 0: D = {Dp * 1e4:.1f} cm^2/s (mean E {Em:.1f} meV, 3kT/2 = {1.5 * KB * T / QE * 1e3:.1f} meV)')
            else:
                mu = vd / (Fk * 1e5); kap = QE * Dp / (mu * KB * T)
                print(f'   F = {Fk:3.1f} kV/cm: v_d {vd * 100:.2e} cm/s  mu {mu * 1e4:7.0f} cm^2/Vs  D_perp {Dp * 1e4:6.1f} cm^2/s  '
                      f'kappa {kap:.2f}  <E> {Em:.1f} meV')
            row['fields'][f'{Fk}'] = dict(v_d_cm_s=vd * 100, mu_cm2_Vs=None if mu is None else mu * 1e4, D_perp_cm2_s=Dp * 1e4,
                                          kappa=kap, mean_E_meV=Em)
        row['einstein_check_kappa_low_field'] = QE * Dp0 / (row['fields']['0.3']['mu_cm2_Vs'] * 1e-4 * KB * T)
        out['temps'][str(T)] = row
    os.makedirs(os.path.join(R, 'data', 'benchmarks'), exist_ok=True)
    json.dump(out, open(os.path.join(R, 'data', 'benchmarks', os.environ.get('HOLE_MC_OUT', 'hole_field_mc.json')), 'w'), indent=1)   # HOLE_MC_OUT: e.g. hole_field_mc_soc.json


if __name__ == '__main__':
    main()
