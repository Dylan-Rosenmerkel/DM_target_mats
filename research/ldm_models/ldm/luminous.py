"""Luminous (de-excitation) inelastic DM with eV splittings in a Si Skipper-CCD: chi1 up-scatters in the matter around the CCD
(rock, shielding, the CCD itself) into chi2 = chi1 + delta, travels, and decays chi2 -> chi1 gamma; a decay *inside* the CCD bulk
gives a photon of energy omega = delta that is absorbed within nanometres and produces a mono-energetic charge line.

Literature: Feldstein, Graham & Rajendran PRD 82 (2010) 075019 ("luminous dark matter", dipole up-scattering in shielding/rock,
100 keV splittings); Pospelov, Weiner & Yavin PRD 89 (2014) 055008 (up-scatter outside, decay inside); Eby, Fox, Harnik & Kribs
JHEP 08 (2019) 060, arXiv:1904.09994 (Earth up-scattering, delta ~ 150-600 keV, Borexino/JUNO/CYGNUS); Eby, Fox & Kribs
arXiv:2312.08478 (magnetic iDM, keV splittings); Baryakhtar, Berlin, Liu & Weiner arXiv:2006.13918 Sec. 5 (dark-photon iDM:
Earth up-scattering off *nuclei* + dipole decay, Phi*/Phi_DM ~ f_inel sigma_p / 5e-34 cm^2, rate ~ 1/tau for tau > R_E/v; X-ray
diffuse flux); Emken, Frerick, Heeba & Kahlhoefer arXiv:2112.06930 (Earth up-scattering, down-scattering in the detector).
None treats eV splittings with sub-GeV DM in a CCD; that is what this module does.

------------------------------------------------------------------------------------------------------------------------------
1. Model. Pseudo-Dirac chi1, chi2 (m, m + delta), heavy dark photon (off-diagonal vector current, ldm.inelastic), plus a
   transition magnetic dipole (mu/2) chi2-bar sigma^{mu nu} chi1 F_{mu nu} that makes chi2 decay:
       Gamma(chi2 -> chi1 gamma) = mu^2 delta^3 / pi              (Feldstein et al. 2010; Chang, Weiner & Yavin 2010)
   Without the dipole the only decays are chi2 -> chi1 3gamma, 2nu: lifetime >> age of the Universe (Baryakhtar et al. Sec. 2)
   - no luminous signal; then chi2 only de-excites by collisions, which is the exothermic iDM of ldm.inelastic with f = f_*
   (point (b) of the study: R_exo = f_* x exothermic rate per f*sigma_e, nothing new to compute).
   Here tau is a free parameter (section 4) or tied to mu (section 6).

2. Up-scattering rates (all per sigma_e-bar = 1 cm^2, the repository's reference cross section; heavy mediator; halo eta_shm).
   (i) coherent atomic scattering, chi1 A -> chi2 A, the atom left in its ground state (energy transfer to the lattice ~ meV,
       negligible against delta, so the static approximation with S(q) ~ 1 at q >> 2 pi/a is used). The dark photon couples to
       the electric charge, so the nucleus (Z) is screened by the atomic electrons:
           sigma_A(q) = sigma_e (mu_chiA/mu_chie)^2 [Z - F_e(q)]^2,      Z - F_e(q) = Z sum_i a_i q^2/(q^2 + (b_i/a_TF)^2)
       (Moliere's Thomas-Fermi screening, a_TF = 0.8853 a_0 Z^(-1/3)); nuclear form factor = 1 (q r_N < 0.02 for m <= 1 GeV).
       dsigma/dq = sigma_A q / (2 mu_chiA^2 v^2) with endothermic kinematics v >= v_min(q) = delta/q + q/(2 mu_chiA), so
           Gamma_A = n_chi sigma_e Z^2 / (2 mu_chie^2)  Int dq q S(q)^2 eta(v_min(q))            [per atom]
       (mu_chiA cancels except in v_min). Coherent Z^2 and (mu_chiA/mu_chie)^2 ~ (m/m_e)^2 make this channel 1e3-1e7 times the
       electron one: the nuclear scattering that is invisible in a CCD (meV recoils) is turned into an eV photon.
   (ii) electron excitations (ldm.inelastic.spectrum with delta > 0, Si QCDark2 loss function, all omega from the gap to 50 eV)
       - the same physics as the endothermic iDM signal; Si is used as a proxy for rock (SiO2 has ~the same valence-electron
       density, but its 9 eV gap would cut part of it: (ii) is an upper estimate; it is < 1e-3 of (i) anyway).

3. Steady-state decay density at the CCD. With P(x) the chi2 production per volume, chi2 velocity v* (fixed, default 300 km/s),
   decay length L = v* tau, and isotropic emission (the DM wind's anisotropy averages over a sidereal day), the decay density at
   the detector is
       D = Int dOmega/4pi Int_0^{l(Omega)} ds P(x - s Omega) exp(-s/L)/L  x  1/(1 + tau Gamma_down)
   (l = chord to the Earth's surface; Gamma_down = collisional de-excitation rate, which competes with decay). In a uniform
   infinite medium D = P for any tau: every up-scattering ends in a decay, so in the plateau tau << R_E/v* ~ 20 s the luminous rate
   per kg of the CCD equals the up-scattering rate per kg of the surroundings (times rho_surr/rho_Si), *independent of tau*.
   At a finite depth the plateau has two steps: L << depth (tau << ~5 ms): D = P_local; depth << L << R_E: only chi2 from below
   (and the local shielding) contribute, D ~ 0.65-0.75 P_local (the denser mantle compensates part of the lost upper half);
   L >> R_E (tau >> 20 s): D ~ P <chord>/L ~ 1/tau. Geometry: CCD at depth `depth_m` below a flat surface of a 3-layer Earth (crust 30 km
   rho 2.7 SiO2; mantle rho 4.5, SiO2 proxy (pyrolite has the same sum w Z^2/A to 2 %); core r < 3480 km rho 11 Fe); within
   `local_m` of the CCD the material is Si (CCD, and as a conservative proxy for Cu/Pb shielding, which have 2-5x the Z^2/A rho).

4. Signal. Decays in the CCD bulk: R_line [events/kg/yr] = D / rho_Si x f_abs(delta), a line at omega = delta. f_abs = 1 - escape:
   uniform isotropic emission in a slab of thickness t (0.67 mm) with absorption length l_abs = c/(2 omega kappa) (kappa from the
   measured optical constants, ldm.absorption data): P_esc = (l/t)(1/2 - E_3(t/l)); l_abs ~ 5-10 nm above 3.4 eV, so f_abs = 1.
   Photons from decays *outside* the CCD (vacuum gaps) enter through the surfaces, are absorbed within ~10 nm of the surface
   (back-side dead/partial-collection layer) and are conservatively not counted. Electron (ii) up-scatterings inside the CCD with
   tau v* < pixel size would add omega to the line; nuclear (i) ones deposit nothing, so the line is clean for any tau.

5. Validity. (a) chi1 attenuation/energy loss: each up-scattering costs delta, comparable to the kinetic energy (m v^2/2 ~ 5 eV at
   10 MeV); the rates assume the chi1 halo flux is unaltered, i.e. Gamma_up x R_E / v << 1 (from below) and x depth/v << 1
   (from above) - `ceiling()` gives the sigma_e above which this fails (the signal then saturates and drops). (b) collisional
   de-excitation: factor 1/(1 + tau Gamma_down) (negligible at the limits).

6. Self-consistent magnetic iDM (the dipole does both): chi1 A -> chi2 A through the dipole-charge interaction,
       dsigma/dq = 2 alpha mu^2 Z^2 S(q)^2 / q        (leading 1/E_R term of Banks, Fortin & Thomas 2010 / Chang, Weiner & Yavin
                                                       2010; the -1/(m_N m_chi v^2) term is < 2 m_chi/m_N, dropped)
       Gamma_A = n_chi 2 alpha mu^2 Z^2 Int dq S(q)^2/q zeta(v_min(q)),  zeta(v_min) = Int_{v>v_min} d^3v v f(v)
   with tau = pi/(mu^2 delta^3) (electron-dipole scattering and the dark photon neglected). Rate ~ mu^2 in the plateau, ~ mu^4
   when tau > R_E/v*.
"""
import numpy as np
from scipy.special import expn

from . import core, inelastic as I, absorption as AB
from .core import ALPHA, ME, AMU, KG, YEAR, GRAM, CM, HBARC_EV_CM, C_CM_S, RHO_DM_GEV_CM3, reduced_mass

A0_ANG = 0.529177
MU_B = np.sqrt(4 * np.pi * ALPHA) / (2 * ME)            # Bohr magneton [1/eV]
SEC = 1.0 / 6.582119569e-16                              # 1 s in 1/eV
R_EARTH_M = 6.371e6
T_CCD_M = 0.67e-3
RHO_SI = 2.33
# element: (Z, A)
ELEMENTS = {'O': (8, 15.999), 'Si': (14, 28.086), 'Fe': (26, 55.845), 'Mg': (12, 24.305), 'Cu': (29, 63.546), 'Pb': (82, 207.2)}
SIO2 = {'Si': 0.4674, 'O': 0.5326}
MATERIALS = {'Si': {'Si': 1.0}, 'SiO2': SIO2, 'Fe': {'Fe': 1.0}, 'Cu': {'Cu': 1.0}, 'Pb': {'Pb': 1.0}}
# Earth layers (outer radius [m], density [g/cc], material); the outermost applies down to the next
EARTH = [(R_EARTH_M, 2.7, 'SiO2'), (R_EARTH_M - 30e3, 4.5, 'SiO2'), (3.48e6, 11.0, 'Fe')]


def moliere_S(q_eV, Z):
    """(Z - F_e(q))/Z for Moliere's Thomas-Fermi screening (q in eV)."""
    a = 0.8853 * A0_ANG * Z ** (-1.0 / 3.0) / core.HBARC_EV_A            # 1/eV
    q2 = np.asarray(q_eV, float) ** 2
    return sum(ai * q2 / (q2 + (bi / a) ** 2) for ai, bi in ((0.10, 6.0), (0.55, 1.2), (0.35, 0.3)))


def _halo(halo):
    return core.halo_c(halo or core.HALO_SHM)


def _qgrid(m_chi_eV, M_eV, delta_eV, vmax, n=600):
    """q range where v_min(q) = |delta|/q ... <= vmax (endothermic: delta > 0), or all q up to 2 mu vmax (exothermic)."""
    mu = reduced_mass(m_chi_eV, M_eV)
    if delta_eV > 0:
        disc = 1 - 2 * delta_eV / (mu * vmax ** 2)
        if disc <= 0:
            return None
        lo, hi = mu * vmax * (1 - np.sqrt(disc)), mu * vmax * (1 + np.sqrt(disc))
    else:
        lo, hi = 1e-2, mu * vmax * (1 + np.sqrt(1 - 2 * delta_eV / (mu * vmax ** 2)))
    return np.geomspace(lo * (1 + 1e-9), hi * (1 - 1e-9), n), mu


def atomic_rate_per_atom(m_chi_eV, delta_eV, element, sigma_e_cm2=1.0, halo=None, rho=RHO_DM_GEV_CM3):
    """Dark-photon coherent atomic up-(delta>0) or down-(delta<0) scattering rate per target atom [1/s] (module doc 2.i)."""
    Z, A = ELEMENTS[element]
    v0, vE, vesc = _halo(halo)
    g = _qgrid(m_chi_eV, A * AMU, delta_eV, vE + vesc)
    if g is None:
        return 0.0
    q, mu = g
    vmin = np.abs(delta_eV / q + q / (2 * mu))
    integ = q * q * moliere_S(q, Z) ** 2 * core.eta_shm(vmin, v0, vE, vesc)
    n_chi = rho * 1e9 / CM ** 3 / m_chi_eV
    mue = reduced_mass(m_chi_eV, ME)
    rate = n_chi * sigma_e_cm2 * CM ** 2 * Z ** 2 / (2 * mue ** 2) * np.trapezoid(integ, np.log(q))   # eV
    return rate * SEC


def per_kg_year(per_atom_fn, material, *a, **kw):
    """Sum over the elements of a material: events / kg / yr."""
    tot = 0.0
    for el, w in MATERIALS[material].items():
        tot += w * KG / (ELEMENTS[el][1] * AMU) * per_atom_fn(*a, el, **kw) / SEC * YEAR
    return tot


def atomic_rate_kg(m_chi_eV, delta_eV, material='Si', halo=None):
    """Coherent atomic (screened nuclear) up-scattering rate per kg of material per year, per sigma_e = 1 cm^2."""
    return per_kg_year(atomic_rate_per_atom, material, m_chi_eV, delta_eV, halo=halo)


def electron_rate_kg(resp, m_chi_eV, delta_eV, halo=None):
    """Electron-excitation up-scattering rate per kg Si per year (all omega, ldm.inelastic), per sigma_e = 1 cm^2."""
    E, R = I.spectrum(resp, m_chi_eV, delta_eV, halo=halo)
    return float(np.trapezoid(R, E)) if len(E) > 1 else 0.0


# ----------------------------------------------------------------------------------------------------- speed distribution
def speed_dist(halo=None, n=4000):
    """Lab-frame speed distribution g(v) (normalised, speeds in c) of the truncated boosted Maxwellian (numerical)."""
    v0, vE, vesc = _halo(halo)
    v = np.linspace(1e-6, vesc + vE, n)
    c = np.linspace(-1, 1, 801)
    w2 = v[:, None] ** 2 + vE ** 2 + 2 * v[:, None] * vE * c[None, :]
    f = np.where(w2 < vesc ** 2, np.exp(-w2 / v0 ** 2), 0.0)
    g = v ** 2 * np.trapezoid(f, c, axis=1)
    return v, g / np.trapezoid(g, v)


def zeta(vmin, halo=None, _cache={}):
    """Int_{v > vmin} d^3v v f(v) [units of c]."""
    key = tuple(sorted((halo or {}).items()))
    if key not in _cache:
        v, g = speed_dist(halo)
        cum = np.concatenate([[0], np.cumsum(0.5 * (g[1:] * v[1:] + g[:-1] * v[:-1]) * np.diff(v))])
        _cache[key] = (v, cum[-1] - cum)
    v, tail = _cache[key]
    return np.interp(vmin, v, tail, right=0.0)


def mean_speed(halo=None):
    v, g = speed_dist(halo)
    return float(np.trapezoid(v * g, v))


def dipole_rate_per_atom(m_chi_eV, delta_eV, element, mu_dip_eV=1.0, halo=None, rho=RHO_DM_GEV_CM3):
    """Magnetic-dipole (charge-dipole) coherent atomic up-scattering per atom [1/s] for transition moment mu [1/eV] (doc 6)."""
    Z, A = ELEMENTS[element]
    v0, vE, vesc = _halo(halo)
    g = _qgrid(m_chi_eV, A * AMU, delta_eV, vE + vesc)
    if g is None:
        return 0.0
    q, mu = g
    vmin = np.abs(delta_eV / q + q / (2 * mu))
    integ = moliere_S(q, Z) ** 2 * zeta(vmin, halo)                              # dq/q -> d ln q
    n_chi = rho * 1e9 / CM ** 3 / m_chi_eV
    return n_chi * 2 * ALPHA * mu_dip_eV ** 2 * Z ** 2 * np.trapezoid(integ, np.log(q)) * SEC


def dipole_rate_kg(m_chi_eV, delta_eV, material='Si', mu_dip_eV=1.0, halo=None):
    return per_kg_year(dipole_rate_per_atom, material, m_chi_eV, delta_eV, mu_dip_eV=mu_dip_eV, halo=halo)


def tau_dipole_s(mu_dip_eV, delta_eV):
    """chi2 -> chi1 gamma lifetime [s] for a transition magnetic moment mu [1/eV]: Gamma = mu^2 delta^3 / pi."""
    return np.pi / (mu_dip_eV ** 2 * delta_eV ** 3) / SEC


# ----------------------------------------------------------------------------------------------------- geometry
def decay_density(p_kg, tau_s, v_star_kms=300.0, depth_m=1700.0, local_m=1.0, gamma_down_s=0.0, nc=161, nu=1500):
    """Steady-state chi2 decay density at the CCD [events / m^3 / yr] (doc 3).
    p_kg: dict material -> chi2 production per kg per yr ('Si', 'SiO2', 'Fe'). Returns (D, D / D_plateau_local)."""
    L = v_star_kms * 1e3 * tau_s
    P = {k: v * 1e3 for k, v in p_kg.items()}                    # per kg -> per (g/cc . m^3) = per tonne... rho[g/cc]*1e3 kg/m^3
    rd = R_EARTH_M - depth_m
    cs, wc = np.polynomial.legendre.leggauss(nc)
    tot = 0.0
    for c, w in zip(cs, wc):
        smax = -rd * c + np.sqrt(R_EARTH_M ** 2 - rd ** 2 * (1 - c ** 2))
        # local zone (Si) up to local_m, then the Earth layers
        u_loc = -np.expm1(-min(local_m, smax) / L)
        val = u_loc * RHO_SI * P['Si']
        if smax > local_m:
            umax = min(-np.expm1(-smax / L), 1 - 1e-12)
            if umax > u_loc:
                u = np.linspace(u_loc, umax, nu)
                s = -L * np.log1p(-u)
                r = np.sqrt(rd ** 2 + s ** 2 + 2 * rd * s * c)
                rp = np.zeros_like(r)
                for rout, dens, mat in EARTH:            # inner layers overwrite
                    rp = np.where(r <= rout, dens * P[mat], rp)
                val += np.trapezoid(rp, u)
        tot += 0.5 * w * val
    D = tot / (1 + tau_s * gamma_down_s)
    return D, (D / (RHO_SI * P['Si']) if P['Si'] > 0 else 0.0)


# ----------------------------------------------------------------------------------------------------- photon absorption
def absorption_length_m(omega_eV, path=AB.DATA):
    w, e1, e2 = AB.load_optical(path)
    n_c = np.sqrt(e1 + 1j * e2)
    kappa = np.interp(omega_eV, w, n_c.imag)
    return HBARC_EV_CM / (2 * omega_eV * np.maximum(kappa, 1e-30)) * 1e-2


def f_absorbed(omega_eV, t_m=T_CCD_M):
    """Fraction of photons emitted uniformly and isotropically inside a slab of thickness t that are absorbed in it."""
    l = absorption_length_m(omega_eV)
    x = t_m / l
    return float(1 - (1 / x) * (0.5 - expn(3, x)))


# ----------------------------------------------------------------------------------------------------- the line
def line_rate(m_chi_eV, delta_eV, tau_s, resp=None, halo=None, v_star_kms=300.0, depth_m=1700.0, electrons=True, details=False):
    """Luminous line rate in the CCD bulk [events / kg Si / yr] per sigma_e = 1 cm^2 (dark-photon up-scattering, free tau)."""
    p = {mat: atomic_rate_kg(m_chi_eV, delta_eV, mat, halo) for mat in ('Si', 'SiO2', 'Fe')}
    pe = electron_rate_kg(resp, m_chi_eV, delta_eV, halo) if (electrons and resp is not None) else 0.0
    for mat in p:                         # electron channel: Si loss function as proxy per unit mass (Fe: ignored, < 1e-3 anyway)
        p[mat] += pe if mat != 'Fe' else 0.0
    D, g = decay_density(p, tau_s, v_star_kms, depth_m)
    R = D / (RHO_SI * 1e3) * f_absorbed(delta_eV)
    if details:
        return R, dict(p_atomic_Si=p['Si'] - pe, p_electron_Si=pe, p_SiO2=p['SiO2'], p_Fe=p['Fe'], geom=g, f_abs=f_absorbed(delta_eV))
    return R


def line_spectrum(delta_eV, rate, half=0.05):
    """Triangle of area `rate` centred at delta (as scripts/run_limits.line_spectrum, the CCDarkSens line convention)."""
    E = delta_eV + np.array([-half, 0.0, half])
    return E, np.array([0.0, rate / half, 0.0])


def gamma_per_chi(p_kg_material, rho_gcc, m_chi_eV, sigma_e_cm2=1.0):
    """Per-particle (up- or down-) scattering rate [1/s] in a material from its per-kg rate at sigma_e = 1."""
    n_chi_cm3 = RHO_DM_GEV_CM3 * 1e9 / m_chi_eV
    return p_kg_material * sigma_e_cm2 * rho_gcc * 1e-3 / YEAR * SEC / n_chi_cm3 / 1e0


def ceiling(m_chi_eV, delta_eV, halo=None, depth_m=1700.0):
    """sigma_e [cm^2] at which a chi1 coming from above (overburden `depth_m` of rock) / from below (R_E) up-scatters once on average."""
    p = atomic_rate_kg(m_chi_eV, delta_eV, 'SiO2', halo)
    g = gamma_per_chi(p, 2.7, m_chi_eV)                  # 1/s per chi at sigma_e = 1
    v = mean_speed(halo) * C_CM_S * 1e-2                 # m/s
    return (v / (g * depth_m) if g > 0 else np.inf), (v / (g * R_EARTH_M) if g > 0 else np.inf)
