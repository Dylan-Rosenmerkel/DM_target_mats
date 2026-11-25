"""Material-dependent charge transport for a CCD-like sensor made of the target material (input to CCDarkSens patch 0003).

CCDarkSens models charge transport with the DAMIC-M fit for a fully depleted Si CCD (DiffusionPhysics.hh):

    sigma_xy(z)^2 = -A ln(1 - b z),     A = 803.25 um^2, b = 6.5e-4 1/um, thickness 670 um   (Si, ~140 K)

That form is the exact solution for a fully depleted layer with uniform net space charge rho = e N: the field falls linearly,
E(z) = E0 - (rho/eps) z, the drift time to the pixels is t(z) = int dz / (mu E), and the lateral spread is sigma^2 = 2 D t with the
Einstein relation D = mu kT / e, so the mobility cancels:

    sigma^2 = (2 kT / e) int_0^z dz'/E(z') = -A ln(1 - b z),   A = 2 kT eps / (e^2 N),   b = e N / (eps E0),
    E0 = V / d + e N d / (2 eps)                                   (field at the collecting surface, bias V, thickness d)

so the material enters through its permittivity eps, its net (compensated) dopant density N, and the operating point (T, V, d).
Three effects the Si fit leaves out matter for other materials, and above all for narrow-gap ones:

1. Charge loss in the drift. A carrier with lifetime tau survives exp(-t / tau) = exp(-sigma0^2 / (2 L^2)), L = sqrt(D tau) the
   collection length (patch 0003 applies this per carrier; collection_length_um in the CCDarkSens config, 0 = perfect).
2. Depletion. Full depletion needs V >= V_fd = e N d^2 / (2 eps); otherwise the depleted depth is W = sqrt(2 eps V / (e N)) and
   charge from the undepleted part is lost or smeared. N_max(d, V) = 2 eps V / (e d^2) is the purity requirement.
3. Thermal dark current. Generation in the depleted volume, G = n_i / (2 tau_g) (Shockley-Read-Hall), with
   n_i = sqrt(Nc Nv) exp(-Eg / 2kT), gives lambda_dc = G * pixel area * W * exposure. Exponential in Eg / T: a 30 meV gap needs
   ~1 K where Si (1.1 eV) is fine at 140 K. T_for_dark_current() inverts it.

Si validation (tests): with eps_r 11.7, T 140 K, d 670 um, N = 1.94e10 cm^-3 and V = 24 V, A and b reproduce the CCDarkSens defaults.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
import math

E = 1.602176634e-19        # C
KB = 1.380649e-23          # J/K
EPS0 = 8.8541878128e-12    # F/m
H = 6.62607015e-34         # J s
ME = 9.1093837015e-31      # kg
DAY = 86400.0


@dataclass
class TransportCard:
    """Transport parameters of a sensor made of one material. Units: SI-like names carry their unit."""
    name: str
    eps_r: float                    # static relative permittivity (electronic + lattice)
    Eg_eV: float                    # band gap at the operating temperature
    T_K: float = 140.0              # operating temperature
    N_net_cm3: float = 1e11         # net ionized dopant density in the depleted layer (|N_D - N_A|, after compensation/freeze-out)
    V_bias: float = 40.0            # bias across the sensor
    thickness_um: float = 670.0
    mu_cm2Vs: float = 450.0         # mobility of the collected carrier at T
    tau_s: float = 1e-3             # trapping/recombination lifetime of the collected carrier
    tau_gen_s: float = 1e-3         # SRH generation lifetime (dark current)
    m_dos_e: float = 1.09           # density-of-states masses (units of m_e) for n_i
    m_dos_h: float = 1.15
    pixel_um: float = 15.0
    exposure_s: float = 0.0         # 0 -> report dark current per day only
    note: str = ''

    # ---- electrostatics
    @property
    def eps(self):
        return self.eps_r * EPS0

    @property
    def rho(self):                  # C/m^3
        return E * self.N_net_cm3 * 1e6

    @property
    def d(self):                    # m
        return self.thickness_um * 1e-6

    def V_full_depletion(self):
        return self.rho * self.d ** 2 / (2 * self.eps)

    def depleted_um(self):
        return min(self.thickness_um, 1e6 * math.sqrt(2 * self.eps * self.V_bias / self.rho)) if self.rho > 0 else self.thickness_um

    def fully_depleted(self):
        return self.V_bias >= self.V_full_depletion()

    def N_max_cm3(self, thickness_um=None, V=None):
        """Largest net dopant density that a bias V still fully depletes over the given thickness."""
        d = (thickness_um or self.thickness_um) * 1e-6
        return 2 * self.eps * (V if V is not None else self.V_bias) / (E * d ** 2) / 1e6

    def E0(self):                   # V/m, field at the collecting surface (full depletion)
        return self.V_bias / self.d + self.rho * self.d / (2 * self.eps)

    # ---- CCDarkSens diffusion parameters
    def A_um2(self):
        return 2 * KB * self.T_K * self.eps / (E * self.rho) * 1e12

    def b_umInv(self):
        return self.rho / (self.eps * self.E0()) * 1e-6

    def sigma_um(self, z_um):
        x = 1 - self.b_umInv() * z_um
        return math.sqrt(-self.A_um2() * math.log(x)) if x > 0 else float('inf')

    # ---- charge loss
    def D_cm2s(self):
        return self.mu_cm2Vs * KB * self.T_K / E

    def collection_length_um(self):
        return math.sqrt(self.D_cm2s() * self.tau_s) * 1e4

    def survival(self, z_um):
        L = self.collection_length_um()
        return math.exp(-self.sigma_um(z_um) ** 2 / (2 * L * L))

    def mean_survival(self, n=400):
        """Depth-averaged collection efficiency (interactions uniform in depth)."""
        return sum(self.survival((i + 0.5) * self.thickness_um / n) for i in range(n)) / n

    # ---- dark current
    def n_i_cm3(self, T=None):
        T = T or self.T_K
        Nc = 2 * (2 * math.pi * self.m_dos_e * ME * KB * T / H ** 2) ** 1.5
        Nv = 2 * (2 * math.pi * self.m_dos_h * ME * KB * T / H ** 2) ** 1.5
        return math.sqrt(Nc * Nv) * math.exp(-self.Eg_eV * E / (2 * KB * T)) / 1e6

    def dark_current_per_pix_day(self, T=None):
        G = self.n_i_cm3(T) / (2 * self.tau_gen_s)                       # pairs / cm^3 / s
        vol = (self.pixel_um * 1e-4) ** 2 * self.depleted_um() * 1e-4      # cm^3
        return G * vol * DAY

    def T_for_dark_current(self, target_per_pix_day, lo=0.05, hi=400.0):
        """Temperature at which the bulk generation dark current equals the target (bisection in log)."""
        f = lambda T: math.log(max(self.dark_current_per_pix_day(T), 1e-300)) - math.log(target_per_pix_day)
        if f(hi) < 0:
            return hi
        if f(lo) > 0:
            return lo
        for _ in range(200):
            m = math.sqrt(lo * hi)
            lo, hi = (m, hi) if f(m) < 0 else (lo, m)
        return math.sqrt(lo * hi)

    # ---- outputs
    def ccdarksens_block(self):
        """Settings for the CCDarkSens scan config (patch 0003): detector thickness and the diffusion/collection block of the
        response (efficiency_mc / pattern MC); lambda_dc per pixel per exposure if exposure_s > 0."""
        blk = dict(thickness_mm=self.thickness_um / 1000.0,
                   diffusion=dict(A_um2=self.A_um2(), b_umInv=self.b_umInv(), alpha=1.0, beta_per_keV=0.0,
                                  thickness_um=self.thickness_um, collection_length_um=self.collection_length_um()))
        if self.exposure_s > 0:
            blk['lambda_dc_per_pixel'] = self.dark_current_per_pix_day() * self.exposure_s / DAY
        return blk

    def report(self, dc_target_per_pix_day=1e-3):
        fd = self.fully_depleted()
        r = dict(card=asdict(self), V_full_depletion_V=self.V_full_depletion(), fully_depleted=fd, depleted_um=self.depleted_um(),
                 N_max_cm3=self.N_max_cm3(), collection_length_um=self.collection_length_um(), D_cm2s=self.D_cm2s(),
                 n_i_cm3=self.n_i_cm3(), dark_current_per_pix_day=self.dark_current_per_pix_day(),
                 T_for_dc_target_K=self.T_for_dark_current(dc_target_per_pix_day), dc_target_per_pix_day=dc_target_per_pix_day)
        if fd:
            r.update(A_um2=self.A_um2(), b_umInv=self.b_umInv(), sigma_max_um=self.sigma_um(self.thickness_um),
                     mean_collection_efficiency=self.mean_survival())
        return r


# Si reference: the operating point that reproduces the CCDarkSens/DAMIC-M diffusion defaults (A 803.25 um^2, b 6.5e-4 /um).
# DAMIC-M CCDs at VSUB = 45.1 V, user's Fe-55 + muon analysis round 2 (docs/theory/user_pcc_diffusion_round2_2026-11-18.md), with the
# wide-angle Fe-55 strip-foil geometry: A = 185 um^2, B = 1.40e-3 /um, z_max = 669 um (no near-back cap), backside PCC linear ramp
# w = 3.1 +- 0.1 +- 0.1 um. At V_b = 45.1 V uniform doping gives N = 1.15e11 cm^-3, so A is ~1.4x the lattice value 2kT eps/(e^2 N).
# Round 1 (normal incidence: A 238, b 1.32e-3, w 5.0) is superseded.
SI_DAMICM_45V = dict(A_um2=185.0, b_umInv=1.40e-3, thickness_um=669.0, pcc_w_um=3.1)

SI_DAMICM = TransportCard('Si (DAMIC-M fit)', eps_r=11.7, Eg_eV=1.16, T_K=140.0, N_net_cm3=1.94e10, V_bias=24.0, thickness_um=670.0,
                          mu_cm2Vs=2000.0, tau_s=1e-3, tau_gen_s=1e-3, m_dos_e=1.09, m_dos_h=1.15,
                          note='holes collected (p-channel); mu(h, 140 K) ~ 2000 cm2/Vs; tau, tau_gen order-of-magnitude')


def pcc_efficiency(z_um, thickness_um, w_um=3.1, dead_um=0.0):
    """Backside partial charge collection: fraction of the charge collected for an interaction at depth z (z = 0 at the pixels,
    z = thickness at the back surface). Linear ramp from 0 at (thickness - dead) to 1 at (thickness - dead - w); 0 in the dead layer.
    w = 3.1 +- 0.1 (tape) +- 0.1 (method) um at 45 V (user's Fe-55 analysis round 2, wide-angle source geometry; round 1's 5.0 um
    assumed normal incidence). The dead-layer depth is not observable with Fe-55 (the SIMS-anchored physics model suggests ~1.4 um)."""
    import numpy as np
    x = (thickness_um - dead_um - np.asarray(z_um, float)) / max(w_um, 1e-12)
    return np.clip(x, 0.0, 1.0)


def depth_survival(A_um2, b_umInv, thickness_um, L_um, nz=200, pcc_w_um=0.0, pcc_dead_um=0.0):
    """Survival probabilities p(z) on a uniform depth grid (interactions uniform in depth): p = exp(-sigma0(z)^2 / (2 L^2)),
    sigma0^2 = -A ln(1 - b z), times the backside partial-charge-collection efficiency if pcc_w_um > 0 (each carrier collected with
    probability eta(z): binomial thinning, the same treatment as trapping). Returns an array of nz probabilities (equal weights)."""
    import numpy as np
    z = (np.arange(nz) + 0.5) * thickness_um / nz
    x = np.clip(1 - b_umInv * z, 1e-300, None)
    s2 = -A_um2 * np.log(x)
    p = np.exp(-s2 / (2 * L_um * L_um)) if L_um > 0 else np.ones(nz)
    if pcc_w_um > 0 or pcc_dead_um > 0:
        p = p * pcc_efficiency(z, thickness_um, pcc_w_um, pcc_dead_um)
    return p


def inverse_b_um(V_bias, N_cm3, thickness_um, eps_r=11.7):
    """1/b = eps_s V/(e N d) + d/2 (um): the bias dependence of the diffusion law for uniform doping. With d = 669 um and
    N = 9.3e10 cm^-3 this reproduces the user's empirical rule 1/b = 10.4 um/V * V_b + 334.5 um (2026-11-18 Fe-55 analysis)."""
    d = thickness_um * 1e-6
    return (eps_r * EPS0 * V_bias / (E * N_cm3 * 1e6 * d) + d / 2) * 1e6


def thin_ionization_table(rows, p_z):
    """Charge loss in the drift applied to a P(n_e|E) table: P'(m|E) = <sum_n P(n|E) Bin(m; n, p(z))>_z.
    rows: list of [E, P(1), P(2), ..., P(K)] (CCDarkSens charge_ionization table; P(0) implicit). Returns rows of the same shape;
    the lost probability goes to m = 0 (implicit, i.e. not listed). Exact for the n_e distribution; ignores the depth correlation
    between loss and cloud size in the pattern efficiency (second order: loss and spread both grow with depth)."""
    import numpy as np
    from scipy.stats import binom
    K = max(len(r) for r in rows) - 1
    n = np.arange(1, K + 1)
    # T[m, n] = <Bin(m; n, p)>_z  for m, n = 0..K
    T = np.zeros((K + 1, K + 1))
    for p in np.atleast_1d(p_z):
        T += binom.pmf(np.arange(K + 1)[:, None], np.arange(K + 1)[None, :], p)
    T /= len(np.atleast_1d(p_z))
    out = []
    for r in rows:
        P = np.zeros(K + 1); P[1:len(r)] = r[1:]
        Pm = T @ P
        out.append([r[0]] + Pm[1:].tolist())
    return out
