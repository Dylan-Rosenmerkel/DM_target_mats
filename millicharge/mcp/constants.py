"""Natural units (hbar = c = k_B = 1), energies in eV; alpha in Gaussian units (e^2 = alpha)."""
ALPHA = 1 / 137.035999084
ME = 510998.95                     # electron mass, eV
MMU = 105.6583755e6                # muon mass, eV
HBARC_EV_CM = 1.973269804e-5       # eV cm
HBARC_EV_A = 1973.269804           # eV A
C_CM_S = 2.99792458e10
CM = 1.0 / HBARC_EV_CM             # 1 cm in 1/eV
SEC = 1.0 / 6.582119569e-16        # 1 s in 1/eV
YEAR = 365.25 * 86400.0 * SEC      # Julian year (CCDarkSens convention)
GRAM = 5.60958860e32               # 1 g in eV
KG = 1e3 * GRAM
AMU = 931.49410242e6               # eV
MPL = 1.220890e28                  # Planck mass, eV
RHO_DM_GEV_CM3 = 0.3               # local DM density (CCDarkSens convention)
HALO_SHM = dict(v0_kms=238.0, vE_kms=253.7, vesc_kms=544.0)   # CCDarkSens/QEdark-2023 standard halo
OMEGA_DM_H2 = 0.120                # Planck 2018
S0_CM3 = 2891.2                    # entropy density today, cm^-3
RHO_C_H2_GEV_CM3 = 1.05371e-5      # critical density / h^2, GeV cm^-3
