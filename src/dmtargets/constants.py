"""Physical constants and unit conversions (natural units, eV)."""
import numpy as np

alpha = 1.0 / 137.035999
m_e = 510998.95                 # eV
hbar_eVs = 6.582119569e-16      # eV s
hbarc_eVcm = 1.973269804e-5     # eV cm
k_B = 8.617333262e-5            # eV / K
c_kms = 299792.458              # km/s

# eV <-> length/time
cm = 1.0 / hbarc_eVcm           # 1 cm in eV^-1
s = 1.0 / hbar_eVs              # 1 s in eV^-1
year = 3.15576e7 * s
gram = 5.60958860e32            # 1 g in eV
kg = 1e3 * gram
GeV = 1e9
MeV = 1e6
keV = 1e3
Angstrom = 1e-8 * cm

# Standard halo model defaults (SHM++ style numbers commonly used)
rho_chi = 0.3 * GeV / cm**3     # eV^4  (0.3 GeV/cm^3; some papers use 0.4)
v0 = 220.0 / c_kms
vE = 232.0 / c_kms
vesc = 544.0 / c_kms

a0 = 1.0 / (alpha * m_e)        # Bohr radius, eV^-1
q0_ref = alpha * m_e            # reference momentum for sigma_e-bar (3.73 keV)


def kms(v):
    """km/s -> units of c."""
    return np.asarray(v) / c_kms
