"""Corrected Si optical table at 130 K, data/Si_eps_optical_130K_v2.dat (validation finding F2, report App. B).

Why: the CCDarkSens table (data/Si_eps_optical_130K.dat, utils/build_si_optical_limit.py) fails against measurements:
  * 3.4-6 eV: its loss function is 2.5-4.5x above four independent measurements of crystalline Si that agree with each other
    to 1-5 % (Aspnes & Studna 1983; Jellison; Green 2008; Franta et al. 2017; eps2 peak 45-46 at 4.2 eV vs its 16);
  * 10-30 eV: no 16.7 eV plasmon (ELF max 0.99 at 20 eV vs 4.4 at 16.4 eV in Franta 2017, 4.0 in the Mermin optical fit,
    3.5 in the Yubero REELS oscillators) and an f-sum overshoot of 40 %;
  * < 3 eV: its 130 K Rajkanan model keeps only the phonon factors C_i = 5.5, 4.0 and drops the amplitudes A_j = 323.1,
    7237 cm^-1 eV^-2, the second indirect gap and the direct term, so alpha is ~10^2-10^3 too small.
Construction (all inputs measured, CC0 refractiveindex.info files in data/optical_refs/, Mermin table in data/ext/):
  * E < 3.0 eV: Green 2008 (300 K, KK-consistent compilation) n, k; eps2 x alpha_R(130 K)/alpha_R(300 K) with the full
    Rajkanan-Singh-Shewchun (1979) model (which reproduces Green's 300 K alpha to 1.0-1.5 at 1.15-3 eV); eps1 kept at 300 K
    (dn/dT ~ 1e-4/K changes eps1 by < 1 %);
  * 3.0-40 eV: Franta et al. 2017 float-zone c-Si (25 C), with the direct critical points blue-shifted by
    -3.8e-4 eV/K x (130-300) K = +65 meV below 6 eV (shift ramped in over 2.9-3.1 eV and out over 6-7 eV), as in the
    CCDarkSens/DAMIC-M recipe; temperature independent above 7 eV;
  * 38-99 eV: Mermin fit to optical data (Sun et al., Chin. J. Chem. Phys. 29 (2016) 663, via DarkELF), blended over 38-40 eV.
Run: python research/ldm_models/scripts/build_optical_v2.py"""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, '..', 'data')
KB = 8.617333e-5
T_CCD, T_RT = 130.0, 300.0


def load_ri(name):
    """refractiveindex.info 'tabulated nk' block -> (E [eV] ascending, eps1, eps2)."""
    txt = open(os.path.join(D, 'optical_refs', name + '.yml')).read().split('tabulated nk')[1].split('data: |')[1]
    rows = []
    for line in txt.splitlines()[1:]:
        p = line.split()
        try:
            if len(p) != 3:
                raise ValueError
            rows.append([float(x) for x in p])
        except ValueError:
            if rows:
                break
    a = np.array(rows)
    E = 1.239842 / a[:, 0]
    o = np.argsort(E)
    n, k = a[o, 1], a[o, 2]
    return E[o], n * n - k * k, 2 * n * k


def alpha_rajkanan(E, T):
    """Rajkanan, Singh & Shewchun, Solid-State Electron. 22, 793 (1979): indirect (2 gaps x 2 phonons) + direct, cm^-1."""
    b, g = 7.021e-4, 1108.0
    eg = lambda e0: e0 - b * T * T / (T + g)
    Egj, Egd = [eg(1.1557), eg(2.5)], eg(3.2)
    Ep, C, A = [1.827e-2, 5.773e-2], [5.5, 4.0], [323.1, 7237.0]
    a = np.zeros_like(E, dtype=float)
    for i in range(2):
        for j in range(2):
            x1, x2 = E - Egj[j] + Ep[i], E - Egj[j] - Ep[i]
            a += C[i] * A[j] * (np.where(x1 > 0, x1 ** 2, 0) / np.expm1(Ep[i] / (KB * T))
                                + np.where(x2 > 0, x2 ** 2, 0) / (-np.expm1(-Ep[i] / (KB * T))))
    return a + 1.052e6 * np.sqrt(np.clip(E - Egd, 0, None))


def ramp(E, a, b):
    return np.clip((E - a) / (b - a), 0, 1)


def build():
    Eg_, e1g, e2g = load_ri('Green-2008')
    Ef, e1f, e2f = load_ri('Franta-25C')
    m = np.genfromtxt(os.path.join(D, 'ext', 'Si_mermin.dat'), skip_header=1)
    m = m[m[:, 1] == m[0, 1]]
    m = m[np.argsort(m[:, 0])]
    m = m[np.isfinite(m[:, 2]) & np.isfinite(m[:, 3])]
    E = np.unique(np.r_[np.arange(0.10, 1.10, 0.05), np.arange(1.10, 3.5, 0.01), np.arange(3.5, 7.0, 0.02),
                        np.arange(7.0, 99.01, 0.1)])
    # 300 K base
    e1 = np.where(E < 3.0, np.interp(E, Eg_, e1g, left=e1g[0]), np.interp(E, Ef, e1f))
    e2 = np.where(E < 3.0, np.interp(E, Eg_, e2g, left=0.0), np.interp(E, Ef, e2f))
    # 130 K: indirect edge
    with np.errstate(invalid='ignore', divide='ignore'):
        r = np.nan_to_num(alpha_rajkanan(E, T_CCD) / alpha_rajkanan(E, T_RT))
    e2 = np.where(E < 3.0, e2 * r, e2)
    # 130 K: direct critical points blue-shifted
    dE = -3.8e-4 * (T_CCD - T_RT) * ramp(E, 2.9, 3.1) * (1 - ramp(E, 6.0, 7.0))
    sh = (E >= 2.9) & (E <= 7.0)
    e1[sh] = np.interp(E[sh] - dE[sh], Ef, e1f)
    e2[sh] = np.interp(E[sh] - dE[sh], Ef, e2f)
    # high energy: Mermin optical fit
    t = ramp(E, 38.0, 40.0)
    e1 = (1 - t) * np.where(E <= 40, e1, 0) + t * np.interp(E, m[:, 0], m[:, 2])
    e2 = (1 - t) * np.where(E <= 40, e2, 0) + t * np.interp(E, m[:, 0], m[:, 3])
    e2[E < 1.0] = 0.0
    return E, e1, e2


if __name__ == '__main__':
    E, e1, e2 = build()
    hdr = ('Si optical constants at 130 K (v2, research/ldm_models/scripts/build_optical_v2.py): Green 2008 + Rajkanan 130/300 K '
           'ratio below 3 eV; Franta et al. 2017 c-Si (+65 meV critical-point shift below 6 eV) to 40 eV; Mermin optical fit '
           '(Sun et al. 2016) above 40 eV. Columns: E [eV], eps1, eps2')
    np.savetxt(os.path.join(D, 'Si_eps_optical_130K_v2.dat'), np.c_[E, e1, e2], fmt='%.4f\t%.6f\t%.6e', header=hdr, comments='')
    elf = e2 / (e1 ** 2 + e2 ** 2)
    s = E <= 60
    print('v2: ELF peak %.2f at %.2f eV; f-sum to 60 eV %.0f eV^2 (target 433 for 4 valence e-, all energies); eps2 max %.1f at %.2f eV'
          % (elf.max(), E[np.argmax(elf)], np.trapezoid((E * elf)[s], E[s]), e2.max(), E[np.argmax(e2)]))
