"""Electron inelastic transport in Si from OUR DFT energy-loss function (first-principles replacement of the Joy-Luo stopping power).

Input: data/dmchain/Si/darkelf_recipe/Si_darkelf_recipe.mrp.h5 (GPAW RPA + local fields, TB09, scissor to 1.11 eV; Im[-1/eps(q, w)],
w <= 60 eV, |q| <= 5 1/A: the valence electrons incl. the plasmon at ~17 eV; Si L-shell (99 eV) and K-shell are NOT in it).
Dielectric (Ritchie) theory, nonrelativistic, first Born:
    d(1/lambda)/dw = 1 / (pi a0 E) * int_{q-}^{q+} dq/q Im[-1/eps(q, w)],    q+- = sqrt(2m)(sqrt(E) +- sqrt(E - w)) / hbar,
    1/lambda = int dw (...),   S = dE/ds = int w dw (...)   (valence part).
Benchmarks: the TPP-2M inelastic mean free path (Tanuma, Powell & Penn, the NIST standard predictive formula) and the Joy-Luo
stopping power used now in dmtargets.electron_mc. The missing L-shell is estimated with a Bethe term for the 8 L electrons
(mean excitation ~ 150 eV) so that the total stopping power can be compared at keV energies.
Output: data/benchmarks/electron_transport/si_elf_imfp_stopping.json; first step of item 5 in
docs/theory/first_principles_directions_2026-11-26.md (next: discrete-loss MC with secondaries for the 210Pb tracks).
"""
import json, os, sys
import numpy as np
import h5py
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')); sys.path.insert(0, os.path.join(R, 'src'))
from dmtargets.electron_mc import dEds_keV_per_um     # noqa: E402
A0 = 0.529177           # Angstrom
K = 0.512317            # q (1/A) = K sqrt(E [eV]) for an electron
f = h5py.File(os.path.join(R, 'data', 'dmchain', 'Si', 'darkelf_recipe', 'Si_darkelf_recipe.mrp.h5'), 'r')
w = f['elf/omega_eV'][:]; q = f['elf/q_invA'][:]; L = np.clip(f['elf/elf'][:], 0, None)       # L[iq, iw]
EG = 1.11


def dimfp(E):
    """d(1/lambda)/dw on the omega grid, 1/(A eV)."""
    out = np.zeros_like(w)
    for j, wj in enumerate(w):
        if wj < EG or wj >= E:
            continue
        qm, qp = K * (np.sqrt(E) - np.sqrt(E - wj)), K * (np.sqrt(E) + np.sqrt(E - wj))
        m = (q >= qm) & (q <= qp)
        if m.sum() < 2:
            continue
        out[j] = np.trapezoid(L[m, j] / q[m], q[m]) / (np.pi * A0 * E)
    return out


def tpp2m(E, rho=2.33, M=28.086, Nv=4, Eg=1.11):
    Ep = 28.816 * np.sqrt(Nv * rho / M); U = Nv * rho / M
    beta = -0.10 + 0.944 / np.sqrt(Ep ** 2 + Eg ** 2) + 0.069 * rho ** 0.1
    gam = 0.191 / np.sqrt(rho); C = 1.97 - 0.91 * U; D = 53.4 - 20.8 * U
    return E / (Ep ** 2 * (beta * np.log(gam * E) - C / E + D / E ** 2))        # Angstrom


def bethe_L(E_eV, nL=8.0, I=150.0):
    """Bethe stopping of the 8 Si L electrons, keV/um (nonrelativistic; zero below ~I)."""
    n = 2.329 / 28.086 * 6.022e23 * nL                       # electrons/cm^3
    S = 2 * np.pi * (1.44e-7) ** 2 * n / E_eV * np.log(np.maximum(1.166 * E_eV / I, 1.0))   # eV/cm with e^2 = 1.44e-7 eV cm
    return S * 1e-4 / 1000.0


Es = np.array([30, 50, 100, 200, 300, 500, 1000, 2000, 5000, 10000, 20000, 50000.0])
rows = []
for E in Es:
    d = dimfp(E)
    inv_l = np.trapezoid(d, w); S_val = np.trapezoid(w * d, w)                     # 1/A, eV/A
    s_val = S_val * 1e4 / 1000.0                                                   # keV/um
    s_L = float(bethe_L(E)); s_joy = float(dEds_keV_per_um(E / 1000.0))
    rows.append(dict(E_eV=float(E), imfp_A=float(1 / inv_l) if inv_l > 0 else None, imfp_tpp2m_A=float(tpp2m(E)),
                     S_valence_keV_um=s_val, S_Lshell_bethe_keV_um=s_L, S_total_keV_um=s_val + s_L, S_joy_luo_keV_um=s_joy,
                     mean_loss_eV=float(S_val / inv_l) if inv_l > 0 else None))
    r = rows[-1]
    print(f"E {E:7.0f} eV: IMFP {r['imfp_A']:7.1f} A (TPP-2M {r['imfp_tpp2m_A']:7.1f});  S valence {s_val:7.3f} + L {s_L:6.3f} = "
          f"{s_val + s_L:7.3f} keV/um (Joy-Luo {s_joy:7.3f});  mean loss {r['mean_loss_eV']:.1f} eV", flush=True)
o = os.path.join(R, 'data', 'benchmarks', 'electron_transport'); os.makedirs(o, exist_ok=True)
json.dump(dict(source='Si_darkelf_recipe.mrp.h5 (GPAW RPA+LFE)', rows=rows), open(os.path.join(o, 'si_elf_imfp_stopping.json'), 'w'), indent=1)
