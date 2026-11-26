"""Electron transport in Si with DISCRETE inelastic losses from our DFT energy-loss function (first-principles replacement of the
continuous Joy-Luo slowing-down in dmtargets.electron_mc). 2026-11-26.

Processes (mean free paths combined; process chosen by its share of the total rate):
  * valence inelastic: d(1/lambda)/dw from Im[-1/eps(q, w)] of data/dmchain/Si/darkelf_recipe (GPAW RPA + local fields; w <= 60 eV),
    Ritchie formula (analysis/elf_electron_transport.py): the loss w is sampled from this spectrum (plasmon ~17 eV, mean ~20 eV).
    The w is deposited locally (a valence secondary of < 60 eV travels ~1 nm), except that w > 60 eV does not occur here;
  * L-shell ionization (L2,3 binding 99.8 eV; 8 electrons): energy transfer w ~ 1/w^2 between B and (E + B)/2 (binary-encounter
    shape); the cross section is normalized so that n sigma_L <w> equals the Bethe L-shell stopping power (I = 150 eV, the term that
    reproduced Joy-Luo to 5 % at 0.2-2 keV in elf_electron_transport.py). The secondary electron (w - B) is transported if > E_CUT;
    the L vacancy energy B is deposited locally (LVV Auger electrons of ~90 eV travel ~1 nm);
  * elastic: Joy's screened Rutherford (dmtargets.electron_mc) - unchanged.
Electrons are followed to E_CUT (50 eV, range ~1 nm; remaining energy deposited). Geometry as electron_mc.track: z' depth below the Si
surface, a dead layer of thickness t_dead above it (same stopping assumed), escape below -t_dead.
"""
from __future__ import annotations

import os
import numpy as np
import h5py
from dmtargets.electron_mc import mfp_um, alpha

R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
A0, KQ, EG = 0.529177, 0.512317, 1.11
B_L = 99.8
E_CUT = 50.0                    # eV
_TAB = {}


def _tables():
    if _TAB:
        return _TAB
    f = h5py.File(os.path.join(R, 'data', 'dmchain', 'Si', 'darkelf_recipe', 'Si_darkelf_recipe.mrp.h5'), 'r')
    w = f['elf/omega_eV'][:]; q = f['elf/q_invA'][:]; L = np.clip(f['elf/elf'][:], 0, None)
    Eg = np.geomspace(E_CUT, 1.2e6, 120)
    inv_v = np.zeros_like(Eg); cdf = np.zeros((len(Eg), len(w)))
    for i, E in enumerate(Eg):
        d = np.zeros_like(w)
        for j, wj in enumerate(w):
            if wj < EG or wj >= E:
                continue
            qm, qp = KQ * (np.sqrt(E) - np.sqrt(E - wj)), KQ * (np.sqrt(E) + np.sqrt(E - wj))
            m = (q >= qm) & (q <= qp)
            if m.sum() >= 2:
                d[j] = np.trapezoid(L[m, j] / q[m], q[m]) / (np.pi * A0 * E)
        inv_v[i] = np.trapezoid(d, w)                                          # 1/A
        c = np.concatenate([[0], np.cumsum(0.5 * (d[1:] + d[:-1]) * np.diff(w))])
        cdf[i] = c / c[-1] if c[-1] > 0 else c
    # L shell: Bethe stopping of 8 L electrons (eV/A) divided by the mean transfer <w> of the 1/w^2 law -> 1/lambda_L
    nL = 2.329 / 28.086 * 6.022e23 * 8
    S_L = 2 * np.pi * (1.44e-7) ** 2 * nL / Eg * np.log(np.maximum(1.166 * Eg / 150.0, 1.0)) * 1e-8          # eV/A
    wmax = (Eg + B_L) / 2
    mean_w = np.where(wmax > B_L, B_L * np.log(wmax / B_L) / np.maximum(1 - B_L / wmax, 1e-9), np.inf)
    inv_L = np.where(Eg > B_L, S_L / mean_w, 0.0)
    _TAB.update(E=Eg, w=w, inv_v_um=inv_v * 1e4, cdf=cdf, inv_L_um=inv_L * 1e4)
    return _TAB


def track(E0_keV, z0, mu0, rng, t_dead=0.0, max_steps=400000):
    """Same interface as electron_mc.track (E0 in keV, depths in um); returns (depths, deposited eV, escaped of the primary)."""
    T = _tables()
    stack = [(E0_keV * 1000.0, z0, mu0, None)]
    zs, es = [], []
    escaped_primary = False
    first = True
    while stack:
        E, z, mu, d = stack.pop()
        if d is None:
            ph = rng.uniform(0, 2 * np.pi); st = np.sqrt(max(0.0, 1 - mu * mu))
            d = np.array([st * np.cos(ph), st * np.sin(ph), mu])
        is_primary = first; first = False
        for _ in range(max_steps):
            if E <= E_CUT:
                zs.append(z); es.append(E); break
            i = np.searchsorted(T['E'], E)
            i = min(max(i, 1), len(T['E']) - 1)
            iv = np.interp(E, T['E'], T['inv_v_um']); iL = np.interp(E, T['E'], T['inv_L_um'])
            ie = 1.0 / mfp_um(E / 1000.0)
            itot = iv + iL + ie
            s = -np.log(rng.random()) / itot
            z_new = z + d[2] * s
            if z_new < -t_dead:                                  # leaves through the outer surface
                if is_primary:
                    escaped_primary = True
                break
            z = z_new
            u = rng.random() * itot
            if u < ie:                                            # elastic: deflect
                a = alpha(E / 1000.0); r = rng.random()
                ct = 1 - 2 * a * r / (1 + a - r); stt = np.sqrt(max(0.0, 1 - ct * ct)); ph = rng.uniform(0, 2 * np.pi)
                if abs(d[2]) > 0.99999:
                    d = np.array([stt * np.cos(ph), stt * np.sin(ph), ct * np.sign(d[2])])
                else:
                    sq = np.sqrt(1 - d[2] ** 2)
                    dx = stt * (d[0] * d[2] * np.cos(ph) - d[1] * np.sin(ph)) / sq + d[0] * ct
                    dy = stt * (d[1] * d[2] * np.cos(ph) + d[0] * np.sin(ph)) / sq + d[1] * ct
                    dz = -stt * np.cos(ph) * sq + d[2] * ct
                    d = np.array([dx, dy, dz]); d /= np.linalg.norm(d)
            elif u < ie + iv:                                     # valence loss sampled from the DFT loss spectrum
                c = T['cdf'][i]
                w = float(np.interp(rng.random(), c, T['w'])) if c[-1] > 0 else 20.0
                w = min(w, E)
                zs.append(z); es.append(w); E -= w
            else:                                                 # L-shell ionization
                wmax = (E + B_L) / 2
                r = rng.random(); w = 1.0 / (1.0 / B_L - r * (1.0 / B_L - 1.0 / wmax))
                w = min(w, E)
                zs.append(z); es.append(B_L); E -= w
                sec = w - B_L
                if sec > E_CUT:
                    stack.append((sec, z, rng.uniform(-1, 1), None))
                elif sec > 0:
                    zs.append(z); es.append(sec)
    return np.array(zs), np.array(es), escaped_primary


def backscatter_coefficient(E0_keV, n=1000, seed=1):
    rng = np.random.default_rng(seed)
    return float(np.mean([track(E0_keV, 0.0, 1.0, rng)[2] for _ in range(n)]))
