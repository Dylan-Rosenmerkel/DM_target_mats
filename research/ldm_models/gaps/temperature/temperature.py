"""Temperature of the Si response: band-gap shift (scissor in omega) and its effect on DM-electron limits.

The QCDark2 Si loss function (data/ext/Si_comp.h5; arXiv:2603.12326) is an RPA calculation with T = 0 occupations, PBE band
structure and a scissor that sets the gap to 1.10 eV (their Table 1, from experiment). The CCD runs at ~100-140 K. The indirect gap
of Si follows Varshni's law (Varshni, Physica 34 (1967) 149; Si parameters of Thurmond, J. Electrochem. Soc. 122 (1975) 1133;
Bludau, Onton & Heinke, J. Appl. Phys. 45 (1974) 1846):
    E_g(T) = 1.170 eV - 4.73e-4 eV/K T^2 / (T + 636 K)    -> 1.1700 (0 K), 1.1636 (100 K), 1.1595 (130 K), 1.1580 (140 K), 1.124 (300 K)
Two shifts are therefore relevant:
  'varshni_0to130K': delta = E_g(130 K) - E_g(0 K) = -10.5 meV (what a gap set at the 0 K value would need);
  'qcd2_to_130K'   : delta = E_g(130 K) - 1.10 eV = +59.5 meV (what QCDark2's 1.10 eV scissor needs to match 130 K);
  'onset_to_130K'  : delta = E_g(130 K) - 1.20 eV = -40.5 meV (the code's effective onset: QCDark2's 0.1 eV grid has its first
                     non-zero response at 1.2 eV and ELFTable zeroes everything below E_gap = 1.2 eV).
Option (new code, defaults untouched): shifted_response(delta) returns W_T(q, omega) = W_0(q, omega - delta) (rigid scissor of the
whole loss function, gap -> gap + delta; it neglects the smaller and different temperature shifts of the direct E1/E2 transitions,
-15 to -25 meV at 130 K, and the f-sum-rule change of a scissor, both < 1 %-level effects on the integrated response).
Ionization: DAMIC-M limits use the Ramanathan-Kurinsky 100 K yield table unchanged (it is already a 100 K model); the ideal counting
limit (core.counts_above, step model, n_e >= 2, 1 kg-yr) is given with the threshold E_g unchanged (response-only) and shifted with
the response ('+thr').
Models: heavy-mediator DM-e, inelastic exothermic delta_chi = -10 eV, electric-dipole DM; masses 0.5-1000 MeV.
Output: gaps/temperature/temperature_<model>.json; Run: python -I gaps/temperature/temperature.py <model> (heavy|idm_exo10|edm)
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [ROOT, os.path.join(ROOT, 'audit')]
MODEL = sys.argv[1] if len(sys.argv) > 1 else 'heavy'
sys.argv = sys.argv[:1]
import h5py   # noqa: E402
from ldm import core, inelastic as I   # noqa: E402
import validation_recasts as V   # noqa: E402


def varshni(T, Eg0=1.170, a=4.73e-4, b=636.0):
    return Eg0 - a * T * T / (T + b)


QCD2_GAP = 1.10
QCD2_ONSET = 1.20     # first energy of the 0.1 eV QCDark2 grid with response: the code's effective gap (table zero below it)
SHIFTS = {'none': 0.0, 'varshni_0to130K': varshni(130.0) - varshni(0.0), 'qcd2_to_130K': varshni(130.0) - QCD2_GAP,
          'onset_to_130K': varshni(130.0) - QCD2_ONSET}


def shifted_response(delta_eV=0.0, path=None):
    """QCDark2 loss function rigidly shifted in energy by delta_eV (scissor; delta < 0: smaller gap). delta = 0 reproduces
    core.qcdark2_response() exactly (same arrays, same gap)."""
    if delta_eV == 0.0:
        return core.qcdark2_response(path)
    path = path or os.path.join(ROOT, 'data', 'ext', 'Si_comp.h5')
    with h5py.File(path, 'r') as f:
        E, q, eps = f['E'][()], f['q'][()], f['epsilon'][()]
    elf = np.nan_to_num(np.imag(-1.0 / eps))
    elf[elf < 0] = 0.0
    on = (elf > 1e-6 * elf.max()).any(axis=0)
    gap = float(E[np.argmax(on)])
    Es = E + delta_eV
    keep = Es >= 0.0
    if delta_eV > 0:                                 # prepend a zero column at omega = 0 so the table starts at 0
        Es, elf2 = np.r_[0.0, Es], np.c_[np.zeros(len(q)), elf]
    else:
        Es, elf2 = Es[keep], elf[:, keep]
    return core.response_from_arrays(q * core.ALPHA * core.ME / core.HBARC_EV_A, Es, elf2, gap + delta_eV, 2.329,
                                     material=f'Si_QCDark2_shift{delta_eV * 1e3:+.1f}meV')


MASSES = np.geomspace(0.5, 1000.0, 12)
SPEC = {'heavy': lambda r, m: core.spectrum(r, m * 1e6, halo=V.DAMICM_HALO),
        'idm_exo10': lambda r, m: I.spectrum(r, m * 1e6, -10.0, halo=V.DAMICM_HALO),
        'edm': lambda r, m: core.spectrum(r, m * 1e6, halo=V.DAMICM_HALO, extra_q_weight=lambda q: (core.Q0 / q) ** 2)}


def lim(E, R):
    if len(E) < 2 or not np.any(R > 0):
        return None
    v = V.damicm_limit(V.bin_rates(E, R, V.rk_probs(E)))
    return float(v[0]) if v else None


def ideal(E, R, Eg=core.EG_SI):
    c = core.counts_above(E, R, 2, 1.0, Eg=Eg)
    return core.poisson_ul(0) / c if c > 0 else None


if __name__ == '__main__':
    out = dict(doc=__doc__.split('Output')[0].strip(), model=MODEL, masses_MeV=MASSES.tolist(),
               shifts_eV=SHIFTS, varshni_eV={str(T): varshni(T) for T in (0, 100, 120, 130, 140, 300)}, res={})
    for k, d in SHIFTS.items():
        r = shifted_response(d)
        o = dict(damicm2025=[], ideal_ne2=[], ideal_ne2_thr=[], ne1_rate=[])
        for m in MASSES:
            E, R = SPEC[MODEL](r, m)
            o['damicm2025'].append(lim(E, R))
            o['ideal_ne2'].append(ideal(E, R))
            o['ideal_ne2_thr'].append(ideal(E, R, core.EG_SI + d))
            o['ne1_rate'].append(float(np.trapezoid(R, E)) if len(E) > 1 else 0.0)      # total rate above the gap, sigma = 1
            print(MODEL, k, f'{m:.3g}', o['damicm2025'][-1], o['ideal_ne2'][-1], flush=True)
        out['res'][k] = o
        json.dump(out, open(os.path.join(HERE, f'temperature_{MODEL}.json'), 'w'), indent=1)
    base = out['res']['none']
    out['ratio'] = {k: {q: [(a / b if (a and b) else None) for a, b in zip(out['res'][k][q], base[q])] for q in base}
                    for k in SHIFTS if k != 'none'}
    json.dump(out, open(os.path.join(HERE, f'temperature_{MODEL}.json'), 'w'), indent=1)
