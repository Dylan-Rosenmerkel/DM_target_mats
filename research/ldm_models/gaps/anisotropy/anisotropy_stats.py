"""Could DAMIC-M see the crystal-anisotropy daily modulation of DM-electron scattering in Si? Counting statistics only.

Literature (see SUMMARY.md): no published Si amplitude-vs-mass curve exists; the one explicit Si number is ~1 % (DFT/ALDA, m = 10 MeV,
heavy mediator, fixed omega = 5 and 25 eV; Al-Adulrazzaq et al. arXiv:2607.06005). Cubic O_h symmetry plus q -> -q symmetry of the
response removes l = 1, 2 multipoles; the leading anisotropy is l = 4 (sidereal harmonics, periods 6/8/12 h).

Here: the largest signal still allowed by the DAMIC-M 2025 data (sigma_e at its 90 % CL limit, validation_recasts.damicm_dme,
QCDark2, heavy and ultralight mediator) gives N_s events in the 2e and 3-4e bins of an exposure X (pattern efficiencies of
D2; backgrounds of Table 1 scaled linearly with exposure). A sinusoid of known period and phase with fractional amplitude A on
N_s signal over B background is detected at Z sigma when A N_s / sqrt(2 (N_s + B)) >= Z (least-squares amplitude, many bins per
period). A_min(Z = 3) is listed for X = 1.257 kg-day (D2), 1 kg-yr and 10 kg-yr.
Output: gaps/anisotropy/anisotropy_stats.json   Run: python -I gaps/anisotropy/anisotropy_stats.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [ROOT, os.path.join(ROOT, 'audit')]
sys.argv = sys.argv[:1]
import validation_recasts as V   # noqa: E402
from ldm import core   # noqa: E402

EXPOS = {'D2_1.257kgday': V.DAMICM_EXPO, '1kgyr': 1.0, '10kgyr': 10.0}
MASSES = [1.0, 2.0, 5.0, 10.0, 30.0, 100.0]


def a_min(Ns, B, Z=3.0):
    return float(Z * np.sqrt(2 * (Ns + B)) / Ns) if Ns > 0 else None


if __name__ == '__main__':
    out = dict(doc=__doc__.split('Output')[0].strip(), exposures_kgyr=EXPOS, rows=[])
    for med, mm in (('heavy', np.inf), ('ultralight', 0.0)):
        for m in MASSES:
            E, R = core.spectrum(V.resp, m * 1e6, halo=V.DAMICM_HALO, m_med_eV=mm)
            r = V.bin_rates(E, R, V.rk_probs(E))                              # events/kg/yr at sigma = 1 cm^2
            v = V.damicm_dme(m, mm)
            if not v:
                continue
            sig = v[0]
            row = dict(mediator=med, m_MeV=m, sigma_UL_D2=sig, A_min_3sigma={})
            for tag, X in EXPOS.items():
                s2 = sig * r[2] * V.DAMICM_EFF[2] * X
                s34 = sig * (r[3] * V.DAMICM_EFF[3] + r[4] * V.DAMICM_EFF[4]) * X
                b2 = V.DAMICM_OBS[2][1] * X / V.DAMICM_EXPO
                b34 = (V.DAMICM_OBS[3][1] + V.DAMICM_OBS[4][1]) * X / V.DAMICM_EXPO
                row['A_min_3sigma'][tag] = dict(N_2e=s2, B_2e=b2, A_2e=a_min(s2, b2), N_34e=s34, B_34e=b34, A_34e=a_min(s34, b34))
            out['rows'].append(row)
            a = row['A_min_3sigma']['10kgyr']
            print(med, m, f'sigma_UL {sig:.2e}  10 kg-yr:', {k: (round(x, 3) if x is not None else None) for k, x in a.items()}, flush=True)
    json.dump(out, open(os.path.join(HERE, 'anisotropy_stats.json'), 'w'), indent=1)
