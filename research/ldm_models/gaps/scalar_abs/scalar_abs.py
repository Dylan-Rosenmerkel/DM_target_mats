"""Scalar DM absorption in Si (L = g_e phi e-bar e): DAMIC-M 2025 data limit, SENSEI@SNOLAB 2023 limit, 1 kg-yr CCDarkSens projection.

Physics (Mitridate, Trickle, Zhang & Zurek, arXiv:2106.12586, Eqs. 55-56): the leading-order (density) coupling of a scalar is screened
by in-medium mixing exactly as for the dark photon and is further suppressed by q^2/m_phi^2 ~ 1e-6, so the rate is NOT given by the
dielectric function. The dominant term is the unscreened velocity-squared response,
    R ~= -g_e^2 (rho_phi/rho_T) (1/m_phi^2) Im Pi_{v2,v2}(q ~ 0, omega = m_phi),   v2 = |v_e|^2/2,
which needs DFT matrix elements. We use the published EXCEED-DM v1.0.0 Si output (Trickle, arXiv:2210.14917, PRD 107 (2023)
035035; Zenodo 10.5281/zenodo.7250090, CC BY 4.0): Si/abs/scalar/EXDM_out_Si_abs_scalar.hdf5, absorption rate per kg-yr at g_e = 1,
rho_phi = 0.4 GeV/cm^3, Gaussian smearing widths (width_1 = 0.2 eV, the 2106.12586 choice = default here; widths 2-5 = systematic).
Unit check: the same file set's pseudoscalar rate agrees with ldm.absorption.rate_pseudoscalar (g_aee = 1, measured optical
constants) to 0.7-1.4 at 4-90 eV, and its vector rate is (1/e^2) x ours (coupling g_e, not g_e/e) to ~10-30 % above 4 eV.
EXCEED-DM has no phonon-assisted (indirect) transitions: below the Si direct gap (~3.4 eV) its rate is smearing-dominated (negative
or unstable values; the authors warn of overestimates below ~3 eV), so only m_phi >= 3.5 eV is used.

Read with python -I from outside the data directory. Output: gaps/scalar_abs/scalar_abs.json
Run: python -I gaps/scalar_abs/scalar_abs.py [--no-projection | --projection-only (adds the scan to an existing JSON)]
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [ROOT, os.path.join(ROOT, 'audit'), os.path.join(ROOT, 'scripts')]
PROJ = '--no-projection' not in sys.argv
PROJ_ONLY = '--projection-only' in sys.argv
sys.argv = sys.argv[:1]
import h5py   # noqa: E402
import validation_recasts as V   # noqa: E402
import sensei_models as S   # noqa: E402
from ldm import absorption as AB, core   # noqa: E402

DATA = os.path.join(ROOT, 'data', 'ext', 'exceeddm_zenodo7250090', 'Si', 'abs')
RHO_SCALE = core.RHO_DM_GEV_CM3 / 0.4          # EXCEED-DM uses 0.4 GeV/cm^3; the report (and DAMIC-M, SENSEI) 0.3
M_MIN, M_MAX = 3.5, 48.0                        # eV: above the direct gap; below the 50 eV end of the charge-yield table / scan


def load(kind='scalar'):
    with h5py.File(os.path.join(DATA, kind, f'EXDM_out_Si_abs_{kind}.hdf5'), 'r') as f:
        m = f['dm_model/mX'][()]
        R = np.array([[f[f'absorption_rate/width_{w}/mass_{i + 1}/absorption_rate'][()] for i in range(len(m))] for w in range(1, 6)])
        widths = f['numerics_absorption_rate/widths'][()]
    return m, R * RHO_SCALE, widths


M, RS, WIDTHS = load('scalar')
SEL = (M >= M_MIN) & (M <= M_MAX)


def rate_scalar(m_eV, width=0):
    """events/kg/yr at g_e = 1 (rho = 0.3 GeV/cm^3), log-interpolated in mass on the EXCEED-DM grid (only where positive)."""
    ok = RS[width] > 0
    return np.exp(np.interp(np.log(m_eV), np.log(M[ok]), np.log(RS[width][ok]), left=-np.inf, right=-np.inf))


def damicm(r_line, m):
    v = V.damicm_limit(r_line * V.rk_probs(np.array([m]))[0])
    return float(np.sqrt(v[0])) if v else None


def snolab(r_line, m):
    E, R = S_line(m, r_line)
    v = S.snolab(E, R)
    return float(np.sqrt(v)) if v else None


def S_line(m, rate, half=0.05):
    return m + np.array([-half, 0.0, half]), np.array([0.0, rate / half, 0.0])


def ideal(r_line, m):
    """background-free n_e >= 2 counting limit, 1 kg-yr, step model (core.counts_above convention)."""
    cnt = r_line * (core.n_e_simple(m) >= 2)
    return float(np.sqrt(core.poisson_ul(0) / cnt)) if cnt > 0 else None


def projection():
    import run_limits as RL
    from ldm import ccdarksens as C
    W = core.dmt_expand('~/work/ldm/gaps/scalar_abs')
    masses = RL.ABS_M_EV[RL.ABS_M_EV >= M_MIN] * 1e-6
    gs = np.geomspace(1e-40, 1e-22, 18 * 6 + 1)
    spec = lambda mlab: RL.line_spectrum(mlab / 1e3 * 1e6, float(rate_scalar(mlab / 1e3 * 1e6)))
    C.write_rate_grid(spec, 'Si', 'ScalAbs', masses * 1e3, gs, os.path.join(W, 'rates'), note='scalar absorption, EXCEED-DM Si')
    out = C.scan(C.SI_CARD, 'scalar_abs_pattern_lowdc_p100K', 'ScalAbs', masses * 1e3, gs, os.path.join(W, 'rates'),
                 os.path.join(W, 'pattern_lowdc_p100K'), analysis='pattern_lowdc', variant='p100K')
    ul = [float(np.sqrt(u)) if u < 0.9 * gs[-1] else None for u in out['UL']]
    res = dict(m_eV=[m / 1e3 * 1e6 for m in out['mchi_MeV']], g_e_UL=ul, root=out.get('root_file'))
    try:
        cl = C.classical_limits(out['root_file'])
        res['g_e_UL_classical'] = [float(np.sqrt(u)) if (u and f in ('ok', 'poor_fit')) else None for u, f in zip(cl['UL'], cl['flag'])]
    except Exception as e:      # noqa: BLE001
        res['classical_error'] = str(e)
    return res


STELLAR = {   # g_e upper bounds, flat in m_phi for m_phi << keV
    'red_giant': dict(g_e=7.1e-16, ref='Hardy & Lasenby, JHEP 02 (2017) 033, arXiv:1611.05852, Eq. 3.8 (alpha < 4e-32, resonant)'),
    'horizontal_branch': dict(g_e=3.2e-15, ref='Hardy & Lasenby 1611.05852 (HB resonant, alpha < 8e-31)'),
    'white_dwarf': dict(g_e=4e-16, ref='Bottaro, Caputo, Raffelt & Vitagliano, arXiv:2303.00778 (WD luminosity function, m_phi < 1 keV)'),
    'fifth_force': dict(g_e=None, ref='Adelberger et al. hep-ph/0307284: only m_phi < ~0.1-1 eV (range > um); irrelevant at m_phi > 1 eV'),
}

if __name__ == '__main__' and PROJ_ONLY:
    f = os.path.join(HERE, 'scalar_abs.json')
    out = json.load(open(f))
    out['projection_pattern_lowdc_p100K'] = projection()
    print(out['projection_pattern_lowdc_p100K'])
    json.dump(out, open(f, 'w'), indent=1)
elif __name__ == '__main__':
    ms = M[SEL]
    out = dict(doc=__doc__.split('Read with')[0].strip(), m_eV=ms.tolist(), stellar=STELLAR,
               rate_per_kgyr_g1=dict(zip([f'width_{w + 1}' for w in range(5)], [RS[w][SEL].tolist() for w in range(5)])),
               widths_rows_a_b_cap=WIDTHS.tolist(), limits={})
    for w in range(5):
        tag = 'default' if w == 0 else f'width_{w + 1}'
        r = RS[w][SEL]
        out['limits'][tag] = dict(
            damicm2025=[damicm(x, m) if x > 0 else None for x, m in zip(r, ms)],
            sensei_snolab2023=[snolab(x, m) if x > 0 else None for x, m in zip(r, ms)],
            ideal_ne2_1kgyr=[ideal(x, m) if x > 0 else None for x, m in zip(r, ms)])
        print(tag, 'done', flush=True)
        json.dump(out, open(os.path.join(HERE, 'scalar_abs.json'), 'w'), indent=1)
    d = out['limits']['default']
    for i in range(0, len(ms), 4):
        print(f'{ms[i]:6.2f} eV  R={RS[0][SEL][i]:.2e}  DAMIC-M {d["damicm2025"][i]}  SNOLAB {d["sensei_snolab2023"][i]}  ideal {d["ideal_ne2_1kgyr"][i]}')
    if PROJ:
        out['projection_pattern_lowdc_p100K'] = projection()
        print(out['projection_pattern_lowdc_p100K'])
    json.dump(out, open(os.path.join(HERE, 'scalar_abs.json'), 'w'), indent=1)
