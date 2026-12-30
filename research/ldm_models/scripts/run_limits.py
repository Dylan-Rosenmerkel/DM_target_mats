"""90% CL projected limits for the models of research/ldm_models through CCDarkSens (C++ profile likelihood, full Si response).
Si loss function: QCDark2 by default (core.default_response); configurations with resp='package' / 'package_onset' use the GPAW
package with the step / onset-corrected impulse-approximation tail.

Each configuration = (model, fixed parameters) -> rate grid over (m_chi, coupling) -> scan -> coupling_UL(m_chi). Also the
background-free "ideal" limit (n_e >= 2, 1 kg-yr, step ionization model) for a transparent cross-check.
Output: research/ldm_models/results/limits.json (keyed '<config>|<analysis>'), rate grids and ROOT files in $DMT_WORK/ldm.

Usage: python research/ldm_models/scripts/run_limits.py --configs idm_exo10,idm_endo3 [--analyses pattern_lowdc,ne20_dc1e3]
       python research/ldm_models/scripts/run_limits.py --list
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..')
sys.path.insert(0, ROOT)
sys.path.append(os.path.join(ROOT, 'audit'))
from ldm import core, inelastic as I, higgs_portal as H, fermionic_absorption as FA, ccdarksens as C        # noqa: E402
from ldm import migdal_phonon as MP, absorption as AB, eft as EFT, charge_radius as CR, massgrid as MG                                                      # noqa: E402

W = core.dmt_expand('~/work/ldm')
MASSES = np.geomspace(0.001, 1000.0, 31)          # MeV, 5 per decade
GS = np.geomspace(1e-48, 1e-26, 22 * 6 + 1)        # coupling grid (cm^2), 6 per decade


def cfg_inelastic(delta):
    def spec(m_MeV, resp):
        return I.spectrum(resp, m_MeV * 1e6, delta)
    tag = f"iDM{'exo' if delta < 0 else 'endo'}{abs(delta):g}"
    return dict(tag=tag, spec=spec, coupling='f_in*sigma_e [cm^2]',
                desc=f'pseudo-Dirac DM, heavy dark photon, delta = {delta:+g} eV ({"exothermic" if delta < 0 else "endothermic"})')


CONFIGS = {f'idm_exo{d}': cfg_inelastic(-float(d)) for d in (2, 5, 10, 20, 50)}
CONFIGS.update({f'idm_endo{d}': cfg_inelastic(float(d)) for d in (1, 3, 10)})
CONFIGS['elastic_heavy'] = dict(tag='heavy', spec=lambda m, r: core.spectrum(r, m * 1e6), coupling='sigma_e [cm^2]',
                                desc='elastic heavy mediator (reference, compare to the standard DAMIC-M analysis)')

CONFIGS['elastic_light'] = dict(tag='light', spec=lambda m, r: core.spectrum(r, m * 1e6, m_med_eV=0.0),
                                coupling='sigma_e-bar [cm^2] (F_DM = (alpha m_e/q)^2)',
                                desc='elastic ultralight dark photon (long-range benchmark, F_DM = (q0/q)^2), screened')
CONFIGS['charge_radius'] = dict(tag='CR', spec=lambda m, r: CR.spectrum(r, m * 1e6),
                                coupling='b^2 [eV^-4] (L = b chi-bar gamma^mu chi d^nu F_mu nu; <r^2> = 6 b; ldm/charge_radius.py)', gs=np.geomspace(1e-46, 1e-30, 16 * 6 + 1),
                                desc='charge-radius (Dirac) DM: contact coupling e b to the electron current, heavy-mediator spectrum')
for _d in (10, 14):
    CONFIGS[f'mdm_endo{_d}'] = dict(tag=f'MDMendo{_d}', coupling='sigma_e-bar [cm^2] (transition magnetic dipole, g/Lambda = eft.coupling_from_sigma)',
                                    spec=lambda m, r, _d=_d: EFT.spectrum_sigma(r, m * 1e6, 'magnetic_dipole', delta_eV=float(_d)),
                                    masses=np.geomspace(3.0, 1000.0, 21),
                                    desc=f'magnetic inelastic DM on electrons, chi1 e -> chi2 e, delta = +{_d} eV (partner of the luminous signal)')

_SF = {}


def lattice_sf(T_K=0.0):
    """One LatticeSF per temperature (cheap to build, reused across masses)."""
    if T_K not in _SF:
        _SF[T_K] = MP.LatticeSF(T_K=T_K)
    return _SF[T_K]


def hp_spectrum(m_MeV, resp, m_phi_eV=np.inf, channels=('migdal', 'nuclear', 'electron'), dE=0.05, migdal='impulse', T_K=0.0,
                k_max_eV=None, quench='lindhard'):
    """Higgs portal at sigma_n = 1 cm^2: Migdal (electronic energy) + quenched nuclear recoils + DM-electron scattering (with the
    fixed Higgs-portal ratio sigma_e/sigma_n), summed on one electron-equivalent energy grid."""
    m = m_MeV * 1e6
    E = np.arange(resp['E_gap_eV'], 50.0 + 0.5 * dE, dE)
    R = np.zeros_like(E)
    if 'migdal' in channels:
        if migdal == 'phonon':          # Berghaus et al. 2210.06490: lattice structure factor, no recoil threshold
            Em, Rm = MP.spectrum(resp, m, 1.0, m_phi_eV, dE=dE, sf=lattice_sf(T_K), k_max_eV=k_max_eV)
        else:                           # impulse approximation, E_N >= 4 omega_ph (DarkELF default)
            Em, Rm = H.migdal_spectrum(resp, m, 1.0, m_phi_eV, dE=dE)
        if len(Em):
            R += np.interp(E, Em, Rm, left=0.0, right=0.0)
    if 'nuclear' in channels:
        En, Rn = H.nuclear_ee_spectrum(m, 1.0, m_phi_eV, dE=dE,
                                        quench=(lambda e: H.measured_quenching(e, quench)) if quench in ('impact', 'chavarria', 'impact_cut')
                                        else H.lindhard_quenching)
        R += np.interp(E, En, Rn, left=0.0, right=0.0)
    if 'electron' in channels:
        mphi = m_phi_eV if np.isfinite(m_phi_eV) else 1e12
        Ee, Re = core.spectrum(resp, m, dE=dE, sigma_e_cm2=H.sigma_e_over_sigma_n(m, mphi), m_med_eV=m_phi_eV)
        if len(Ee):
            R += np.interp(E, Ee, Re, left=0.0, right=0.0)
    keep = R > 0
    if not keep.any():
        return np.array([]), np.array([])
    i1 = np.where(keep)[0][-1] + 1
    return E[:i1], R[:i1]


CONFIGS['hp_heavy'] = dict(tag='HPheavy', spec=lambda m, r: hp_spectrum(m, r), coupling='sigma_n [cm^2]',
                           desc='Higgs portal, heavy scalar: Migdal + nuclear recoil (Lindhard) + electron scattering')
CONFIGS['hp_migdal_only'] = dict(tag='HPmig', spec=lambda m, r: hp_spectrum(m, r, channels=('migdal',)), coupling='sigma_n [cm^2]',
                                 desc='Higgs portal, heavy scalar: Migdal only (comparison with DAMIC-M 2025 Migdal)')


CONFIGS['hp_migdal_phonon'] = dict(tag='HPmigph', coupling='sigma_n [cm^2]',
                                   spec=lambda m, r: hp_spectrum(m, r, channels=('migdal',), migdal='phonon'),
                                   desc='Higgs portal, heavy scalar: phonon-aware Migdal only (2210.06490, T = 0, exact angular form)')
CONFIGS['hp_migdal_phonon_130K'] = dict(tag='HPmigph130', coupling='sigma_n [cm^2]',
                                        spec=lambda m, r: hp_spectrum(m, r, channels=('migdal',), migdal='phonon', T_K=130.0),
                                        desc='Higgs portal, heavy scalar: phonon-aware Migdal only, lattice at 130 K')
CONFIGS['hp_migdal_phonon_dftk'] = dict(tag='HPmigphdft', coupling='sigma_n [cm^2]',
                                        spec=lambda m, r: hp_spectrum(m, r, channels=('migdal',), migdal='phonon', k_max_eV=9.9e3),
                                        desc='Higgs portal: phonon-aware Migdal, electron momentum k <= 5 1/A only (share of '
                                             'the large-k response)')
CONFIGS['hp_heavy_phonon'] = dict(tag='HPheavyph', coupling='sigma_n [cm^2]',
                                  spec=lambda m, r: hp_spectrum(m, r, migdal='phonon'),
                                  desc='Higgs portal, heavy scalar: phonon-aware Migdal + nuclear recoil (Lindhard) + electron')
CONFIGS['hp_heavy_phonon_qmeas'] = dict(tag='HPheavyphQm', coupling='sigma_n [cm^2]',
                                        spec=lambda m, r: hp_spectrum(m, r, migdal='phonon', quench='impact'),
                                        desc='Higgs portal, heavy scalar: as hp_heavy_phonon with the measured Si quenching '
                                             '(IMPACT 2023 power law, 0.1-3.9 keVnr) instead of Lindhard. HEADLINE')
CONFIGS['hp_heavy_phonon_qcut'] = dict(tag='HPheavyphQc', coupling='sigma_n [cm^2]',
                                       spec=lambda m, r: hp_spectrum(m, r, migdal='phonon', quench='impact_cut'),
                                       desc='Higgs portal, heavy scalar: IMPACT quenching with zero yield below 0.1 keVnr (no extrapolation '
                                            'below the lowest measured point; conservative)')
CONFIGS['hp_heavy_phonon_qlow'] = dict(tag='HPheavyphQl', coupling='sigma_n [cm^2]',
                                       spec=lambda m, r: hp_spectrum(m, r, migdal='phonon', quench='chavarria'),
                                       desc='Higgs portal, heavy scalar: low-quenching edge (Chavarria 2016 + Izraelevitch 2017, '
                                            'power-law extrapolation below 0.68 keVnr)')
CONFIGS['hp_migdal_phonon_package'] = dict(tag='HPmigphPkg', coupling='sigma_n [cm^2]', resp='package',
                                           spec=lambda m, r: hp_spectrum(m, r, channels=('migdal',), migdal='phonon'),
                                           desc='Higgs portal: phonon-aware Migdal with the GPAW Si package and its step IA tail (option)')
CONFIGS['hp_migdal_phonon_onset'] = dict(tag='HPmigphOns', coupling='sigma_n [cm^2]', resp='package_onset',
                                         spec=lambda m, r: hp_spectrum(m, r, channels=('migdal',), migdal='phonon'),
                                         desc='Higgs portal: phonon-aware Migdal with the GPAW Si package and the onset-corrected IA tail '
                                              '(option)')
CONFIGS['elastic_heavy_package'] = dict(tag='DMEheavyPkg', coupling='sigma_e [cm^2]', resp='package',
                                        spec=lambda m, r: core.spectrum(r, m * 1e6),
                                        desc='elastic DM-electron, heavy mediator, GPAW Si package with step IA tail (option)')
CONFIGS['elastic_heavy_onset'] = dict(tag='DMEheavyOns', coupling='sigma_e [cm^2]', resp='package_onset',
                                      spec=lambda m, r: core.spectrum(r, m * 1e6),
                                      desc='elastic DM-electron, heavy mediator, GPAW Si package with onset-corrected IA tail (option)')


CONFIGS['edm'] = dict(tag='EDM', coupling='sigma_e [cm^2] (F_DM = alpha m_e / q)',
                      spec=lambda m, r: core.spectrum(r, m * 1e6, extra_q_weight=lambda q: (core.Q0 / q) ** 2),
                      desc='electric-dipole DM: |F_DM|^2 = (alpha m_e/q)^2 (photon exchange with a dipole vertex)')


CONFIGS['mdm'] = dict(tag='MDM', coupling='sigma_e-bar [cm^2] (magnetic dipole; g/Lambda = eft.coupling_from_sigma)',
                      spec=lambda m, r: EFT.spectrum_sigma(r, m * 1e6, 'magnetic_dipole'),
                      desc='magnetic-dipole DM, photon exchange: O1, O4 (contact) + O5, O6 (1/q^2); density response, v_perp DM part')
CONFIGS['anapole'] = dict(tag='ANA', coupling='sigma_e-bar [cm^2] (anapole; g/Lambda^2 = eft.coupling_from_sigma)',
                          spec=lambda m, r: EFT.spectrum_sigma(r, m * 1e6, 'anapole'),
                          desc='anapole DM, contact photon coupling: O8, O9; density response, v_perp DM part')


CONFIGS['fabs'] = dict(tag='FAbs', coupling='sigma_e = m^2/(4 pi Lambda^4) [cm^2]', masses=np.geomspace(1.2e-3, 20e-3, 13),
                       gs=np.geomspace(1e-56, 1e-38, 18 * 6 + 1), spec=lambda m, r: FA.spectrum(r, m * 1e6),
                       desc='fermionic absorption chi e -> nu e (vector operator), keV DM')


def line_spectrum(m_eV, rate, half=0.05):
    """Absorption deposits omega = m: a triangle of total area `rate` (events/kg/yr) and half-width `half` eV."""
    E = m_eV + np.array([-half, 0.0, half])
    return E, np.array([0.0, rate / half, 0.0])


# Bosonic absorption through the full chain. Masses are passed to CCDarkSens as labels scaled by 1e3 ('MeV' column = keV), because
# its file names keep six decimals in MeV (1 eV); results are stored in true MeV. Coupling grid: kappa^2 = (g/e)^2 or g_aee^2.
ABS_M_EV = np.geomspace(1.5, 48.0, 16)
CONFIGS['vec_abs'] = dict(tag='VecAbs', coupling='(g_e/e)^2 = kappa^2 (vector coupled to the electron current: dark photon, B-L, L_e)',
                          masses=ABS_M_EV * 1e-6, mass_label=1e3, gs=np.geomspace(1e-40, 1e-22, 18 * 6 + 1),
                          spec=lambda m, r: line_spectrum(m * 1e6, AB.rate_vector(m * 1e6, 1.0)),
                          desc='vector DM absorption, measured Si optical constants (v2), coupling (g_e/e)^2')
CONFIGS['alp_abs'] = dict(tag='ALPAbs', coupling='g_aee^2', masses=ABS_M_EV * 1e-6, mass_label=1e3,
                          gs=np.geomspace(1e-32, 1e-14, 18 * 6 + 1),
                          spec=lambda m, r: line_spectrum(m * 1e6, AB.rate_pseudoscalar(m * 1e6, 1.0)),
                          desc='axion-like-particle DM absorption (axioelectric), measured Si optical constants (v2), coupling g_aee^2')


def _scalar_rate(m_eV):
    """Scalar (g_e phi e-bar e) absorption, events/kg/yr at g_e = 1: EXCEED-DM Si rate (gaps/scalar_abs; the velocity response
    that eps does not contain). Imported lazily: it reads the EXCEED-DM HDF5 file."""
    sys.path.insert(0, os.path.join(ROOT, 'gaps', 'scalar_abs'))
    import scalar_abs as SA
    return float(SA.rate_scalar(m_eV))


CONFIGS['scalar_abs'] = dict(tag='ScalAbs', coupling='g_e^2 (scalar coupled to electrons, g_e phi e-bar e)',
                             masses=ABS_M_EV[ABS_M_EV >= 3.5] * 1e-6, mass_label=1e3, gs=np.geomspace(1e-40, 1e-22, 18 * 6 + 1),
                             spec=lambda m, r: line_spectrum(m * 1e6, _scalar_rate(m * 1e6)),
                             desc='scalar DM absorption, EXCEED-DM Si rate (Trickle 2210.14917), coupling g_e^2; >= 3.5 eV')


def register(name, cfg):
    CONFIGS[name] = cfg


def save(res_f, new):
    """Merge into the results file under an exclusive lock (re-read inside the lock, so concurrent runs cannot drop each other's keys)."""
    import fcntl
    with open(res_f + '.lock', 'w') as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        cur = json.load(open(res_f)) if os.path.exists(res_f) else {}
        cur.update(new)
        tmp = f'{res_f}.tmp{os.getpid()}'
        json.dump(cur, open(tmp, 'w'), indent=1)
        os.replace(tmp, res_f)


def provenance(analysis, variant, resp='default'):
    """Metadata stored with every result key: code version, date, analysis card, ionization variant, Si response file."""
    import subprocess
    try:
        rev = subprocess.run(['git', 'rev-parse', '--short', 'HEAD'], cwd=HERE, capture_output=True, text=True).stdout.strip()
        dirty = bool(subprocess.run(['git', 'status', '--porcelain', '.'], cwd=ROOT, capture_output=True, text=True).stdout.strip())
    except OSError:
        rev, dirty = '', None
    return dict(git=rev + ('+dirty' if dirty else ''), date=time.strftime('%Y-%m-%d %H:%M'), analysis=analysis, variant=variant,
                si_response={'default': 'QCDark2 Si_comp.h5', 'qcdark2': 'QCDark2 Si_comp.h5',
                             'package': os.path.basename(core.SI_RESPONSE),
                             'package_onset': os.path.basename(core.SI_RESPONSE) + f' + onset {core.ONSET_CALIBRATED}'}[resp])


def add_classical(res, n, an, root_file, c, variant):
    """Store '{n}|{an}_classical': the CCDarkSens Asimov/Wilks limit recalibrated to a classical CL_s+b 90 % limit for a median
    (n_obs = b) experiment, from the scan's own q(sigma) table (ccdarksens.classical_limits)."""
    if not root_file or not os.path.exists(root_file):
        return
    cl = C.classical_limits(root_file)
    ul = [u if (u and f in ('ok', 'poor_fit')) else None for u, f in zip(cl['UL'], cl['flag'])]
    ml = c.get('mass_label', 1.0)
    res[f'{n}|{an}_classical'] = dict(mchi_MeV=[m / ml for m in cl['mchi_MeV']], UL=ul, eps=cl['eps'], b_eff=cl['b'], S_UL=cl['S_UL'], flag=cl['flag'],
                                      desc=c['desc'], coupling=c['coupling'], variant=variant,
                                      meta=dict(provenance(an, variant, c.get('resp', 'default')), method='CLs+b median, fit of scan q(sigma)', root=root_file))


def add_classical_multi(res, n, an, mass_root, c, variant):
    """As add_classical for a windowed scan: one ROOT file per mass group; each mass is taken from the file that scanned it last."""
    ml = c.get('mass_label', 1.0)
    rows = {}
    for rf in sorted(set(mass_root.values()), key=lambda f: list(mass_root.values()).index(f)):
        if not rf or not os.path.exists(rf):
            continue
        cl = C.classical_limits(rf)
        mine = [m for m, f in mass_root.items() if f == rf]
        for i, m_ in enumerate(cl['mchi_MeV']):
            if not mine:
                break
            mm = min(mine, key=lambda x: abs(np.log(x / m_)))
            if abs(np.log(mm / m_)) > 1e-3:
                continue
            u, fl = cl['UL'][i], cl['flag'][i]
            rows[mm] = dict(UL=u if (u and fl in ('ok', 'poor_fit')) else None, eps=cl['eps'][i], b=cl['b'][i], S_UL=cl['S_UL'][i], flag=fl)
    ms = sorted(rows)
    if not ms:
        return
    res[f'{n}|{an}_classical'] = dict(mchi_MeV=[m / ml for m in ms], UL=[rows[m]['UL'] for m in ms], eps=[rows[m]['eps'] for m in ms],
                                      b_eff=[rows[m]['b'] for m in ms], S_UL=[rows[m]['S_UL'] for m in ms],
                                      flag=[rows[m]['flag'] for m in ms], desc=c['desc'], coupling=c['coupling'], variant=variant,
                                      meta=dict(provenance(an, variant, c.get('resp', 'default')), method='CLs+b median, fit of scan q(sigma)',
                                                root=sorted(set(mass_root.values()))))


def classical_only(names, analyses, variant='cascade_mc'):
    """Recompute the classical keys from ROOT files already on disk (no rescan)."""
    import glob
    res_f = os.path.join(ROOT, 'results', 'limits.json')
    res = {}
    for n in names:
        for an in analyses:
            grp = sorted(glob.glob(os.path.join(W, n, an, 'g*', 'result.json'))) + glob.glob(os.path.join(W, n, an, 'edge', 'result.json'))
            if grp:                          # windowed layout: one result.json + ROOT file per mass group (edge rescan last)
                mass_root = {}
                for rj in grp:
                    r = json.load(open(rj))
                    mass_root.update({float(m): r['root_file'] for m in r['mchi_MeV']})
                add_classical_multi(res, n, an, mass_root, CONFIGS[n], variant)
                print(n, an, 'classical from', len(grp), 'group files', flush=True)
                continue
            fs = sorted(glob.glob(os.path.join(W, n, an, 'out', '**', '*.root'), recursive=True))
            fs = [f for f in fs if 'qtarget' not in os.path.basename(f)]
            if fs:
                add_classical(res, n, an, fs[-1], CONFIGS[n], variant)
                print(n, an, 'classical from', fs[-1], flush=True)
            else:
                print(n, an, 'no ROOT file', flush=True)
    save(res_f, res)


def refined_masses(c, resp, masses0, ml):
    """Adaptive mass grid from cheap proxies of every analysis: ideal counts with >= 1 and >= 2 electrons and in 2-4 e- (step
    ionization). The p100K/cascade response smooths these thresholds, so resolving the proxies resolves the limits."""
    spectra = {}

    def proxy(m):
        E, R = c['spec'](m, resp)
        spectra[float(m * ml)] = (E, R)
        if len(E) < 2:
            return None
        a = [core.counts_above(E, R, k, 1.0) for k in (1, 2, 5)]
        return [a[0], a[1], a[1] - a[2]]

    ms, _ = MG.refine(proxy, masses0, tol=c.get('mass_tol', 0.03), max_depth=4, thr_ratio=1.05)
    return np.array(ms), {float(m * ml): spectra[float(m * ml)] for m in ms}


N_WINDOW_MIN, N_WINDOW_MAX = 0.3, 30.0   # a 90% CL counting limit implies a few signal events in the window (2-4 e-; 2-20 e- for
                                         # ne20, whose 1 e- bin is dark-current dominated), not ~0 and not hundreds


def window_of(an):
    """(first, last) charge bin and exposure [kg-yr] of an analysis key such as 'pattern_lowdc_3kgyr@p100K'."""
    base = an.split('@')[0].replace('_classical', '')
    expo = 3.0 if '3kgyr' in base else 10.0 if '10kgyr' in base else 1.0
    return ((2, 20) if base.startswith('ne20') else (2, 4)), expo


def mask_noncounting(c, resp, an, masses_MeV, UL, spectra=None, ml=1.0):
    """Masses below the curve minimum whose 'limit' implies fewer than N_WINDOW_MIN or more than N_WINDOW_MAX signal events in the window (RK p100K
    yield, no efficiency). These sit below the kinematic threshold of the window: CCDarkSens then returns grid-quantised,
    exposure-independent values from single-electron saturation, not a counting limit (found 2026-12-15 with the dense mass grid).
    Returns the list of masked masses."""
    import validation_recasts as V
    u = [x for x in UL if x]
    if not u:
        return []
    m_min = masses_MeV[[i for i, x in enumerate(UL) if x == min(u)][0]]
    (lo, hi), expo = window_of(an)
    bad = []
    for m, x in sorted(zip(masses_MeV, UL)):       # the region is contiguous from the lowest mass: stop at the first good point
        if m >= m_min:
            break
        if not x:
            continue
        E, R = spectra[float(m * ml)] if spectra and float(m * ml) in spectra else c['spec'](m, resp)
        r = V.bin_rates(E, R, V.rk_probs(E)) if len(E) > 1 else np.zeros(21)
        nw = x * r[lo:hi + 1].sum() * expo
        if not (N_WINDOW_MIN <= nw <= N_WINDOW_MAX):
            bad.append(m)
        else:
            break
    return bad


def apply_mask(res, key, bad):
    d = res[key]
    s = set(round(m, 9) for m in bad)
    d['UL'] = [None if round(m, 9) in s else x for m, x in zip(d['mchi_MeV'], d['UL'])]
    d.setdefault('meta', {})['masked_noncounting'] = dict(masses_MeV=sorted(bad), rule=f'window events at the limit outside [{N_WINDOW_MIN:g}, {N_WINDOW_MAX:g}]')


def run(names, analyses, variant='cascade_mc', ideal=True):
    """variant: CCDarkSens ionization variant of the Si card. The default ('cascade_mc') is stored as '<config>|<analysis>'; any
    other as '<config>|<analysis>@<variant>' (own scan directory), so ionization-model systematics never overwrite the headline."""
    resps = {}
    res_f = os.path.join(ROOT, 'results', 'limits.json')
    res = {}
    for n in names:
        c = CONFIGS[n]
        t = time.time()
        rates = os.path.join(W, n, 'rates')
        masses, gs = c.get('masses', MASSES), c.get('gs', GS)
        rk = c.get('resp', 'default')
        if rk not in resps:
            resps[rk] = core.RESPONSES[rk]()
        resp = resps[rk]
        ml = c.get('mass_label', 1.0)        # CCDarkSens sees masses * ml (labels only); stored back in true MeV
        full = c.get('full_grid') or os.environ.get('LDM_FULL_GRID') == '1'
        if full:                             # the full rectangular grid (before 2026-12-14)
            info = C.write_rate_grid(lambda m: c['spec'](m / ml, resp), 'Si', c['tag'], masses * ml, gs, rates, note=c['desc'])
            spectra = None
        else:                                # adaptive coupling windows (ccdarksens.scan_windowed); spectra computed once
            if c.get('fixed_masses') or os.environ.get('LDM_FIXED_MASSES') == '1':
                spectra = {float(m * ml): c['spec'](m, resp) for m in masses}
            else:                            # adaptive mass grid (ldm/massgrid.py): no sampling kinks in any curve
                masses, spectra = refined_masses(c, resp, masses, ml)
        if ideal and variant == 'cascade_mc':
            n_ul = core.poisson_ul(0)
            ul = []
            for m in masses:
                E, R = spectra[float(m * ml)] if spectra else c['spec'](m, resp)
                cnt = core.counts_above(E, R, 2, 1.0)
                ul.append(n_ul / cnt if cnt > 0 else None)
            res[f'{n}|ideal_ne2'] = dict(mchi_MeV=list(masses), UL=ul, desc=c['desc'], coupling=c['coupling'],
                                         meta=provenance('ideal_ne2', 'step', rk))
        for an0 in analyses:
            an = an0 if variant == 'cascade_mc' else f'{an0}@{variant}'
            wd = os.path.join(W, n, an.replace('@', '_'))
            if full:
                out = C.scan(C.SI_CARD, f'{n}_{an0}_{variant}', c['tag'], masses * ml, gs, rates, wd, analysis=an0, variant=variant)
                ul = [u if u < 0.9 * gs[-1] else None for u in out['UL']]
                win = None
            else:
                out = C.scan_windowed(C.SI_CARD, f'{n}_{an0}_{variant}', c['tag'], masses * ml, gs, spectra, rates, wd,
                                      analysis=an0, variant=variant, note=c['desc'])
                ul = out['UL']
                win = dict(groups=out['groups'], edge_rescanned=[m / ml for m in out['edge_rescanned']], files_written=out['files_written'])
            out['mchi_MeV'] = [m / ml for m in out['mchi_MeV']]
            meta = provenance(an, variant, rk)
            if win:
                meta['coupling_windows'] = win
            res[f'{n}|{an}'] = dict(mchi_MeV=out['mchi_MeV'], UL=ul, desc=c['desc'], coupling=c['coupling'], variant=variant, meta=meta)
            if full:
                add_classical(res, n, an, out.get('root_file'), c, variant)
            else:
                add_classical_multi(res, n, an, out['mass_root'], c, variant)
            for k in (f'{n}|{an}', f'{n}|{an}_classical'):
                if k in res:
                    apply_mask(res, k, mask_noncounting(c, resp, an, res[k]['mchi_MeV'], res[k]['UL'], spectra, ml))
            save(res_f, res)
            ok = [(m, u) for m, u in zip(out['mchi_MeV'], ul) if u]
            print(f'{n}|{an}: {len(ok)} masses, best {min(u for _, u in ok):.2e}' if ok else f'{n}|{an}: no limit',
                  f'({time.time() - t:.0f} s)', flush=True)
        save(res_f, res)
        if os.environ.get('LDM_KEEP_RATES') != '1':   # rate files are scratch (audit Sec. 4): keep the file count low
            print(n, 'rate files removed:', C.clear_rate_grid(rates), flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--configs', default='')
    ap.add_argument('--analyses', default='pattern_lowdc')
    ap.add_argument('--list', action='store_true')
    ap.add_argument('--variant', default='cascade_mc', help="ionization variant of the Si card (cascade_mc, p100K)")
    ap.add_argument('--classical-only', action='store_true', help='only recompute the classical keys from existing ROOT files')
    a = ap.parse_args()
    if a.list:
        for k, v in CONFIGS.items():
            print(k, ':', v['desc'])
        sys.exit()
    names, ans = [s for s in a.configs.split(',') if s] or list(CONFIGS), [s for s in a.analyses.split(',') if s]
    if a.classical_only:
        classical_only(names, ans)
    else:
        run(names, ans, variant=a.variant)
