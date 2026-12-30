"""Task 11: the back-contact collection profile at 135 K with NO fitted parameter.

Inputs, all fixed before looking at the Fe-55 points:
- doping in the Si (default since 2026-12-15, tail/default_profile.py): the digitized back-side ToF-SIMS from the poly/Si
  interface (D_STACK_UM), smoothed by 0.06 um in log N, continued past the end of the SIMS by the Fair-Tsai in-diffusion profile
  at a 1000 C equivalent anneal (calibrated to the SIMS only; 950-1050 C fit the SIMS equally and 1000 C was chosen with the
  Fe-55 spectrum in view, fe55fold/README.md). Variants 'lam*': the earlier exponential tail with the e-fold length of the
  SIMS's own last 0.8 / 0.5 um (0.46 / 0.56 um);
- contact: the ohmic poly, S = s_ohmic(135 K) (thermionic hole velocity);
- Auger: C(135 K, n) = C_exp(300 K) x [2 C_dir(135 K, n) + C_pa(135 K, n)] / [2 C_dir(300 K, n) + C_pa(300 K, n)].
  C_dir: our direct eeh calculation (auger/direct_eeh.py, results/auger_direct_*.json), x2 to put it in Bushick & Kioupakis's
  counting, which their phonon-assisted numbers use (README 'Validation at 300 K'); the ratio cancels the convention and the
  absolute scale is the measured C_exp = 2.8e-31 (Dziewior & Schmid 1977, heavily doped n-Si at 300 K).
  C_pa (PA_SOURCE = 'ours', default since 2026-12-15): our converged phonon-assisted eeh at 1e19 (auger/phonon_assisted
  runs, results/auger_pa_w12_{135,300}_1e19_conv.json, eta-fit value b, x2 to BK counting), log-log interpolated in T between
  135 and 300 K. PA_SOURCE = 'bk' (before):
  Bushick & Kioupakis, PRL 131, 076902 (2023), supplement Eq. S10 / Table S2 (T at 1e18) times a free-carrier screening
  factor: 'dynamic' = 1 (the exchanged energy ~Eg is far above the plasma energy, so the electron gas does not screen; scratch
  dyn_screen.py) or 'static' = their 300 K density model, Eq. S9 / Table S1, [1 + (1e18/n*)^g] / [1 + (n/n*)^g].
  C_dir(300 K, n): val300 at 1e18 times their direct density shape (Eq. S9: n* 3.15e21, alpha 0.90; < 3 % up to 1e20).
- model H4 (Fermi-Dirac, Mott transition, band-gap narrowing) of src/dmtargets/cce_models.py, with the band-gap narrowing
  swapped at run time (set_bgn) for our finite-temperature RPA result, bgn/run_bgn.py -> results/bgn_rpa.json ('rpa', the
  default here: 6 anisotropic valleys, minority hole as a test particle, hole-donor to all orders, DFT valence screening
  eps_M(q) and DFT Bloch form factors). Variants: 'rpa_ema' = the same in plain effective-mass theory (eps = 11.7, form
  factors 1); 'rpa_eps' = DFT eps_M(q) without the form factors; 'rpa_resta' = effective-mass theory with Resta's eps_b(q);
  'rpa_2nd' = hole-donor in second order; 'rpa_e_nl' = electron-donor beyond second order (upper bound below 1e19);
  'jellium' = the many-body jellium model built into cce_models (the earlier default).
  The C_eff reference was fitted with the jellium narrowing and Arora mobility and is evaluated that way.
- hole mobility: 'arora' = the empirical MAJORITY-hole fit built into cce_models; 'fp' = our minority-hole mobility
  (transport/hole_mobility.py -> results/hole_mobility_fp.json, 135 K; phonon part = the user's first-principles zero-field
  phonon-limited mobility, transport/phonon_gwsqp360k20.json, 3010 cm^2/Vs at 135 K; neutral donors as a hole on hydrogen,
  sigma_d0); 'fp_015kVcm' = the same with the user's 0.15 kV/cm values (2581 at 135 K, lower bracket); 'fp_placeholder' = the
  same with the measured lattice mobility of pure Si (2720 at 135 K) used before the user's values were in;
  'fp_erginsoy' / 'fp_noneutral' = the same with Erginsoy's electron formula / without neutral-donor scattering (brackets);
  'fp_anchor300' = fp x min(1, 2 mu_Arora(300 K, N) / mu_fp(300 K, N)): the computed T and N dependence anchored to the
  measured ~2x majority ratio at 300 K (del Alamo & Swanson), as the Auger C is anchored to its measured 300 K value.
- SRH: 'fossum' = the empirical doping-dependent SRH term built into cce_models; 'off' = intrinsic (Auger only), the
  first-principles baseline (a perfect crystal has no SRH; any SRH needs measured defect data).
  The swap is done here at run time (cm.mobility_p / cm.lifetime_p), not by editing cce_models.

Writes results/cce_firstprinciples_prediction.json and figures/cce_firstprinciples_prediction.png.
"""
from __future__ import annotations

import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
from dmtargets import cce_models as cm  # noqa: E402
from dmtargets.cce_models import (D_STACK_UM, FE55_OUTER_UM, SIMS_END_UM, cce, crossings, s_ohmic,  # noqa: E402
                                  sims_doping_table)

_MOB0, _LIFE0, _BGN0 = cm.mobility_p, cm.lifetime_p, cm.bgn_table
sys.path.insert(0, os.path.join(HERE, '..', 'mott'))
import install as donor_install  # noqa: E402

# Donor statistics (E_d(N) and the localized fraction b(N) in the charge-neutrality solve). 'calc' = mott/donor_mott.py
# (Kohn-Luttinger envelope with DFT eps(q), continuum lowering from the RPA BGN table, Edwards-Sienko localization), the
# default; 'anchored' = the same with the 1s(A1) level fixed at the measured 45.59 meV (valley-orbit); 'static' = statically
# screened binding instead of continuum lowering (bracket); 'altermatt' = the empirical model built into cce_models.
# The 'fp' minority mobility is the one computed with the same statistics (hole_mobility_fp<tag>.json; 'static' reuses the
# 'calc' mobility).
DONORS_DEFAULT = 'calc'
DONOR_FILES = {'calc': 'donor_mott.json', 'anchored': 'donor_mott_anchored.json', 'static': 'donor_mott_static.json',
               'calc_ncmeas': 'donor_mott.json', 'altermatt': None}
MOB_TAG = {'calc': '_mott', 'anchored': '_mottanch', 'static': '_mott', 'calc_ncmeas': '_mott', 'altermatt': ''}
# N_c: the calculated N_c(T) (calc/nc_dft.py, DFT valley box) in every calculated variant; 'calc_ncmeas' = calculated donors with
# the measured-fit 2.8e19 (T/300)^1.5 (shows the N_c step alone); 'altermatt' keeps cce_models' own 2.8e19 law.
_DONORS = [DONORS_DEFAULT]


def set_donors(name=DONORS_DEFAULT):
    """Install the donor statistics 'name' into cm.fermi_eta (set_donors() restores the default)."""
    if DONOR_FILES[name] is None:
        donor_install.restore(cm)
    else:
        donor_install.install(cm, DONOR_FILES[name], **({'Nc300': 2.8e19} if name == 'calc_ncmeas' else {}))
    _DONORS[0] = name


set_donors()            # the calculated statistics are the model default for every script that imports this module
BGN_DEFAULT = 'rpa'
BGN_KEYS = {'rpa': 'dEg', 'rpa_ema': 'dEg_ema', 'rpa_eps': 'dEg_dft_eps', 'rpa_resta': 'dEg_resta', 'rpa_2nd': 'dEg_2nd',
            'rpa_e_nl': 'dEg_e_nl'}


def set_bgn(model=None, T=135.0):
    """Swap cce_models' band-gap narrowing table: None / 'jellium' restores cce_models' own (bgn_manybody); 'rpa' and its
    variants come from results/bgn_rpa.json (bgn/run_bgn.py), interpolated in log10 N and held flat outside 1e16-5e20."""
    if model is None or model == 'jellium':
        cm.bgn_table = _BGN0
        return
    md = model.endswith('_md')                          # + multi-donor (beyond first order in N) hole term, bgn/bgn_multidonor.py
    if md:
        model = model[:-3]
    d = json.load(open(os.path.join(RES, os.environ.get('BGN_JSON', 'bgn_rpa.json'))))['T'][f'{T:.0f}']   # BGN_JSON: opt-in variant table (Dec 18)
    # The narrowing depends on N only through the free-electron density n (ionized donors = n), so the table is indexed by n
    # and evaluated at n(N) of whatever donor statistics cce_models currently uses (exact for any statistics).
    ln = np.log10([r['n_cm3'] for r in d]); tb = np.array([r[BGN_KEYS[model]] for r in d])
    o = np.argsort(ln); ln, tb = ln[o], tb[o]
    if md:
        mres = json.load(open(os.path.join(RES, os.environ.get('BGN_MD_JSON', 'bgn_multidonor.json'))))['T'][f'{T:.0f}']
        mrec = mres[max(mres, key=int)]                                  # finest time slicing
        lm = np.log10([r['n_cm3'] for r in mrec]); dl = np.array([max(r['delta'], 0.0) for r in mrec])
        tb = tb + np.interp(ln, lm, dl, left=0.0)                        # delta -> 0 at low N (first order exact there)

    def table(N, T_=T):
        n = cm.free_electrons_fd(np.maximum(np.asarray(N, float), 1.0), T_)
        return np.interp(np.log10(np.maximum(n, 1.0)), ln, tb)
    cm.bgn_table = table



def set_transport(mob='arora', srh='fossum', T=135.0):
    """Swap the hole mobility and the SRH term used by cm.cce (restored by set_transport())."""
    if mob == 'arora':
        cm.mobility_p = _MOB0
    else:
        # fp_015kVcm / fp_placeholder / fp_sqrtE were computed with the Altermatt statistics (earlier stages)
        tag = {'fp_015kVcm': '_015kVcm', 'fp_placeholder': '_placeholder', 'fp_sqrtE': '_sqrtE'}.get(mob, MOB_TAG[_DONORS[0]])
        d = json.load(open(os.path.join(RES, f'hole_mobility_fp{tag}.json')))
        tab = d['T'][f'{T:.0f}']['table']
        lN = np.log([r['N'] for r in tab])
        key = {'fp': lambda r: r['mu'], 'fp_anchor300': lambda r: r['mu'], 'fp_noneutral': lambda r: r['mu_no_neutral'],
               'fp_erginsoy': lambda r: r['mu_neutral']['erginsoy'], 'fp_015kVcm': lambda r: r['mu'],
               'fp_placeholder': lambda r: r['mu'], 'fp_sqrtE': lambda r: r['mu']}[mob]
        lm = np.log([key(r) for r in tab])
        if mob == 'fp_anchor300':                # x min(1, 2 mu_Arora(300 K) / mu_fp(300 K)): the measured ~2x at 300 K
            t3 = d['T']['300']
            f = np.minimum(1.0, 2.0 * np.array(t3['arora_majority_same_N']) / np.array([r['mu'] for r in t3['table']]))
            lm = lm + np.log(f)
        cm.mobility_p = lambda N, T_=T: np.exp(np.interp(np.log(np.maximum(N, 1.0)), lN, lm))
    if srh == 'fossum':
        cm.lifetime_p = _LIFE0
    else:
        def life(n, N, C_auger=2.8e-31):
            C = C_auger(n) if callable(C_auger) else C_auger
            return 1.0 / (C * n ** 2)
        cm.lifetime_p = life

RES = os.path.join(HERE, '..', 'results')
FIG = os.path.join(HERE, '..', 'figures')
KB = 8.617333e-5
C_EXP_300 = 2.8e-31
SIG = '0.006'                                   # delta width used (12 meV is too broad at kT(135 K) = 11.6 meV)


def bk_pa_T(T):
    """Phonon-assisted eeh coefficient at 1e18 vs T (Bushick-Kioupakis Eq. S10, Table S2; their counting)."""
    nl = 1 / np.expm1(0.018 / (KB * T)); nh = 1 / np.expm1(0.059 / (KB * T))
    return 5.47e-32 * nl + 4.43e-32 * nh + 8.69e-32 * (1 + nl) + 1.22e-36 * (1 + nh)


PA_SOURCE = 'ours'


def pa_ours():
    """{T: C_pa in BK counting} from our converged 1e19 runs (eta fit b, x2)."""
    out = {}
    for T in (135, 300):
        d = json.load(open(os.path.join(RES, f'auger_pa_w12_{T}_1e19_conv.json')))
        out[float(T)] = 2 * d['eta_fit']['b']
    return out


def pa_T(T):
    """Phonon-assisted eeh coefficient (BK counting) used by the Auger temperature law."""
    if PA_SOURCE == 'bk':
        return bk_pa_T(T)
    p = pa_ours()
    lT = np.log([135.0, 300.0]); lc = np.log([p[135.0], p[300.0]])
    return float(np.exp(lc[0] + (lc[1] - lc[0]) * (np.log(T) - lT[0]) / (lT[1] - lT[0])))


def bk_pa_screen(n):
    """Their 300 K density dependence of the phonon-assisted part, normalised to 1 at 1e18 (Eq. S9, Table S1)."""
    g = lambda x: 1 / (1 + (x / 1.97e19) ** 0.79)
    return g(np.asarray(n, float)) / g(1e18)


def bk_dir_n(n):
    g = lambda x: 1 / (1 + (x / 3.15e21) ** 0.90)
    return g(np.asarray(n, float)) / g(1e18)


def load_direct():
    """{(T, n): C_direct (our counting)} from results/auger_direct_*.json; only free-carrier-unscreened runs with the
    many-body gaps (the static-screening bound and the del Alamo gap variant are reported separately)."""
    out, extra = {}, {}
    for f in sorted(f for f in glob.glob(os.path.join(RES, 'auger_direct_*.json')) if '_ctn_' not in f):   # C(T,n) map: tscan/
        d = json.load(open(f)); a = d['args']; tag = os.path.basename(f)[13:-5]
        c = d['C'][SIG]
        rec = dict(T=a['T'], n=a['n'], eg=a['eg'], screen=a.get('screen', 'none'), C=c['C_cm6_s'], err=c['err'], tag=tag)
        if rec['screen'] != 'none' or tag.endswith('eg109'):
            extra[tag] = rec
        else:
            out[(a['T'], a['n'])] = rec
    return out, extra


def c_dir_135(direct, n):
    """log-log interpolation in n of the 135 K direct values (constant beyond the computed range)."""
    pts = sorted((k[1], v['C']) for k, v in direct.items() if abs(k[0] - 135) < 1)
    ns, cs = np.log([p[0] for p in pts]), np.log([p[1] for p in pts])
    return np.exp(np.interp(np.log(np.maximum(n, 1.0)), ns, cs))


def main():
    direct, extra = load_direct()
    v300 = direct[(300.0, 1e18)]['C']
    have135 = sorted(k[1] for k in direct if abs(k[0] - 135) < 1)
    pa135, pa300 = pa_T(135.0), pa_T(300.0)

    def C_of(screen, scale=1.0):
        sf = (lambda n: 1.0) if screen == 'dynamic' else bk_pa_screen
        def C(n):
            n = np.asarray(n, float)
            num = 2 * c_dir_135(direct, n) + pa135 * sf(n)
            den = 2 * v300 * bk_dir_n(n) + pa300 * sf(n)
            return scale * C_EXP_300 * num / den
        return C

    z = np.linspace(0, 8, 1601)
    S = s_ohmic(135.0)
    tgt = np.array(FE55_OUTER_UM) - D_STACK_UM
    dat = json.load(open(os.path.join(ROOT, 'data', 'pcc', 'sims_back_P_digitized.json')))
    zs, Ns = np.array(dat['depth_um']), np.array(dat['P_cm3'])
    lam_fit = {}
    for lo in (SIMS_END_UM - 0.8, SIMS_END_UM - 0.5):
        m = (zs > lo) & (zs <= SIMS_END_UM)
        lam_fit[f'{lo:.2f}-{SIMS_END_UM:.2f}'] = float(-1 / np.polyfit(zs[m], np.log(Ns[m]), 1)[0])
    lams = list(lam_fit.values())

    sys.path.insert(0, os.path.join(HERE, '..', 'tail'))
    from default_profile import default_table
    tab0 = default_table(z)
    set_bgn(BGN_DEFAULT)
    cases = {}
    for screen in ('dynamic', 'static'):
        phi = cce('H4', z, S_cm_s=S, T=135.0, C_auger=C_of(screen), table=tab0)
        c = np.array(crossings(z, phi))
        cases[f'{screen}_default'] = dict(screen=screen, profile='default (SIMS + 1000 C tail)', crossings_si=c.tolist(),
                                          crossings_outer=(c + D_STACK_UM).tolist(),
                                          rms_um=float(np.sqrt(np.mean((c - tgt) ** 2))), phi=phi)
    for screen in ('dynamic', 'static'):
        for lam2 in lams:
            phi = cce('H4', z, S_cm_s=S, T=135.0, C_auger=C_of(screen), table=sims_doping_table(lam2, z_grid=z))
            c = np.array(crossings(z, phi))
            cases[f'{screen}_lam{lam2:.2f}'] = dict(screen=screen, lam2=lam2, crossings_si=c.tolist(),
                                                     crossings_outer=(c + D_STACK_UM).tolist(),
                                                     rms_um=float(np.sqrt(np.mean((c - tgt) ** 2))), phi=phi)
    # references on the same footing (same lam2 = SIMS fit): the standard constant C (temperature-independent Auger, with the
    # default fp mobility and Fossum SRH) and the fitted C_eff (as fitted: jellium gap narrowing, Arora mobility)
    refs = {}
    for name, Cc in (('C_2.8e-31', 2.8e-31), ('C_eff_8.9e-32', 8.91e-32)):
        set_bgn('jellium' if name.startswith('C_eff') else BGN_DEFAULT)
        set_transport('arora' if name.startswith('C_eff') else 'fp', 'fossum')
        phi = cce('H4', z, S_cm_s=S, T=135.0, C_auger=Cc, table=tab0)
        c = np.array(crossings(z, phi))
        refs[name] = dict(crossings_outer=(c + D_STACK_UM).tolist(), rms_um=float(np.sqrt(np.mean((c - tgt) ** 2))), phi=phi,
                          bgn='jellium' if name.startswith('C_eff') else BGN_DEFAULT)
    set_bgn(BGN_DEFAULT); set_transport()

    # transport variants (dynamic screening, SIMS-fit tail): mobility x SRH
    transport = {}
    for mob in ('arora', 'fp', 'fp_sqrtE', 'fp_015kVcm', 'fp_placeholder', 'fp_anchor300', 'fp_erginsoy', 'fp_noneutral'):
        for srh in ('fossum', 'off'):
            set_transport(mob, srh)
            phi = cce('H4', z, S_cm_s=S, T=135.0, C_auger=C_of('dynamic'), table=tab0)
            c = np.array(crossings(z, phi))
            transport[f'mob_{mob}__srh_{srh}'] = dict(crossings_outer=(c + D_STACK_UM).tolist(),
                                                      rms_um=float(np.sqrt(np.mean((c - tgt) ** 2))), phi=phi)
    set_transport()
    # band-gap narrowing variants (dynamic screening, SIMS-fit tail, Fossum SRH): BGN model x mobility
    bgnv = {}
    for bg in ('rpa', 'rpa_ema', 'rpa_eps', 'rpa_resta', 'rpa_2nd', 'rpa_e_nl', 'jellium'):
        for mob in ('fp', 'arora'):
            set_bgn(bg); set_transport(mob, 'fossum')
            phi = cce('H4', z, S_cm_s=S, T=135.0, C_auger=C_of('dynamic'), table=tab0)
            c = np.array(crossings(z, phi))
            bgnv[f'bgn_{bg}__mob_{mob}'] = dict(crossings_outer=(c + D_STACK_UM).tolist(),
                                                rms_um=float(np.sqrt(np.mean((c - tgt) ** 2))), phi=phi)
    set_transport(); set_bgn()
    # donor-statistics variants (dynamic screening, SIMS-fit tail, Fossum SRH, RPA BGN, fp mobility with the same statistics)
    donv = {}
    for dn in ('calc', 'calc_ncmeas', 'anchored', 'static', 'altermatt'):
        set_donors(dn); set_bgn(BGN_DEFAULT); set_transport('fp', 'fossum')
        phi = cce('H4', z, S_cm_s=S, T=135.0, C_auger=C_of('dynamic'), table=tab0)
        c = np.array(crossings(z, phi))
        donv[f'donors_{dn}'] = dict(crossings_outer=(c + D_STACK_UM).tolist(), rms_um=float(np.sqrt(np.mean((c - tgt) ** 2))),
                                    phi=phi)
    set_donors(); set_transport(); set_bgn()
    mob_src = json.load(open(os.path.join(RES, 'hole_mobility_fp.json')))['phonon_source']

    ngrid = np.array([1e18, 1e19, 3e19, 1e20, 3e20])
    res = dict(
        note='H4 prediction (predict_cce.py docstring). Crossings are 10/50/90 % of the collection probability. Rows other than cases.*_lam* use the default profile.',
        fe55_outer_um=list(FE55_OUTER_UM), S_cm_s=S, lam2_from_sims_um=lam_fit, C_exp_300=C_EXP_300,
        direct_used={f"{k[0]:.0f}K_{k[1]:.0e}": v for k, v in direct.items()}, direct_extra=extra,
        computed_135K_densities=have135, C_pa_used={'source': PA_SOURCE, '135K': pa135, '300K': pa300},
        doping_default='tail/default_profile.py (SIMS smoothed 0.06 um + Fair-Tsai 1000 C tail)',
        C_135K_vs_n={s: {f'{n:.0e}': float(C_of(s)(n)) for n in ngrid} for s in ('dynamic', 'static')},
        cases={k: {kk: vv for kk, vv in v.items() if kk != 'phi'} for k, v in cases.items()},
        references={k: {kk: vv for kk, vv in v.items() if kk != 'phi'} for k, v in refs.items()},
        transport_variants={k: {kk: vv for kk, vv in v.items() if kk != 'phi'} for k, v in transport.items()},
        bgn_default=BGN_DEFAULT, donors_default=DONORS_DEFAULT,
        donor_variants={k: {kk: vv for kk, vv in v.items() if kk != 'phi'} for k, v in donv.items()},
        bgn_variants={k: {kk: vv for kk, vv in v.items() if kk != 'phi'} for k, v in bgnv.items()},
        bgn_note=('dynamic screening, SIMS-fit tail, Fossum SRH; bgn rpa = bgn/run_bgn.py default (finite-T RPA, hole-donor all '
                  'orders, DFT eps_M(q) and Bloch form factors), rpa_ema = plain effective-mass theory, rpa_eps = DFT eps(q) '
                  'without form factors, rpa_resta = effective-mass + Resta eps(q), rpa_2nd = hole-donor 2nd order, rpa_e_nl = '
                  'electron-donor beyond 2nd order (upper bound below 1e19), jellium = cce_models bgn_manybody. All other rows use bgn ' +
                  BGN_DEFAULT + ' except references.C_eff (jellium, as fitted).'),
        donor_note=('donor statistics: calc = mott/donor_mott.py (default), anchored = 1s(A1) at the measured 45.59 meV, static '
                    '= statically screened binding, altermatt = empirical cce_models model; fp mobility recomputed with each '
                    '(static uses calc). All other rows use ' + DONORS_DEFAULT + '.'),
        transport_note=('dynamic screening, SIMS-fit tail; mobility arora = empirical majority fit, fp = first-principles '
                        'minority (transport/hole_mobility.py), fp_015kVcm / fp_placeholder = phonon part from the user\'s '
                        '0.15 kV/cm values / the measured pure-Si lattice mobility, fp_sqrtE = fp with the phonon rate ~ E^1/2 '
                        '(before the EPW energy shape), '
                        'fp_erginsoy / fp_noneutral = Erginsoy / no neutral donors; srh fossum = '
                        'empirical, off = intrinsic. fp phonon part: ' + mob_src))
    os.makedirs(RES, exist_ok=True)
    json.dump(res, open(os.path.join(RES, 'cce_firstprinciples_prediction.json'), 'w'), indent=1, default=float)
    print(json.dumps({k: res[k] for k in ('lam2_from_sims_um', 'computed_135K_densities', 'C_pa_used', 'C_135K_vs_n')}, indent=1,
                     default=float))
    for k, v in (list(res['cases'].items()) + list(res['references'].items()) + list(res['transport_variants'].items())
                 + list(res['bgn_variants'].items()) + list(res['donor_variants'].items())):
        print(f"{k:22s} outer 10/50/90 % = {'/'.join(f'{x:.2f}' for x in v['crossings_outer'])} um   rms {v['rms_um']:.3f} um")

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    n = np.logspace(17.5, 20.6, 200)
    for s, ls in (('dynamic', '-'), ('static', '--')):
        ax[0].loglog(n, C_of(s)(n), ls, color='#1f5fa8', label=f'first principles, 135 K ({s} free-carrier screening)')
    ax[0].axhline(2.8e-31, color='0.4', lw=1, label='measured 300 K (Dziewior & Schmid)')
    ax[0].axhline(8.91e-32, color='#b2452c', lw=1, ls=':', label='C_eff fitted to the Fe-55 points')
    ax[0].set_xlabel('free-electron density n (cm$^{-3}$)'); ax[0].set_ylabel('eeh Auger coefficient C (cm$^6$/s)')
    ax[0].set_ylim(5e-32, 5e-31); ax[0].legend(fontsize=7.5, loc='lower left')
    zo = z + D_STACK_UM
    lam0 = f'{lams[0]:.2f}'
    ax[1].plot(zo, cases['dynamic_default']['phi'], color='#1f5fa8', label='no fit, dynamic screening')
    ax[1].plot(zo, cases['static_default']['phi'], '--', color='#1f5fa8', label='no fit, static screening')
    ax[1].plot(zo, cases[f'dynamic_lam{lam0}']['phi'], ':', color='#1f5fa8', lw=1, label='same, old exponential tail')
    ax[1].plot(zo, refs['C_2.8e-31']['phi'], color='0.5', lw=1, label='C = 2.8e-31 (300 K value)')
    ax[1].plot(zo, refs['C_eff_8.9e-32']['phi'], ':', color='#b2452c', label='C_eff = 8.9e-32 (fitted)')
    ax[1].plot(zo, transport['mob_fp__srh_fossum']['phi'], color='#2a8a5a', lw=1.4,
               label='no fit + first-principles minority mobility')
    ax[1].plot(zo, transport['mob_fp__srh_off']['phi'], '-.', color='#2a8a5a', lw=1.4,
               label='same, SRH off (intrinsic)')
    ax[1].plot(zo, transport['mob_fp_anchor300__srh_fossum']['phi'], ':', color='#2a8a5a', lw=1.6,
               label='first-principles mobility anchored at 300 K')
    ax[1].plot(zo, bgnv['bgn_jellium__mob_fp']['phi'], '--', color='0.55', lw=1.2,
               label='first-principles mobility, jellium gap narrowing (before)')
    ax[1].plot(FE55_OUTER_UM, (0.1, 0.5, 0.9), 'ko', ms=6, label='Fe-55 10/50/90 % points')
    ax[1].axvline(D_STACK_UM, color='0.7', lw=0.8); ax[1].text(D_STACK_UM + 0.03, 0.95, 'poly/Si', fontsize=8, color='0.4')
    ax[1].set_xlim(1.2, 6); ax[1].set_xlabel('depth from the outer surface (um)'); ax[1].set_ylabel('collection probability')
    ax[1].legend(fontsize=7.5, loc='lower right')
    fig.suptitle('Back contact at 135 K (SIMS + 1000 C diffusion tail, ohmic poly, H4, RPA gap narrowing, our Auger C(T))',
                 fontsize=10)
    fig.tight_layout()
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, 'cce_firstprinciples_prediction.png'), dpi=150)


if __name__ == '__main__':
    main()
