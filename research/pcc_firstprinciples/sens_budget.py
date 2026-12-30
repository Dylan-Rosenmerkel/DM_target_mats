"""Sensitivity budget of the no-fit collection profile (H4, 135 K): how far each input moves the 10/50/90 % depths.

Purpose: rank the measured / empirical inputs by how much they matter, so the effort to replace them by calculations goes
where it changes the answer. Every row perturbs ONE input across a stated, physically plausible range around the default
(predict_cce.py: RPA gap narrowing, first-principles minority mobility, Fossum SRH, dynamic-screening Auger, SIMS tail
e-fold from its last 0.8 um, ohmic poly).

Inputs and where they come from today (M = measured or empirical fit, C = calculated here):
  doping tail beyond the SIMS end (M: extrapolated SIMS slope)      depth of the poly/Si interface (M: SIMS)
  Nc, the conduction-band effective DOS (M: 2.8e19 (T/300)^1.5)     donor binding E_d(N) (C: mott/donor_mott.py)
  localized-donor fraction / Mott transition (C: donor_mott.py)       Auger absolute scale (M: 2.8e-31 at 300 K)
  SRH lifetime (M: Fossum)                                            hole Richardson mass (M: 0.66)
  depletion edge (assumption: where N < 1e15)                         gap narrowing, mobility (C, variants)

Run: python sens_budget.py -> results/sens_budget.json and a printed table.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'auger'))
import predict_cce as pc  # noqa: E402

cm = pc.cm
KB = 8.617333e-5
PAR0 = dict(Nc_scale=1.0, Ed_shift=0.0, nc_scale=1.0, donors=pc.DONORS_DEFAULT)
PAR = dict(PAR0)


def setup():
    """Donor statistics as in predict_cce (calculated tables, mott/install.py) with the knobs of PAR."""
    pc.set_donors(PAR['donors'])
    if pc.DONOR_FILES[PAR['donors']] is not None:
        f0 = pc.donor_install.original(cm)
        cm.fermi_eta = pc.donor_install.make_fermi_eta(f0.__F12__, pc.DONOR_FILES[PAR['donors']], Nc_scale=PAR['Nc_scale'],
                                                       Ed_shift=PAR['Ed_shift'], nc_scale=PAR['nc_scale'])


def run(z, lam2, C, S, z_end=None, d_stack=None, table_kw=None):
    kw = dict(z_grid=z)
    if d_stack is not None:
        kw['d'] = d_stack
    phi = cm.cce('H4', z, S_cm_s=S, T=135.0, C_auger=C, z_end=z_end, table=cm.sims_doping_table(lam2, **kw))
    c = np.array(cm.crossings(z, phi)) + (d_stack if d_stack is not None else cm.D_STACK_UM)
    return c


def main():
    direct, _ = pc.load_direct()
    # rebuild the default C(n) exactly as predict_cce.main does
    import inspect
    src = inspect.getsource(pc.main)
    assert 'def C_of' in src
    C_of = _extract_C_of(direct)
    z = np.linspace(0, 8, 1601)
    S0 = cm.s_ohmic(135.0)
    dat = json.load(open(os.path.join(pc.ROOT, 'data', 'pcc', 'sims_back_P_digitized.json')))
    zs, Ns = np.array(dat['depth_um']), np.array(dat['P_cm3'])
    m = (zs > cm.SIMS_END_UM - 0.8) & (zs <= cm.SIMS_END_UM)
    lam0 = float(-1 / np.polyfit(zs[m], np.log(Ns[m]), 1)[0])
    C0 = C_of('dynamic')
    tgt = np.array(cm.FE55_OUTER_UM)

    def default():
        PAR.clear(); PAR.update(PAR0); setup(); pc.set_bgn('rpa'); pc.set_transport('fp', 'fossum')

    rows = []

    def add(group, name, src, c, note=''):
        c = np.where(np.isfinite(c), c, np.nan)
        rows.append(dict(group=group, name=name, source=src, crossings_outer=c.tolist(), shift=(c - base).tolist(),
                         rms_um=float(np.sqrt(np.mean((c - tgt) ** 2))), note=note))

    default()
    base = run(z, lam0, C0, S0)
    rows.append(dict(group='default', name='default', source='-', crossings_outer=base.tolist(), shift=[0, 0, 0],
                     rms_um=float(np.sqrt(np.mean((base - tgt) ** 2)))))
    # doping
    for lam in (0.40, 0.57, 0.66):
        add('doping', f'tail e-fold {lam:.2f} um (default {lam0:.2f})', 'M', run(z, lam, C0, S0))
    for d in (1.35, 1.55):
        add('doping', f'poly/Si interface at {d:.2f} um (default {cm.D_STACK_UM})', 'M', run(z, lam0, C0, S0, d_stack=d))
    # electron statistics
    # Nc: calculated (calc/nc_dft.py), +-10 % (the 300 K benchmark spread is 5 %); E_d +-5 meV: the spread of the calculated 1s levels (32.4 meV envelope vs 45.6 meV 1s(A1));
    # n_c x 0.8 / 1.25: the Edwards-Sienko constant 0.26 +- 0.02 (n_c ~ const^3); then the other statistics models
    lab = dict(Nc_scale=('N_c x {:g} (calculated N_c)', 'C'), Ed_shift=('E_d {:+.3f} eV', 'C'),
               nc_scale=('Mott density x {:g}', 'C'), donors=('donor statistics {}', 'C'))
    for k, vals in (('Nc_scale', (0.9, 1.1)), ('Ed_shift', (-0.005, 0.005)), ('nc_scale', (0.8, 1.25)),
                    ('donors', ('anchored', 'static', 'altermatt'))):
        for v in vals:
            default(); PAR[k] = v; setup(); pc.set_transport('fp', 'fossum')
            add('statistics', lab[k][0].format(v), 'M' if v == 'altermatt' else lab[k][1], run(z, lam0, C0, S0))
    default()
    # Auger absolute scale
    for f in (0.5, 0.57, 2.0):
        add('auger', f'C x {f:g}', 'M (300 K anchor)', run(z, lam0, lambda n, f=f: f * C0(n), S0),
            note='x0.57 = the physical total if the published first-principles values carry a spurious factor 2' if f == 0.57 else '')
    # SRH
    pc.set_transport('fp', 'off'); add('srh', 'SRH off (intrinsic)', 'M', run(z, lam0, C0, S0)); default()
    # mobility
    for mob in ('fp_015kVcm', 'fp_erginsoy', 'fp_noneutral', 'arora'):
        pc.set_transport(mob, 'fossum'); add('mobility', f'mobility {mob}', 'C' if mob != 'arora' else 'M', run(z, lam0, C0, S0))
    default()
    mob_fp = cm.mobility_p
    for f in (0.9, 1.1):
        cm.mobility_p = lambda N, T=135.0, f=f: f * mob_fp(N, T)
        add('mobility', f'mobility x {f:g}', 'C', run(z, lam0, C0, S0))
    default()
    # gap narrowing
    for bg in ('rpa_ema', 'rpa_eps', 'rpa_2nd', 'rpa_e_nl', 'jellium'):
        try:
            pc.set_bgn(bg); add('bgn', f'gap narrowing {bg}', 'C', run(z, lam0, C0, S0))
        except Exception as e:      # noqa: BLE001
            print('skip', bg, e)
    default()
    bt = cm.bgn_table
    for f in (0.9, 1.1):
        cm.bgn_table = lambda N, T=135.0, f=f: f * bt(N, T)
        add('bgn', f'gap narrowing x {f:g} (slope)', 'C', run(z, lam0, C0, S0))
    for dm in (-5e-3, 5e-3):
        cm.bgn_table = lambda N, T=135.0, dm=dm: bt(N, T) + dm * (np.asarray(N, float) > 1e17)
        add('bgn', f'gap narrowing {1e3 * dm:+.0f} meV (N > 1e17)', 'C', run(z, lam0, C0, S0))
    default()
    # contact and depletion edge
    for S in (S0 * 0.5, 1e4):
        add('contact', f'S = {S:.2g} cm/s (default {S0:.2g})', 'M', run(z, lam0, C0, S))
    for Nend in (1e14, 1e16):
        tab = cm.sims_doping_table(lam0, z_grid=z)
        Nz = cm.doping(z, table=tab)
        add('depletion', f'depletion edge where N < {Nend:.0e} (default 1e15)', 'assumption',
            run(z, lam0, C0, S0, z_end=float(z[np.argmax(Nz < Nend)])))
    out = dict(note=__doc__.strip().split('\n')[0], fe55_outer_um=list(cm.FE55_OUTER_UM), lam2_default=lam0, rows=rows)
    json.dump(out, open(os.path.join(HERE, 'results', 'sens_budget.json'), 'w'), indent=1, default=float)
    print(f"{'input':55s} {'10/50/90 % (um)':>20s} {'shift (um)':>24s}")
    for r in rows:
        print(f"{r['name']:55s} {'/'.join(f'{x:.2f}' for x in r['crossings_outer']):>20s} "
              f"{'/'.join(f'{x:+.2f}' for x in r['shift']):>24s}")


def _extract_C_of(direct):
    """predict_cce defines C_of inside main(); rebuild it by executing main's preamble up to the definition."""
    import inspect, textwrap
    src = textwrap.dedent(inspect.getsource(pc.main))
    body = src.split('\n', 1)[1]
    pre = body.split('    z = np.linspace(0, 8, 1601)')[0]
    ns = dict(vars(pc)); ns['np'] = np
    exec(textwrap.dedent(pre), ns)       # noqa: S102 (our own repository code)
    return ns['C_of']


# ------------------------------------------------------------------------------------------------ current defaults (2026-12-17)
def run_tab(z, tab, C, S, z_end=None, d_stack=None):
    """Crossings (outer surface) for an explicit doping table (z below the poly/Si interface, N - N_BULK)."""
    phi = cm.cce('H4', z, S_cm_s=S, T=135.0, C_auger=C, z_end=z_end, table=tab)
    return np.array(cm.crossings(z, phi)) + (d_stack if d_stack is not None else cm.D_STACK_UM)


def main_default(out_name='sens_budget_default.json'):
    """The budget around the CURRENT default: doping = tail/default_profile.default_table (our SIMS + old-CCD EAG tail shape),
    Auger = auger/auger_default.law() (calculated x Lindhard e-h enhancement), target = the Fe-55 depths read directly off the
    spectrum (compare_paula.FE55_OUTER_UM). -> results/sens_budget_default.json"""
    sys.path.insert(0, os.path.join(HERE, 'tail')); sys.path.insert(0, HERE)
    import default_profile as dp
    import auger_default as ad
    import compare_paula as cp
    z = np.linspace(0, 8, 1601)
    S0 = cm.s_ohmic(135.0)
    C0 = ad.law()
    tgt = np.array(cp.FE55_OUTER_UM)
    tab0 = dp.default_table(z_grid=z)

    def default():
        PAR.clear(); PAR.update(PAR0); setup(); pc.set_bgn('rpa'); pc.set_transport('fp', 'fossum')

    rows = []

    def add(group, name, src, c, note=''):
        c = np.where(np.isfinite(c), c, np.nan)
        rows.append(dict(group=group, name=name, source=src, crossings_outer=c.tolist(), shift=(c - base).tolist(),
                         rms_um=float(np.sqrt(np.mean((c - tgt) ** 2))), note=note))

    default()
    base = run_tab(z, tab0, C0, S0)
    rows.append(dict(group='default', name='default', source='-', crossings_outer=base.tolist(), shift=[0, 0, 0],
                     rms_um=float(np.sqrt(np.mean((base - tgt) ** 2)))))
    # doping
    add('doping', 'tail: old-CCD EAG shape instead of our diffusion model', 'M', run_tab(z, dp.default_table(z_grid=z, tail='eag'), C0, S0))
    for Ta in (950, 1000):          # anneal temperatures that also fit our SIMS (default 1050 C, preferred by the EAG benchmark)
        add('doping', f'tail: diffusion at {Ta} C (default {dp.T_C} C)', 'M', run_tab(z, dp.default_table(z_grid=z, T=Ta), C0, S0))
    for sg in (0.0, 0.12):
        add('doping', f'SIMS smoothing {sg:g} um (default 0.06)', 'M', run_tab(z, dp.default_table(z_grid=z, sigma_um=sg), C0, S0))
    d0 = cm.D_STACK_UM
    for d in (1.35, 1.55):
        cm.D_STACK_UM = d
        try:
            add('doping', f'poly/Si interface at {d:.2f} um (default {d0})', 'M', run_tab(z, dp.default_table(z_grid=z), C0, S0, d_stack=d))
        finally:
            cm.D_STACK_UM = d0
    # electron statistics
    lab = dict(Nc_scale=('N_c x {:g} (calculated N_c)', 'C'), Ed_shift=('E_d {:+.3f} eV', 'C'),
               nc_scale=('Mott density x {:g}', 'C'), donors=('donor statistics {}', 'C'))
    for k, vals in (('Nc_scale', (0.9, 1.1)), ('Ed_shift', (-0.005, 0.005)), ('nc_scale', (0.8, 1.25)),
                    ('donors', ('anchored', 'static', 'altermatt'))):
        for v in vals:
            default(); PAR[k] = v; setup(); pc.set_transport('fp', 'fossum')
            add('statistics', lab[k][0].format(v), 'M' if v == 'altermatt' else lab[k][1], run_tab(z, tab0, C0, S0))
    default()
    # Auger
    for f in (0.5, 0.7, 2.0):
        add('auger', f'Auger C x {f:g}', 'C', run_tab(z, tab0, lambda n, f=f: f * C0(n), S0))
    add('auger', 'Auger: measured 300 K x calculated T ratio (before)', 'M', run_tab(z, tab0, ad.law('measured300'), S0))
    add('auger', 'Auger: e-h enhancement with Thomas-Fermi screening', 'C', run_tab(z, tab0, _law_tf(ad), S0))
    add('auger', 'Auger: calculated, no Coulomb enhancement', 'C', run_tab(z, tab0, ad.law('calc'), S0))
    add('auger', 'Auger: constant 2.8e-31 cm^6/s', 'M', run_tab(z, tab0, lambda n: 2.8e-31 + 0 * np.asarray(n, float), S0))
    # SRH
    pc.set_transport('fp', 'off'); add('srh', 'SRH off (intrinsic)', 'M', run_tab(z, tab0, C0, S0)); default()
    # mobility
    for mob in ('fp_015kVcm', 'fp_erginsoy', 'fp_noneutral', 'arora'):
        pc.set_transport(mob, 'fossum'); add('mobility', f'mobility {mob}', 'C' if mob != 'arora' else 'M', run_tab(z, tab0, C0, S0))
    default()
    mob_fp = cm.mobility_p
    for f in (0.77, 1.3):
        cm.mobility_p = lambda N, T=135.0, f=f: f * mob_fp(N, T)
        add('mobility', f'mobility x {f:g}', 'C', run_tab(z, tab0, C0, S0))
    cm.mobility_p = mob_fp
    default()
    # gap narrowing
    for bg in ('rpa_ema', 'rpa_eps', 'rpa_2nd', 'rpa_e_nl', 'jellium'):
        try:
            pc.set_bgn(bg); add('bgn', f'gap narrowing {bg}', 'C', run_tab(z, tab0, C0, S0))
        except Exception as e:      # noqa: BLE001
            print('skip', bg, e)
    # conduction-band shape (Dec 18 night, user: one-sided budget term): DFT valley DOS instead of parabolic valleys, entered as
    # the p0-equivalent table of fe55fold/nonpar_curves.py (results/bgn_rpa_nonpar_eff.json)
    if os.path.exists(os.path.join(HERE, 'results', 'bgn_rpa_nonpar_eff.json')):
        os.environ['BGN_JSON'] = 'bgn_rpa_nonpar_eff.json'
        try:
            pc.set_bgn('rpa'); add('bgn', 'gap narrowing non-parabolic band', 'C', run_tab(z, tab0, C0, S0))
        finally:
            os.environ.pop('BGN_JSON', None)
    default()
    bt = cm.bgn_table
    for f in (0.9, 1.1):
        cm.bgn_table = lambda N, T=135.0, f=f: f * bt(N, T)
        add('bgn', f'gap narrowing x {f:g} (slope)', 'C', run_tab(z, tab0, C0, S0))
    for dm in (-5e-3, 5e-3):
        cm.bgn_table = lambda N, T=135.0, dm=dm: bt(N, T) + dm * (np.asarray(N, float) > 1e17)
        add('bgn', f'gap narrowing {1e3 * dm:+.0f} meV (N > 1e17)', 'C', run_tab(z, tab0, C0, S0))
    cm.bgn_table = bt
    default()
    # contact and depletion edge
    for S in (S0 * 0.5, 1e4):
        add('contact', f'S = {S:.2g} cm/s (default {S0:.2g})', 'M', run_tab(z, tab0, C0, S))
    Nz = cm.doping(z, table=tab0)
    for Nend in (1e14, 1e16):
        add('depletion', f'depletion edge where N < {Nend:.0e} (default 1e15)', 'assumption',
            run_tab(z, tab0, C0, S0, z_end=float(z[np.argmax(Nz < Nend)])))
    default()
    out = dict(note=main_default.__doc__.split('\n')[0], fe55_outer_um=list(tgt), rows=rows)
    json.dump(out, open(os.path.join(HERE, 'results', out_name), 'w'), indent=1, default=float)
    print(f"{'input':62s} {'10/50/90 % (um)':>20s} {'shift (um)':>24s}")
    for r in rows:
        print(f"{r['name']:62s} {'/'.join(f'{x:.2f}' for x in r['crossings_outer']):>20s} "
              f"{'/'.join(f'{x:+.2f}' for x in r['shift']):>24s}")


def _law_tf(ad):
    os.environ['AUGER_SRC'] = 'tf'
    try:
        return ad.law('abs')
    finally:
        os.environ.pop('AUGER_SRC', None)


if __name__ == '__main__':
    main_default() if sys.argv[1:] == ['default'] else main()
