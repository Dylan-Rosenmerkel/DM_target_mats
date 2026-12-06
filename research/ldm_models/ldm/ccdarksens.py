"""(mass, coupling) rate grids in the CCDarkSens contract and the C++ profile-likelihood limit, for any model in this package.

CCDarkSens (DAMIC-M) separates physics from detector + statistics: a model only has to provide dR/dE tables (CSV, events/kg/yr/eV),
one per grid point. The C++ scan then applies the ionization model P(n_e|E), the pattern / n_e response, dark current and the
profile likelihood, interpolating the signal between neighbouring grid points (no scaling law assumed).

Every model here is linear in one coupling (sigma_e-bar, f * sigma_e-bar, sigma_n, ...) once the other parameters (mediator mass,
mass splitting delta, ...) are fixed, so the rate is computed once per mass at a reference coupling and written at every grid
coupling. The scan uses the generic pass-through model type of patch 0002 (model.type = "millicharge": DMElectronModel that
loads full physical spectra; the name is historical), with the coupling on the grid axis "sigma_e_cm2". The coupling the limit
is quoted in is whatever the files were written in; ldm.<model> modules convert it to model parameters afterwards.
"""
import copy
import json
import os
import subprocess
import sys

import numpy as np

from .core import REPO, dmt_expand

sys.path.insert(0, os.path.join(REPO, 'integrations', 'ccdarksens'))
from run_cpp_trial import resolve, threshold_table, DE_EV, CCD, ROOTPY, CFG   # noqa: E402

TEMPLATE = 'dRdE_{material}_{mediator}_m{mchi_MeV}_s{sigma_e_cm2}.csv'
SI_CARD = os.path.join(REPO, 'integrations', 'ccdarksens', 'materials', 'Si_dmchain.json')
ANALYSES = {'pattern_lowdc': 'scan_SrCd2Sb2_heavy_projection_1kgyear.json',     # 1 kg-yr pattern projection, low dark current
            'ne20_dc1e3': 'scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json'}             # n_e = 1-20, 1e-3 e-/pix/day, 1 kg-yr


def write_rate_grid(spec_fn, material, model_tag, masses_MeV, couplings, out_dir, coupling_ref=1.0, scale=lambda g: g,
                    gap_eV=1.12, sfmt='.3e', note=''):
    """spec_fn(m_MeV) -> (E [eV], dR/dE at coupling_ref). The file at coupling g holds dR/dE * scale(g)/scale(coupling_ref)."""
    os.makedirs(out_dir, exist_ok=True)
    info = {}
    for m in masses_MeV:
        E, R = spec_fn(m)
        info[f'{m:.6f}'] = dict(n_E=int(len(E)), R_tot_ref=float(np.trapezoid(R, E)) if len(E) > 1 else 0.0)
        Ef = np.concatenate([[0.0, max(gap_eV - 1e-6, 0.0)], E]) if len(E) else np.array([0.0, 1.0])
        for g in couplings:
            fac = scale(g) / scale(coupling_ref)
            Rf = np.concatenate([[0.0, 0.0], R * fac]) if len(E) else np.zeros(2)
            fn = os.path.join(out_dir, TEMPLATE.format(material=material, mediator=model_tag, mchi_MeV=f'{m:.6f}',
                                                       sigma_e_cm2=format(g, sfmt)))
            with open(fn, 'w') as fh:
                fh.write(f'# Differential Rates (research/ldm_models: {model_tag}; {note})\n')
                fh.write(f'# mX (MeV) = {m}, coupling = {g:{sfmt}}\n# Output units: dR/dE in events / kg / year / eV\nE,dRdE\n')
                for e, r in zip(Ef, Rf):
                    fh.write(f'{e:.8g},{r:.10g}\n')
    return info


def scan(card, label, model_tag, masses_MeV, couplings, rates_dir, workdir, analysis='pattern_lowdc', variant=None, sfmt='.3e',
         Emax_eV=50.0, ccd=None, rootpy=None):
    """C++ profile-likelihood scan over (m, coupling) on the rate grid in rates_dir -> coupling_UL(m) (90% CL)."""
    CCD_ = dmt_expand(ccd or CCD)
    ROOTPY_ = dmt_expand(rootpy or ROOTPY)
    exe = os.path.join(CCD_, 'build', 'ccdarksens_scan_generic')
    os.makedirs(workdir, exist_ok=True)
    s = json.load(open(os.path.join(CFG, ANALYSES.get(analysis, analysis))))
    s['material_card'] = os.path.abspath(card)
    if variant:
        s['ionization_variant'] = variant
    s['model'].update(type='millicharge', mediator=model_tag, rates_dir=os.path.abspath(rates_dir), filename_template=TEMPLATE,
                      Emin_eV=0.0, Emax_eV=Emax_eV, nbins=int(round(Emax_eV / DE_EV)),
                      grid={'mchi_MeV': {'values': [round(float(m), 6) for m in masses_MeV]},
                            'sigma_e_cm2': {'values': [float(format(g, sfmt)) for g in couplings]},
                            'format': {'mchi': '.6f', 'sigma': sfmt}})
    s['backgrounds'].setdefault('flat_background', {})['Emin_eV'] = 0.0
    s['run'].update(label=f'ldm_{label}', outdir=os.path.join(workdir, 'out'))
    s, _ = resolve(s, CFG, CCD_)
    for blk, key in (('response', 'efficiency_mc'), ('backgrounds', None)):
        d = s[blk][key] if key else s[blk]
        for k in ('efficiency_csv', 'background_efficiency_csv'):
            if k in d and not os.path.isabs(d[k]):
                cand = os.path.join(CCD_, 'data', os.path.basename(d[k]))
                if os.path.exists(cand):
                    d[k] = cand
    ci = s['response'].get('charge_ionization', {})
    if ci.get('table_csv') and ci.get('band_gap_eV'):
        ci['table_csv'] = threshold_table(ci['table_csv'], os.path.join(workdir, 'ionization_threshold.csv'), float(ci['band_gap_eV']))
    sp = os.path.join(workdir, 'scan.json')
    json.dump(s, open(sp, 'w'), indent=1)
    r = subprocess.run([exe, sp], cwd=os.path.join(CCD_, 'build'), capture_output=True, text=True)
    open(os.path.join(workdir, 'scan.log'), 'w').write(r.stdout + r.stderr)
    if r.returncode:
        raise RuntimeError(f'{label}: scan failed (rc {r.returncode}); see {workdir}/scan.log')
    roots = [os.path.join(dp, f) for dp, _, fs in os.walk(os.path.join(workdir, 'out')) for f in fs if f.endswith('.root')]
    code = ("import ROOT, json, sys\nf = ROOT.TFile.Open(sys.argv[1]); g = f.Get('upper_limit_sigma_e_mchi_graph')\n"
            "print(json.dumps({'mchi_MeV': [g.GetPointX(i) for i in range(g.GetN())], 'UL': [g.GetPointY(i) for i in range(g.GetN())]}))")
    for rf in sorted(roots, key=os.path.getmtime, reverse=True):
        p = subprocess.run([ROOTPY_, '-c', code, rf], capture_output=True, text=True)
        if p.returncode == 0 and p.stdout.strip():
            out = json.loads(p.stdout.strip().splitlines()[-1])
            out['root_file'] = rf
            json.dump(out, open(os.path.join(workdir, 'result.json'), 'w'), indent=1)
            return out
    raise RuntimeError(f'{label}: no ROOT result in {workdir}/out')
