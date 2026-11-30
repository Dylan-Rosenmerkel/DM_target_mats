"""(m, Q) rate grids in the CCDarkSens contract and the C++ profile-likelihood limit for halo MCPs.

Rates are computed per mass once at Q = 1, f = 1 (mcp.rates.dRdomega, exact Q^2 scaling), then written for every grid charge with
the abundance fraction f(Q, m) of the chosen mode, so each file is the full physical spectrum at that (m, Q): the C++ scan
interpolates the signal between grid points and never assumes a scaling law (fixed f: rate ~ Q^2; freeze-in background: ~ Q^4).
The scan uses model.type = 'millicharge' with grid axes {mchi_MeV, Q} (patch ccdarksens_plugin/0002-millicharge-model.patch).
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand
import copy, json, os, subprocess, sys

import numpy as np

from .rates import dRdomega, energy_grid
from .abundance import abundance_fraction, Q_relic

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(REPO, 'integrations', 'ccdarksens'))
from run_cpp_trial import resolve, threshold_table, DE_EV, CCD, ROOTPY, CFG   # noqa: E402

TEMPLATE = 'dRdE_{material}_{mediator}_m{mchi_MeV}_s{sigma_e_cm2}.csv'      # the coupling slot carries Q


def write_rate_grid(resp, material, masses_MeV, Qs, out_dir, mode='all_dm', f_fixed=1.0, dE=DE_EV, Emax=50.0, qfmt='.3e', halo=None):
    """Write dR/dE CSVs for every (m, Q). Returns a summary (Q_relic per mass for the freeze-in mode)."""
    os.makedirs(out_dir, exist_ok=True)
    info = {}
    for m in masses_MeV:
        E = energy_grid(resp, m * 1e6, dE, Emax, halo)
        R1 = dRdomega(resp, E, m * 1e6, 1.0, 1.0, halo) if len(E) else np.zeros(0)
        qr = Q_relic(m * 1e6) if mode == 'freeze_in' else None
        f = abundance_fraction(np.asarray(Qs), m * 1e6, mode, f_fixed, qr)
        info[f'{m:.6f}'] = dict(Q_relic=qr, n_E=len(E))
        Eg = resp['E_gap_eV']
        Ef = np.concatenate([[0.0, max(Eg - 1e-6, 0.0)], E]) if len(E) else np.array([0.0, 1.0])
        for Q, fq in zip(Qs, f):
            Rf = np.concatenate([[0.0, 0.0], R1 * Q * Q * fq]) if len(E) else np.zeros(2)
            fn = os.path.join(out_dir, TEMPLATE.format(material=material, mediator='millicharge', mchi_MeV=f'{m:.6f}', sigma_e_cm2=format(Q, qfmt)))
            with open(fn, 'w') as fh:
                fh.write(f"# Differential Rates (mcp halo millicharge; {resp['response']} response {os.path.basename(resp['path'])})\n")
                fh.write(f"# mX (MeV) = {m}, Q = {Q:{qfmt}}, abundance mode = {mode}, f = {fq:.4e}\n# Output units: dR/dE in events / kg / year / eV\nE,dRdE\n")
                for e, r in zip(Ef, Rf):
                    fh.write(f'{e:.8g},{r:.10g}\n')
    return info


def scan(card, label, masses_MeV, Qs, rates_dir, workdir, template='scan_SrCd2Sb2_heavy_projection_1kgyear.json', variant=None,
         qfmt='.3e', ccd=None, rootpy=None):
    """C++ profile-likelihood scan over (m, Q) on the rate grid in rates_dir -> Q_UL(m)."""
    CCD_ = dmt_expand(ccd or CCD); ROOTPY_ = dmt_expand(rootpy or ROOTPY)
    exe = os.path.join(CCD_, 'build', 'ccdarksens_scan_generic')
    os.makedirs(workdir, exist_ok=True)
    s = json.load(open(os.path.join(CFG, template)))
    s['material_card'] = os.path.abspath(card)
    if variant:
        s['ionization_variant'] = variant
    s['model'].update(type='millicharge', mediator='millicharge', rates_dir=os.path.abspath(rates_dir), filename_template=TEMPLATE,
                      Emin_eV=0.0, Emax_eV=50.0, nbins=int(round(50.0 / DE_EV)),
                      grid={'mchi_MeV': {'values': [round(float(m), 6) for m in masses_MeV]}, 'Q': {'values': [float(format(q, qfmt)) for q in Qs]},
                            'format': {'mchi': '.6f', 'sigma': qfmt}})
    s['backgrounds'].setdefault('flat_background', {})['Emin_eV'] = 0.0
    s['run'].update(label=f'mcp_{label}', outdir=os.path.join(workdir, 'out'))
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
    sp = os.path.join(workdir, 'scan.json'); json.dump(s, open(sp, 'w'), indent=1)
    r = subprocess.run([exe, sp], cwd=os.path.join(CCD_, 'build'), capture_output=True, text=True)
    open(os.path.join(workdir, 'scan.log'), 'w').write(r.stdout + r.stderr)
    if r.returncode:
        raise RuntimeError(f'{label}: scan failed (rc {r.returncode}); see {workdir}/scan.log')
    roots = [os.path.join(dp, f) for dp, _, fs in os.walk(os.path.join(workdir, 'out')) for f in fs if f.endswith('.root')]
    code = ("import ROOT, json, sys\nf = ROOT.TFile.Open(sys.argv[1]); g = f.Get('upper_limit_sigma_e_mchi_graph')\n"
            "print(json.dumps({'mchi_MeV': [g.GetPointX(i) for i in range(g.GetN())], 'Q_UL': [g.GetPointY(i) for i in range(g.GetN())]}))")
    for rf in roots:
        p = subprocess.run([ROOTPY_, '-c', code, rf], capture_output=True, text=True)
        if p.returncode == 0 and p.stdout.strip():
            out = json.loads(p.stdout.strip().splitlines()[-1]); out['root_file'] = rf
            json.dump(out, open(os.path.join(workdir, 'result.json'), 'w'), indent=1)
            return out
    raise RuntimeError(f'{label}: no ROOT result in {workdir}/out')
