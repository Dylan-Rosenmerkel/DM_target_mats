"""Trial I5: first full CCDarkSens C++ scans for a DFT material, Si and SrCd2Sb2 through the same path.

For each material card: generate config (template elf_generate_SrCd2Sb2_heavy.json with a scan-sized grid) -> resolve_config ->
CCDarkSens's grid generator (patch 0001 + elf package) -> scan config (template scan_SrCd2Sb2_heavy_projection_1kgyear.json, the
CCDarkSens 1 kg-yr pattern projection) -> resolve_config -> ccdarksens_scan_generic -> sigma_UL(m_chi) read back with PyROOT.
Needs a CCDarkSens checkout built with ROOT at CCD (patched, elf package copied) and the ROOT env python at ROOTPY.
Output: data/benchmarks/integration/cpp_scan_<label>.json (+ .root kept under ~/work/ccd_trial)
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand
import copy, json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
from resolve_config import resolve  # noqa: E402

CCD = os.environ.get('CCD', dmt_expand('~/work/ccd_build/src'))
ROOTPY = os.environ.get('ROOTPY', dmt_expand('~/opt/mamba/root/envs/ccd/bin/python'))
WORK = dmt_expand('~/work/ccd_trial')
GRID = {'mchi_MeV': {'logspace': {'start': 0.1, 'stop': 1000.0, 'num': 41, 'endpoint': True}},
        'sigma_e_cm2': {'logspace': {'start_exp': -46, 'stop_exp': -26, 'num': 81, 'endpoint': True}},
        'format': {'mchi': '.6f', 'sigma': '.1e'}}
CFG = os.path.join(HERE, 'configs')
DE_EV = 0.01          # energy resolution of the rate files and of the C++ spectrum histogram. CCDarkSens samples dR/dE at bin centres
                      # and treats a centre above the file's last energy as zero; with its default 0.25 eV bins (200 over 0-50 eV) a
                      # spectrum narrower than a bin (light DM in a small-gap target: Eg..mv^2/2) vanished entirely.


def threshold_table(src, dst, Eg):
    """Copy a P(n_e|E) table, adding explicit rows just below and at the gap. Between Eg and 2 Eg exactly one pair is possible, so
    P(1|E) = 1 there; CCDarkSens interpolates linearly between table nodes, and with nodes every 0.05 eV the first node above Eg
    sat up to 0.05 eV above the gap, cutting P(1|E) to a ramp (the whole 1e- signal of the lightest masses)."""
    rows = [list(map(float, l.split(','))) for l in open(src) if l.strip() and not l.startswith('#')]
    k = max(len(r) for r in rows) - 1
    rows = [r + [0.0] * (k + 1 - len(r)) for r in rows]
    keep = [r for r in rows if r[0] < Eg - 1e-6 or r[0] >= Eg + 1e-6]
    at = [Eg] + [1.0] + [0.0] * (k - 1)
    below = [Eg - 1e-4] + [0.0] * k
    out = sorted([r for r in keep if not (Eg - 1e-4 <= r[0] < Eg)] + [below, at], key=lambda r: r[0])
    out = [r if not (Eg <= r[0] < 2 * Eg) else [r[0], 1.0] + [0.0] * (k - 1) for r in out]
    with open(dst, 'w') as f:
        for r in out:
            f.write(','.join([f'{r[0]:.6f}'] + [f'{v:.6g}' for v in r[1:]]) + '\n')
    return dst


# Normalization of backgrounds.ne_templates (e.g. backside PCC) in the likelihood, CCDarkSens patch 0008: 'fixed' (default since
# 2026-11-30: predicted normalization, scale nuisance on the dark current only), 'free' (own unconstrained normalization) or 'shared'
# (before 2026-11-30: one scale on dark current + templates, which can make the limit STRONGER at low mass). Scripts append tn_tag()
# to the labels of template scans so that the modes do not overwrite each other.
TEMPLATE_NUISANCE = os.environ.get('TEMPLATE_NUISANCE', 'fixed')


def tn_tag():
    return '' if TEMPLATE_NUISANCE == 'shared' else f'_tn{TEMPLATE_NUISANCE}'


def run(card, label, mediator='heavy', scan_template='scan_SrCd2Sb2_heavy_projection_1kgyear.json', workdir=None, out_json=None,
        grid=None, ccd=None, rootpy=None, variant=None, transport=None):
    """Card -> CCDarkSens rate grid (elf backend) -> C++ profile-likelihood scan -> sigma_UL(m_chi). workdir: scratch for rates and
    ROOT output (default ~/work/ccd_trial/<label>); out_json: result file (default data/benchmarks/integration/cpp_scan_<label>.json);
    grid: mass/sigma grid (default GRID); ccd/rootpy: CCDarkSens checkout and ROOT python (default CCD/ROOTPY); variant: ionization
    variant of the card (default: the card's default); transport: a dmtargets.transport ccdarksens_block ({thickness_mm, diffusion:
    {..., collection_length_um}}) merged into the scan config (charge loss in the drift, patch 0003)."""
    CCD_ = dmt_expand(ccd or CCD); ROOTPY_ = dmt_expand(rootpy or ROOTPY)
    w = workdir or os.path.join(WORK, label); os.makedirs(w, exist_ok=True)
    rates = os.path.join(w, f'rates_dE{DE_EV:g}')
    g = json.load(open(os.path.join(CFG, 'elf_generate_SrCd2Sb2_heavy.json')))
    g.update(material_card=os.path.abspath(card), mediator=mediator, rates_dir=rates, grid=copy.deepcopy(grid or GRID))
    g['options'].update(skip_existing=True, overwrite=False, parallel=1)
    g.setdefault('detector', {})['binsize_eV'] = DE_EV
    if variant:
        g['ionization_variant'] = variant
    g, _ = resolve(g, CFG, CCD_)
    json.dump(g, open(os.path.join(w, 'generate.json'), 'w'), indent=1)
    env = dict(os.environ, PYTHONPATH=os.path.join(CCD_, 'python') + os.pathsep + os.path.join(ROOT, 'src'))
    subprocess.run([sys.executable, 'utils/qedark_generate_grid.py', os.path.join(w, 'generate.json')], cwd=CCD_, env=env, check=True,
                   stdout=subprocess.DEVNULL)
    s = json.load(open(os.path.join(CFG, scan_template)))
    s['material_card'] = os.path.abspath(card)
    if variant:
        s['ionization_variant'] = variant
    s['model'].update(rates_dir=rates, mediator=mediator, grid=copy.deepcopy(grid or GRID), Emin_eV=0.0, Emax_eV=50.0,
                      nbins=int(round(50.0 / DE_EV)))
    s['backgrounds'].setdefault('flat_background', {})['Emin_eV'] = 0.0
    s['run'].update(label=f'cpp_trial_{label}', outdir=os.path.join(w, 'out'))
    if s.get('backgrounds', {}).get('ne_templates'):
        s['run'].setdefault('template_nuisance', TEMPLATE_NUISANCE)
    s, log = resolve(s, CFG, CCD_)
    if transport:
        s['response'].setdefault('efficiency_mc', {}).setdefault('diffusion', {}).update(transport.get('diffusion', {}))
    for blk, key in (('response', 'efficiency_mc'), ('backgrounds', None)):        # CCDarkSens data paths -> absolute in the checkout
        d = s[blk][key] if key else s[blk]
        for k in ('efficiency_csv', 'background_efficiency_csv'):
            if k in d and not os.path.isabs(d[k]):
                cand = os.path.join(CCD_, 'data', os.path.basename(d[k]))
                if os.path.exists(cand):
                    d[k] = cand
    ci = s['response'].get('charge_ionization', {})
    if ci.get('table_csv') and ci.get('band_gap_eV'):
        ci['table_csv'] = threshold_table(ci['table_csv'], os.path.join(w, 'ionization_threshold.csv'), float(ci['band_gap_eV']))
    # material-dependent transport (patch 0003): charge loss in the drift. The pattern analysis reads a precomputed Si pattern
    # efficiency (efficiency_csv), so the per-carrier loss in the C++ cloud MC never runs there; apply it to P(n_e|E) instead.
    dif = (s['response'].get('efficiency_mc') or {}).get('diffusion') or {}
    Lc = float(dif.get('collection_length_um', 0.0) or 0.0)
    Wp, Dp = float(dif.get('pcc_w_um', 0.0) or 0.0), float(dif.get('pcc_dead_um', 0.0) or 0.0)   # backside PCC ramp / dead layer
    if (Lc > 0 or Wp > 0 or Dp > 0) and ci.get('table_csv'):
        sys.path.insert(0, os.path.join(ROOT, 'src'))
        from dmtargets.transport import depth_survival, thin_ionization_table
        th = float(dif.get('thickness_um') or float(s.get('detector', {}).get('thickness_mm', 0.67)) * 1000.0)
        pz = depth_survival(float(dif.get('A_um2', 803.25)), float(dif.get('b_umInv', 6.5e-4)), th, Lc, pcc_w_um=Wp, pcc_dead_um=Dp)
        rows = [list(map(float, l.split(','))) for l in open(ci['table_csv']) if l.strip() and not l.startswith('#')]
        dst = os.path.join(w, f'ionization_collected_L{Lc:g}um_pcc{Wp:g}.csv')
        json.dump(dict(collection_length_um=Lc, pcc_w_um=Wp, pcc_dead_um=Dp, thickness_um=th, mean_survival=float(pz.mean())), open(dst + '.json', 'w'))
        with open(dst, 'w') as f:
            for r in thin_ionization_table(rows, pz):
                f.write(','.join(f'{x:.8g}' for x in r) + '\n')
        ci['table_csv'] = dst
    sp = os.path.join(w, 'scan.json'); json.dump(s, open(sp, 'w'), indent=1)
    r = subprocess.run([os.path.join(CCD_, 'build', 'ccdarksens_scan_generic'), sp], cwd=os.path.join(CCD_, 'build'),
                       capture_output=True, text=True)
    open(os.path.join(w, 'scan.log'), 'w').write(r.stdout + r.stderr)
    if r.returncode:
        raise RuntimeError(f'{label}: scan failed (rc {r.returncode}); see {w}/scan.log')
    roots = [os.path.join(dp, f) for dp, _, fs in os.walk(os.path.join(w, 'out')) for f in fs if f.endswith('.root')]
    code = ("import ROOT, json, sys\nf = ROOT.TFile.Open(sys.argv[1]); g = f.Get('upper_limit_sigma_e_mchi_graph')\n"
            "e = f.Get('exposure_kg_year')\n"
            "print(json.dumps({'mchi_MeV': [g.GetPointX(i) for i in range(g.GetN())], 'sigma_UL_cm2': [g.GetPointY(i) for i in range(g.GetN())],"
            " 'exposure_kg_year': e.GetVal() if e else None}))")
    out = None
    for rf in roots:
        p = subprocess.run([ROOTPY_, '-c', code, rf], capture_output=True, text=True)
        if p.returncode == 0 and p.stdout.strip():
            out = json.loads(p.stdout.strip().splitlines()[-1]); out['root_file'] = rf
            break
    res = dict(label=label, card=os.path.relpath(os.path.abspath(card), ROOT), variant=variant, mediator=mediator, resolved=log, result=out)
    json.dump(res, open(out_json or os.path.join(ROOT, 'data', 'benchmarks', 'integration', f'cpp_scan_{label}.json'), 'w'), indent=1)
    return res


if __name__ == '__main__':
    tag = sys.argv[1] if len(sys.argv) > 1 else ''
    meds = sys.argv[2].split(',') if len(sys.argv) > 2 else ['heavy']
    tmpl = sys.argv[3] if len(sys.argv) > 3 else 'scan_SrCd2Sb2_heavy_projection_1kgyear.json'
    for med in meds:
        for card, mat in [(os.path.join(HERE, 'materials', 'Si_dmchain.json'), 'Si'), (os.path.join(HERE, 'materials', 'SrCd2Sb2.json'), 'SrCd2Sb2')]:
            label = f'{mat}_{med}{tag}'
            r = run(card, label, med, tmpl)
            print(label, json.dumps(r['result'])[:300], flush=True)
