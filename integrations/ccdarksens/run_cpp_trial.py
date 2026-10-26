"""Trial I5: first full CCDarkSens C++ scans for a DFT material, Si and SrCd2Sb2 through the same path.

For each material card: generate config (template elf_generate_SrCd2Sb2_heavy.json with a scan-sized grid) -> resolve_config ->
CCDarkSens's grid generator (patch 0001 + elf package) -> scan config (template scan_SrCd2Sb2_heavy_projection_1kgyear.json, the
CCDarkSens 1 kg-yr pattern projection) -> resolve_config -> ccdarksens_scan_generic -> sigma_UL(m_chi) read back with PyROOT.
Needs a CCDarkSens checkout built with ROOT at CCD (patched, elf package copied) and the ROOT env python at ROOTPY.
Output: data/benchmarks/integration/cpp_scan_<label>.json (+ .root kept under ~/work/ccd_trial)
"""
import copy, json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
from resolve_config import resolve  # noqa: E402

CCD = os.environ.get('CCD', os.path.expanduser('~/work/ccd_build/src'))
ROOTPY = os.environ.get('ROOTPY', os.path.expanduser('~/opt/mamba/root/envs/ccd/bin/python'))
WORK = os.path.expanduser('~/work/ccd_trial')
GRID = {'mchi_MeV': {'logspace': {'start': 0.5, 'stop': 1000.0, 'num': 30, 'endpoint': True}},
        'sigma_e_cm2': {'logspace': {'start_exp': -46, 'stop_exp': -26, 'num': 81, 'endpoint': True}},
        'format': {'mchi': '.6f', 'sigma': '.1e'}}
CFG = os.path.join(HERE, 'configs')


def run(card, label, mediator='heavy', scan_template='scan_SrCd2Sb2_heavy_projection_1kgyear.json'):
    w = os.path.join(WORK, label); os.makedirs(w, exist_ok=True)
    rates = os.path.join(w, 'rates')
    g = json.load(open(os.path.join(CFG, 'elf_generate_SrCd2Sb2_heavy.json')))
    g.update(material_card=os.path.relpath(card, CFG), mediator=mediator, rates_dir=rates, grid=copy.deepcopy(GRID))
    g['options'].update(skip_existing=True, overwrite=False, parallel=1)
    g, _ = resolve(g, CFG, CCD)
    json.dump(g, open(os.path.join(w, 'generate.json'), 'w'), indent=1)
    env = dict(os.environ, PYTHONPATH=os.path.join(CCD, 'python') + os.pathsep + os.path.join(ROOT, 'src'))
    subprocess.run([sys.executable, 'utils/qedark_generate_grid.py', os.path.join(w, 'generate.json')], cwd=CCD, env=env, check=True,
                   stdout=subprocess.DEVNULL)
    s = json.load(open(os.path.join(CFG, scan_template)))
    s['material_card'] = os.path.relpath(card, CFG)
    s['model'].update(rates_dir=rates, mediator=mediator, grid=copy.deepcopy(GRID), Emin_eV=0.0, Emax_eV=50.0)
    s['backgrounds'].setdefault('flat_background', {})['Emin_eV'] = 0.0
    s['run'].update(label=f'cpp_trial_{label}', outdir=os.path.join(w, 'out'))
    s, log = resolve(s, CFG, CCD)
    for blk, key in (('response', 'efficiency_mc'), ('backgrounds', None)):        # CCDarkSens data paths -> absolute in the checkout
        d = s[blk][key] if key else s[blk]
        for k in ('efficiency_csv', 'background_efficiency_csv'):
            if k in d and not os.path.isabs(d[k]):
                cand = os.path.join(CCD, 'data', os.path.basename(d[k]))
                if os.path.exists(cand):
                    d[k] = cand
    sp = os.path.join(w, 'scan.json'); json.dump(s, open(sp, 'w'), indent=1)
    r = subprocess.run([os.path.join(CCD, 'build', 'ccdarksens_scan_generic'), sp], cwd=os.path.join(CCD, 'build'),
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
        p = subprocess.run([ROOTPY, '-c', code, rf], capture_output=True, text=True)
        if p.returncode == 0 and p.stdout.strip():
            out = json.loads(p.stdout.strip().splitlines()[-1]); out['root_file'] = rf
            break
    res = dict(label=label, card=os.path.relpath(card, ROOT), mediator=mediator, resolved=log, result=out)
    json.dump(res, open(os.path.join(ROOT, 'data', 'benchmarks', 'integration', f'cpp_scan_{label}.json'), 'w'), indent=1)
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
