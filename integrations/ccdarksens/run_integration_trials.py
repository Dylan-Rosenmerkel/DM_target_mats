"""First validation trials of the CCDarkSens integration plan (report latex/ccdarksens_integration_plan.tex, Sec. "First trials").

I1 regression: every JSON config shipped with CCDarkSens passes through resolve_config unchanged (none carries a material card).
I2 resolution: the SrCd2Sb2 generate and scan templates resolve; the resolved scan config passes check_material C4; a conflicting value
   is refused.
I3 end to end through CCDarkSens's own grid generator: a fresh copy of the CCDarkSens checkout + patch 0001 + the elf package, run on
   the resolved generate config; the CSVs are compared with the ones dmchain wrote.
I4 round trip into the existing qcdark2 path: SrCd2Sb2 package -> to_qcdark2 -> QCDark2 get_dR_dE (RPA) vs the elf backend.
Needs: CCDARKSENS_ROOT (default $CCD, the patched CCDarkSens build tree), the dmchain SrCd2Sb2 rates (DMCHAIN_RATES), qcdark2 installed.
Output: data/benchmarks/integration/trials.json
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand
import glob
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [HERE, os.path.join(ROOT, 'src'), os.path.join(HERE, 'python')]
from resolve_config import resolve  # noqa: E402
import check_material  # noqa: E402

CCD = dmt_expand(os.environ.get('CCDARKSENS_ROOT') or os.environ.get('CCD', '~/work/ccd_build/src'))
RATES = os.environ.get('DMCHAIN_RATES', dmt_expand('~/work/dmchain/SrCd2Sb2/tb09_k664_r2z/ccdarksens/rates'))
CFG = os.path.join(HERE, 'configs')
out = {}

# I1
files = sorted(glob.glob(os.path.join(CCD, 'configs', '**', '*.json'), recursive=True))
changed = []
for f in files:
    try:
        c = json.load(open(f))
    except Exception:
        continue
    if isinstance(c, dict) and resolve(c, os.path.dirname(f))[0] != c:
        changed.append(os.path.relpath(f, CCD))
out['I1_regression'] = dict(n_configs=len(files), n_changed=len(changed), changed=changed)

# I2
tmp = tempfile.mkdtemp()
gen, glog = resolve(json.load(open(os.path.join(CFG, 'elf_generate_SrCd2Sb2_heavy.json'))), CFG)
scan, slog = resolve(json.load(open(os.path.join(CFG, 'scan_SrCd2Sb2_heavy_projection_1kgyear.json'))), CFG)
json.dump(scan, open(os.path.join(tmp, 'scan.json'), 'w'))
_, chk = check_material.run(os.path.join(HERE, 'materials', 'SrCd2Sb2.json'), config=os.path.join(tmp, 'scan.json'))
bad = json.load(open(os.path.join(CFG, 'scan_SrCd2Sb2_heavy_projection_1kgyear.json')))
bad['detector']['density_g_cm3'] = 2.329                                # a Si value left behind by copy-paste
try:
    resolve(bad, CFG)
    refused = None
except ValueError as e:
    refused = str(e)
out['I2_resolution'] = dict(generate_keys=glog, scan_keys=slog, c4=[r for r in chk if r['check'].startswith('C4')],
                            all_pass=all(r['ok'] for r in chk), conflict_refused=refused)

# I3
work = os.path.join(tmp, 'ccdarksens')
shutil.copytree(CCD, work, ignore=shutil.ignore_patterns('.git', 'outputs', 'build*'))
pat = subprocess.run(['patch', '-p1', '-i', os.path.join(HERE, 'patches', '0001-grid-generator-elf-backend.patch')], cwd=work,
                     capture_output=True, text=True)
shutil.copytree(os.path.join(HERE, 'python', 'ccdarkphys', 'elf'), os.path.join(work, 'python', 'ccdarkphys', 'elf'), dirs_exist_ok=True)
json.dump(gen, open(os.path.join(work, 'gen.json'), 'w'))
env = dict(os.environ, PYTHONPATH=os.path.join(work, 'python') + os.pathsep + os.path.join(ROOT, 'src'))
run = subprocess.run([sys.executable, 'utils/qedark_generate_grid.py', 'gen.json'], cwd=work, capture_output=True, text=True, env=env)
cmp = {}
for f in sorted(glob.glob(os.path.join(work, 'data', 'elf_rates', 'SrCd2Sb2', 'heavy', '*.csv'))):
    a = np.genfromtxt(f, delimiter=',', comments='#'); a = a[~np.isnan(a).any(axis=1)]
    b = np.genfromtxt(os.path.join(RATES, 'heavy', os.path.basename(f)), delimiter=',', comments='#'); b = b[~np.isnan(b).any(axis=1)]
    n = min(len(a), len(b))
    cmp[os.path.basename(f)] = dict(n_rows=[len(a), len(b)], E_equal=bool(np.allclose(a[:n, 0], b[:n, 0])),
                                    max_rel=float(np.max((np.abs(a[:n, 1] - b[:n, 1]) / np.abs(b[:n, 1]))[np.abs(b[:n, 1]) > 1e-6 * np.abs(b[:, 1]).max()])),
                                    total_ratio=float(np.trapezoid(a[:, 1], a[:, 0]) / np.trapezoid(b[:, 1], b[:, 0])))
out['I3_end_to_end'] = dict(patch_ok=pat.returncode == 0, patch_out=pat.stdout.strip().splitlines(), generator_rc=run.returncode,
                            generator_tail=(run.stdout + run.stderr).strip().splitlines()[-3:], compare=cmp)

# I4
from dmtargets.material_response import MaterialResponse, to_qcdark2  # noqa: E402
from ccdarkphys.elf.entry import compute_dRdE  # noqa: E402
import qcdark2.dark_matter_rates as dm  # noqa: E402
card = json.load(open(os.path.join(HERE, 'materials', 'SrCd2Sb2.json')))
mrp_path = os.path.normpath(os.path.join(HERE, 'materials', card['response']['elf_h5']))
mrp = MaterialResponse.load(mrp_path)
q2 = to_qcdark2(mrp, os.path.join(tmp, 'SrCd2Sb2_qcdark2.h5'))
eps = dm.load_epsilon(q2)
astro = dict(dm.default_astro); astro.update(v0=238.0, vEarth=253.7, vEscape=544.0, rhoX=0.3e9, sigma_e=1.0)
halo = dict(v0_kms=238.0, vE_kms=253.7, vesc_kms=544.0)
rt = {}
for med in ('heavy', 'light'):
    for m in (1e6, 10e6, 100e6):
        R1, E1 = dm.get_dR_dE(eps, m, med, astro, screening='RPA')
        sel = E1 >= mrp.E_gap_eV
        a = compute_dRdE('SrCd2Sb2', med, m, 1.0, halo, binsize_eV=0.05, elf_h5=mrp_path)
        rt[f'{med}|{m / 1e6:g}'] = float(np.trapezoid(a['dRdE_kg_year_eV'], a['E_eV']) / np.trapezoid(R1[sel], E1[sel]))
out['I4_round_trip_elf_over_qcdark2'] = dict(ratios=rt, eps_stored=mrp.eps_re is not None)

os.makedirs(os.path.join(ROOT, 'data', 'benchmarks', 'integration'), exist_ok=True)
json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'integration', 'trials.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
