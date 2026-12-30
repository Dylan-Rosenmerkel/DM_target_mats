#!/bin/bash
# End-to-end checks of an installation (INSTALL.md). Writes only under $DMT_WORK/smoke, never into the repository's data/.
#   bash scripts/smoke_test.sh [core] [pcc] [ccdarksens] [dft] [gw]      (default: core pcc; "all" = everything)
#   core       : paths + unit tests (python -m pytest src/tests)                                        ~1 min
#   pcc        : 210Pb track MC + 210Bi MC on a 1.5 um dead stack (H4 profiles, 2000 decays)            ~1 min
#   ccdarksens : Si rates (ELF backend) -> C++ profile-likelihood scan at 1/10/100 MeV, without and with the PCC template from
#                "pcc"; compared with the committed reference limits                                     ~5-15 min
#   dft        : QE pw.x scf of alpha-Sn (2 MPI ranks) and a GPAW PBE Si gap                                   ~2 min
#   gw         : Yambo and p2y start; GPAW-ScaLAPACK imports with BLACS                                  seconds
set -uo pipefail
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/scripts/env.sh"
R=$DMT_REPO; W=$DMT_WORK/smoke; mkdir -p "$W"; cd "$R"
PY=${PYTHON:-python3}
want=("$@"); [ ${#want[@]} -eq 0 ] && want=(core pcc); [ "${want[0]}" = all ] && want=(core pcc ccdarksens dft gw)
pass=(); fail=()
ok(){ pass+=("$1"); echo "  PASS $1"; }; bad(){ fail+=("$1"); echo "  FAIL $1 ($2)"; }
has(){ for w in "${want[@]}"; do [ "$w" = "$1" ] && return 0; done; return 1; }

if has core; then
  echo "== core"
  $PY -m dmtargets.paths
  $PY -m pytest -q src/tests > "$W/pytest.log" 2>&1 && ok "unit tests ($(tail -n1 "$W/pytest.log"))" || bad "unit tests" "see $W/pytest.log"
fi

if has pcc || has ccdarksens; then
  echo "== pcc (210Pb tracks + 210Bi, outer oxide, 1.5 um dead stack)"
  export DMT_PCC_OUT=$W/pcc; mkdir -p "$DMT_PCC_OUT"
  ( export OMP_NUM_THREADS=1 PROFILE_SET=h4 TRACK_MODEL=joy PB_SOURCE=outer T_DEAD_UM=1.5
    NDEC=2000 $PY src/analysis/pcc_track_mc.py && NDEC=1000 $PY src/analysis/pcc_bi210_mc.py ) > "$W/pcc.log" 2>&1 \
    && [ -f "$DMT_PCC_OUT/pcc_template_pbbi_track_joy_outer_h4_dead1.5_H4_135K.csv" ] \
    && ok "PCC MC -> $DMT_PCC_OUT" || bad "PCC MC" "see $W/pcc.log"
fi

if has ccdarksens; then
  echo "== ccdarksens (Si, heavy mediator, 1/10/100 MeV)"
  if [ ! -x "$CCD/build/ccdarksens_scan_generic" ] || [ ! -x "$ROOTPY" ]; then
    bad "CCDarkSens" "not built: bash scripts/setup_ccdarksens.sh"
  else
    $PY - "$W" > "$W/ccdarksens.log" 2>&1 <<'EOF' && ok "CCDarkSens scans ($(tail -n1 "$W/ccdarksens.log"))" || bad "CCDarkSens scans" "see $W/ccdarksens.log"
import json, os, sys
import numpy as np
W = sys.argv[1]; R = os.environ['DMT_REPO']; I = os.path.join(R, 'integrations', 'ccdarksens'); sys.path.insert(0, I)
from run_cpp_trial import run
grid = {'mchi_MeV': {'logspace': {'start': 1.0, 'stop': 100.0, 'num': 3, 'endpoint': True}},
        'sigma_e_cm2': {'logspace': {'start_exp': -46, 'stop_exp': -26, 'num': 81, 'endpoint': True}},
        'format': {'mchi': '.6f', 'sigma': '.1e'}}
card = os.path.join(I, 'materials', 'Si_dmchain.json'); tmpl = 'scan_SrCd2Sb2_heavy_projection_1kgyear.json'
ref = json.load(open(os.path.join(R, 'data', 'benchmarks', 'integration', 'cpp_scan_Si_heavy_pattern_p100K_v2026-11-25.json')))['result']
rm, ry = np.array(ref['mchi_MeV']), np.array(ref['sigma_UL_cm2'])
# (1) no PCC background: must reproduce the committed reference limits
a = run(card, 'smoke_Si_heavy', 'heavy', tmpl, workdir=os.path.join(W, 'scan_nopcc'), out_json=os.path.join(W, 'scan_nopcc.json'),
        grid=grid, variant='p100K')['result']
m, y = np.array(a['mchi_MeV']), np.array(a['sigma_UL_cm2'])
ratio = y / np.interp(np.log(m), np.log(rm), ry)
print('no PCC: m', m.tolist(), 'sigma_UL', y.tolist(), 'ratio to reference', np.round(ratio, 3).tolist())
assert np.all(np.isfinite(y)) and np.all(np.abs(ratio - 1) < 0.05), 'limits differ from the committed reference by >5 %'
# (2) with the 210Pb+210Bi PCC template from the pcc step (CCDarkSens patches 0005-0007)
s = json.load(open(os.path.join(I, 'configs', tmpl)))
s['backgrounds']['ne_templates'] = [{'csv': os.path.join(os.environ['DMT_PCC_OUT'], 'pcc_template_pbbi_track_joy_outer_h4_dead1.5_H4_135K.csv'),
                                     'scale': 1.0, 'efficiency_csv': os.path.join(R, 'data', 'pcc', 'eff_back_w3.1.csv')}]
s['run']['template_nuisance'] = 'fixed'   # patch 0008: PCC at its predicted normalization, scale nuisance on the dark current only
t = os.path.join(W, '_smoke_pcc_scan.json'); json.dump(s, open(t, 'w'), indent=1)
b = run(card, 'smoke_Si_heavy_pcc', 'heavy', os.path.relpath(t, os.path.join(I, 'configs')), workdir=os.path.join(W, 'scan_pcc'),
        out_json=os.path.join(W, 'scan_pcc.json'), grid=grid, variant='p100K')['result']
yb = np.array(b['sigma_UL_cm2'])
print('with PCC template: sigma_UL', yb.tolist(), 'weakening', np.round(yb / y, 2).tolist())
# With CCDarkSens patch 0008 (template_nuisance = fixed) the PCC template has its own normalization, so adding it can only weaken
# the limit at every mass (with the old shared scale it strengthened the limit at <= 1 MeV: audit A15).
assert np.all(np.isfinite(yb)) and np.all(yb >= y * 0.999), 'adding a background must not strengthen the limit'
print(f'reference reproduced to {100 * np.max(np.abs(ratio - 1)):.1f} %, PCC weakening x{yb[0] / y[0]:.2f} / x{yb[1] / y[1]:.1f} / '
      f'x{yb[2] / y[2]:.1f} at 1 / 10 / 100 MeV')
EOF
  fi
fi

if has dft; then
  echo "== dft (QE + GPAW, Si)"
  if [ -x "$QE_BIN/pw.x" ]; then
    $PY - "$W" > "$W/qe.log" 2>&1 <<'EOF' && ok "QE pw.x alpha-Sn scf" || bad "QE pw.x" "see $W/qe.log"
import os, subprocess, sys
# alpha-Sn (diamond), with the repository's own PseudoDojo Sn pseudopotential (no download needed)
W = os.path.join(sys.argv[1], 'qe'); os.makedirs(W, exist_ok=True); pdir = os.path.join(os.environ['DMT_REPO'], 'dft', 'SrSn2As2', 'pseudo')
open(os.path.join(W, 'sn.in'), 'w').write(f"""&control calculation='scf', pseudo_dir='{pdir}', outdir='{W}/tmp' /
&system ibrav=2, celldm(1)=12.26, nat=2, ntyp=1, ecutwfc=30, occupations='smearing', degauss=0.01 /
&electrons /
ATOMIC_SPECIES
Sn 118.71 Sn-d_r.upf
ATOMIC_POSITIONS crystal
Sn 0 0 0
Sn 0.25 0.25 0.25
K_POINTS automatic
4 4 4 0 0 0
""")
mpi = os.environ.get('DMT_MPIRUN', 'mpirun') + ' -n 2'
r = subprocess.run(f"{mpi} {os.environ['QE_BIN']}/pw.x -in sn.in", shell=True, cwd=W, capture_output=True, text=True)
print(r.stdout[-1500:], r.stderr[-1500:])
assert r.returncode == 0 and 'convergence has been achieved' in r.stdout
EOF
  else bad "QE" "no $QE_BIN/pw.x (bash scripts/install.sh dft)"; fi
  $PY - > "$W/gpaw.log" 2>&1 <<'EOF' && ok "GPAW Si PBE gap ($(tail -n1 "$W/gpaw.log"))" || bad "GPAW" "see $W/gpaw.log"
from ase.build import bulk
from gpaw import GPAW, PW
si = bulk('Si', 'diamond', 5.431)
si.calc = GPAW(mode=PW(250), xc='PBE', kpts={'size': (4, 4, 4), 'gamma': True}, txt=None, nbands=8)   # Gamma-centred: the Si VBM is at Gamma
si.get_potential_energy()
g = si.calc.get_homo_lumo()
print(f'gap on the Gamma-centred 4^3 grid {g[1] - g[0]:.2f} eV')
assert 0.3 < g[1] - g[0] < 1.0
EOF
fi

if has gw; then
  echo "== gw (Yambo, GPAW with ScaLAPACK)"
  [ -x "$YAMBO_BIN/yambo" ] && "$YAMBO_BIN/yambo" -h > "$W/yambo.log" 2>&1 && [ -x "$YAMBO_BIN/p2y" ] && ok "Yambo binaries" || bad "Yambo" "no $YAMBO_BIN/yambo or p2y"
  PYTHONPATH="$GPAW_SL_SITE:$PYTHONPATH" $PY -c "import gpaw, _gpaw; from gpaw.utilities import compiled_with_sl; assert compiled_with_sl(); print(gpaw.__file__)" \
    > "$W/gpaw_sl.log" 2>&1 && ok "GPAW with ScaLAPACK" || bad "GPAW with ScaLAPACK" "see $W/gpaw_sl.log"
fi

echo; echo "passed: ${#pass[@]}   failed: ${#fail[@]}"
[ ${#fail[@]} -eq 0 ]
