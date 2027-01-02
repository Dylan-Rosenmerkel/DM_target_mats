#!/bin/bash
# Queue 80 (2026-12-14, user: "Queue tunneling calcs"). Complex band structure of tunnel/bond barriers with pwcond.x
# (research/interfaces/dft/qe_cbs.py): kappa(E) across each gap, a two-band (Franz) tunnelling mass, and the hole transmission
# exp(-2 kappa d) at the Si valence-band offset, next to the one-band WKB numbers of scripts/hole_route.py.
# Barriers: SiO2 (alpha-quartz), Al2O3 (corundum), HfO2 (cubic stand-in), SrTiO3 (epitaxial on Si(001)), MgO, h-BN (vdW).
# After queue 81 (HSE edge shifts, which follows queue 79), before queue 71.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue80.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue82.log 2>/dev/null | grep -q "queue 82 finished"; do sleep 120; done   # after queue 82 (2026-12-17); was 81
R=research/interfaces/results/tunnel_cbs.json
for m in SiO2 Al2O3 HfO2 SrTiO3 MgO hBN; do
  python -c "import json,sys;sys.exit(0 if '$m' in json.load(open('$R')) else 1)" 2>/dev/null && continue
  log "$m: CBS (pw.x SCF + pwcond.x complex bands)"
  nice -n 5 python research/interfaces/dft/qe_cbs.py --mat $m --np 4 >> $DMT_WORK/queue80_$m.log 2>&1 \
    && log "$m done: $(python -c "import json;r=json.load(open('$R'))['$m'];print('Eg_PBE %.2f, m_Franz %.2f'%(r['Eg_PBE'],r['m_Franz'])+(', kappa_h %.1f/nm, T(0.5 nm) %.2g'%(r['kappa_h_per_nm'],r['T_hole']['0.5nm']) if 'kappa_h_per_nm' in r else ''))")" \
    || log "$m FAILED (see queue80_$m.log)"
done
log "queue 80 finished"
