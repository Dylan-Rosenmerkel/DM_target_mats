#!/bin/bash
# Queue 89 (2026-12-21), after queue 88 (superlattice absorption of FeSi2/Si model I).
# 1-2. Type-II threshold check of the best semiconductor hits of the 250-material screen (results/type2_screen.md): CdSe (best
#      semiconductor at 40 K, E_int ~0.22 eV from literature chi) and CdS, the ends of the CdS(1-x)Se(x) family (0.22-0.67 eV).
#      Ev vs vacuum from a relaxed nonpolar zincblende (110) slab (qe_slab_ip.py, SR set, as PtS2/MoTe2), plus the HSE06 bulk edge
#      shift (k6 q3, the Si reference in dft_hse_edges_sr.json). E_int = Ec(X) - Ev(Si(001)) then replaces the +-0.2-0.3 eV
#      literature chi. (InSe, SnO2 need new slab builders; Fe2O3 needs DFT+U and magnetism: later.)
# 3-4. FeSi2/Si stack model II (moved from queue 87), then the superlattice absorption of each model whose valence band lies
#      below Si's (dEv_natural < 0). 2026-12-21 08:20 UTC: stack I gave dEv_natural = +0.155 eV (FeSi2 VBM ABOVE Si's: holes
#      trapped), so its absorption test is skipped unless model II reverses the sign; abs I had also failed in epsilon.x (k/-k
#      reduced nscf grid; fixed with noinv).
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue89.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
# a stage started by the previous version of this script can outlive it (shell replaced 2026-12-21): let it finish first
# 2026-12-21 18:40 UTC: CdSe slab restarted with the 3 central (110) planes frozen at bulk positions (all-free relax expanded
# the interior 2.149 -> 2.21 A along z; PBE a > a_exp), from the step-18 geometry; CdS runs frozen from the start.
while pgrep -f "python research/interfaces/dft/(qe_slab_ip|hybrid_edge_shift|qe_fesi2_si).py" >/dev/null; do sleep 120; done
until tail -n1 $DMT_WORK/queue88.log 2>/dev/null | grep -q "queue 88 finished"; do sleep 120; done
D=research/interfaces/dft; R=research/interfaces/results; W=$DMT_WORK/interfaces/fesi2_si
has(){ python -c "import json,sys;sys.exit(0 if '$2' in json.load(open('$R/$1')) else 1)" 2>/dev/null; }
for X in CdSe CdS; do
  has dft_ip.json $X || {
    log "stage 1 $X: zincblende (110) slab, Ev vs vacuum (SR)"
    nice -n 5 python $D/qe_slab_ip.py --mat $X --sr --freeze-center 3 --np 4 >> $DMT_WORK/queue89_$X.log 2>&1 \
      && log "stage 1 $X done: $(python -c "import json;r=json.load(open('$R/dft_ip.json'));p=r['$X'];s=r['Si_001'];print('Ev_vac %.3f, Ev-Ev(Si001) %+.3f (PBE, no SOC), PBE gap %.2f'%(p['Ev_vac'],p['Ev_vac']-s['Ev_vac'],p['bulk_sr_gap_PBE']))")" \
      || log "stage 1 $X FAILED (see queue89_$X.log)"; }
  has dft_hse_edges_sr.json $X || {
    log "stage 2 $X: HSE06 edge shift (SR, k6 q3)"
    nice -n 5 python $D/hybrid_edge_shift.py --mat $X --sr --smear --k 6 --nq 3 --np 4 --results $R/dft_hse_edges_sr.json \
        --work $DMT_WORK/interfaces/hse_sr >> $DMT_WORK/queue89_hse_$X.log 2>&1 \
      && log "stage 2 $X done: $(python -c "import json;r=json.load(open('$R/dft_hse_edges_sr.json'))['$X'];print('dEv %+.3f dEc %+.3f gap PBE/HSE %.2f/%.2f'%(r['dEv'],r['dEc'],r['pbe_gap'],r['hse_gap']))")" \
      || log "stage 2 $X FAILED (see queue89_hse_$X.log)"; }
done
if [ -f $W/bulk.done ] && [ ! -f $W/stack_II.done ]; then
  log "stage 3: FeSi2/Si stack II: relax + final SCF + lineup (60 Ry)"
  nice -n 5 python $D/qe_fesi2_si.py --stage sl --model II --np 4 --nk 2 >> $DMT_WORK/queue87_II.log 2>&1 \
    && touch $W/stack_II.done && log "stage 3 done: $(tail -n1 $DMT_WORK/queue87_II.log)" \
    || log "stage 3 FAILED (see queue87_II.log)"
fi
for M in I II; do
  [ -f $W/stack_$M.done ] && [ ! -f $W/abs_$M.done ] || continue
  dev=$(python -c "import json;print(json.load(open('$R/dft_fesi2_si.json'))['ecut60']['stack_$M']['dEv_natural'])" 2>/dev/null)
  python -c "import sys;sys.exit(0 if float('$dev') < 0 else 1)" 2>/dev/null || { log "stage 4 $M: skip absorption (dEv_natural $dev >= 0: FeSi2 VBM above Si's)"; continue; }
  log "stage 4 $M: superlattice absorption"
  nice -n 5 python $D/qe_fesi2_si.py --stage abs --model $M --np 4 --nk 2 >> $DMT_WORK/queue88_$M.log 2>&1 \
    && touch $W/abs_$M.done && log "stage 4 $M done: $(tail -n1 $DMT_WORK/queue88_$M.log)" \
    || log "stage 4 $M FAILED (see queue88_$M.log)"
done
log "queue 89 finished"
