#!/bin/bash
# Queue 91 (2026-12-22), after queue 96: FeSi2/Si stack II and the superlattice absorption (stages 3-4 of queue 89). Low priority: a single
# interface absorbs ~2000x less than an indium-doped wafer (research/deep_acceptors/results/reach.md, section 4); kept so the cores
# never idle and the FeSi2 verdict (model I: +0.155 eV, fails) is settled for both interface models.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue91.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO || exit 1
until tail -n1 $DMT_WORK/queue96.log 2>/dev/null | grep -q "queue 96 finished"; do sleep 120; done
while pgrep -f "python .*(sige_well|cufes2|cufesse|gesn|qe_dipole001|coverage_check|misplaced|si_lattice_screen|surface_float|hh_stability|vfeas|strain_refs|ge_line_up|interface_states|acceptor_levels|qe_fesi2_si).py" >/dev/null; do sleep 10; done     # a run left over from a re-ordered queue
while m=$(df -m --output=avail $DMT_WORK | tail -n1); [ $m -lt 700 ]; do log "waiting: $m MB free"; sleep 120; done
D=research/interfaces/dft; R=research/interfaces/results; W=$DMT_WORK/interfaces/fesi2_si
# 2026-12-26: the bulk files of the FeSi2 stages were lost with the old container (~15 h to redo) and are not redone: the gap of FeSi2 is too
# large for a real gain (user, 2026-12-20) and stack I already fails. Without bulk.done these stages are skipped; only the SiGe well runs.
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
if ! python -c "import json,sys;sys.exit(0 if 'S16' in json.load(open('$R/sige_well.json')) else 1)" 2>/dev/null; then
  log "well S16 (16 layers of 50 % SiGe, moved here from queue 92)"
  nice -n 5 python $D/sige_well.py --well S16 --np 4 >> $DMT_WORK/queue92_S16.log 2>&1 && log "well S16 done" || log "well S16 FAILED (see queue92_S16.log)"
fi
for S in mass optics; do                                          # carrier masses and absorption of CuFeS2: how far do holes get, how thin may the film be? (scripts/film_budget.py)
  python -c "import json,sys;sys.exit(0 if '$S' in json.load(open('$R/dft_cufes2.json')) and ('$S' != 'mass' or 'gap' in json.load(open('$R/dft_cufes2.json'))['mass']) else 1)" 2>/dev/null && continue
  log "CuFeS2 stage $S"
  nice -n 5 python $D/cufes2.py --stage $S --np 4 --nk 4 >> $DMT_WORK/queue91_$S.log 2>&1 && log "stage $S done: $(tail -n1 $DMT_WORK/queue91_$S.log | cut -c1-300)" || log "stage $S FAILED (see queue91_$S.log)"
done
for S in lat stack optics; do                                            # selenium in CuFeS2: lattice closer to silicon, valence top higher?
  K=$S; [ $S = stack ] && K=step                              # optics: does it absorb better than plain CuFeS2?
  python -c "import json,sys;r=json.load(open('$R/dft_cufesse.json'));sys.exit(0 if ('own' in r['lat']['0.5'] if '$K' == 'lat' else '$K' in r) else 1)" 2>/dev/null && continue
  log "CuFe(S,Se)2 stage $S"
  nice -n 5 python $D/cufesse.py --stage $S --np 4 --nk 4 >> $DMT_WORK/queue91_se_$S.log 2>&1 && log "selenium $S done: $(tail -n1 $DMT_WORK/queue91_se_$S.log | cut -c1-300)" || log "selenium $S FAILED (see queue91_se_$S.log)"
done
if ! python -c "import json,sys;sys.exit(0 if 'summary' in json.load(open('$R/dft_gesn.json')) else 1)" 2>/dev/null; then
  log "germanium with tin"                                       # valence top against germanium, gap: next absorber for the Al-P contact
  nice -n 5 python $D/gesn.py --np 4 --nk 4 >> $DMT_WORK/queue91_gesn.log 2>&1 && log "germanium-tin done: $(tail -n1 $DMT_WORK/queue91_gesn.log | cut -c1-300)" || log "germanium-tin FAILED (see queue91_gesn.log)"
fi
if ! python -c "import json,sys;sys.exit(0 if len(json.load(open('$R/coverage_check.json'))) >= 19 else 1)" 2>/dev/null; then
  log "coverage check"                                            # the 3x1 cell gives a larger shift per atom than the a x a cell: k-points, arrangement, or real?
  nice -n 5 python $D/coverage_check.py --np 4 >> $DMT_WORK/queue91_cov.log 2>&1 && log "coverage check done" || log "coverage check FAILED (see queue91_cov.log)"
fi
if ! python -c "import json,sys;sys.exit(0 if 'Ge_AlP2_pn_3x1' in json.load(open('$R/dipole001.json')) else 1)" 2>/dev/null; then
  log "germanium on 2/3 of an Al-P layer"                         # the shift is proportional to the coverage (coverage check); tin raises germanium by 0.165 eV, a fuller layer can take that back
  nice -n 5 python $D/qe_dipole001.py --X Ge --cov 2 --per3 --np 4 >> $DMT_WORK/queue91_AlP3.log 2>&1 \
    && log "2/3 done: $(tail -n1 $DMT_WORK/queue91_AlP3.log | cut -c1-300)" || log "2/3 FAILED (see queue91_AlP3.log)"
fi
if python -c "import json,sys;sys.exit(0 if 'Ge_AlP2_pn_3x1' in json.load(open('$R/dipole001.json')) else 1)" 2>/dev/null; then
  if ! python -c "import json,sys;sys.exit(0 if 'Ge_AlP2_pn_3x1' in json.load(open('$R/ge_line_up.json')) else 1)" 2>/dev/null; then
    log "line-up of relaxed germanium on it"
    nice -n 5 python $D/strain_refs.py --np 4 >> $DMT_WORK/queue91_AlP3.log 2>&1; nice -n 5 python $D/ge_line_up.py --np 4 >> $DMT_WORK/queue91_AlP3.log 2>&1 && log "line-up done: $(tail -n1 $DMT_WORK/queue91_AlP3.log | cut -c1-300)" || log "line-up FAILED (see queue91_AlP3.log)"
  fi
  for T in 0 8; do                                                # does the fuller layer hold a level that catches holes? second run with thicker silicon, to tell the two contacts apart
    K=dipole001/Ge_AlP2_pn_3x1; [ $T = 8 ] && K=${K}_si17
    python -c "import json,sys;sys.exit(0 if '$K' in json.load(open('$R/interface_states.json')) else 1)" 2>/dev/null && continue
    log "states of the 2/3 contact, $T more silicon planes"
    nice -n 5 python $D/interface_states.py --run dipole001/Ge_AlP2_pn_3x1 --thick $T --np 4 >> $DMT_WORK/queue91_states.log 2>&1 && log "states $T done" || log "states $T FAILED (see queue91_states.log)"
  done
fi
if ! python -c "import json,sys;sys.exit(0 if 'Ge_AlP1_pn_2x1' in json.load(open('$R/ge_line_up.json')) else 1)" 2>/dev/null; then
  log "half a layer in rows"                                      # rows give more shift than a checkerboard: how much does the arrangement matter?
  nice -n 5 python $D/qe_dipole001.py --X Ge --cov 1 --rows --np 4 >> $DMT_WORK/queue91_AlP3.log 2>&1 && python $D/strain_refs.py --np 4 >> $DMT_WORK/queue91_AlP3.log 2>&1 && python $D/ge_line_up.py --np 4 >> $DMT_WORK/queue91_AlP3.log 2>&1 \
    && log "rows done: $(tail -n1 $DMT_WORK/queue91_AlP3.log | cut -c1-300)" || log "rows FAILED (see queue91_AlP3.log)"
fi
if ! python -c "import json,sys;sys.exit(0 if len(json.load(open('$R/misplaced.json'))) >= 4 else 1)" 2>/dev/null; then
  log "Al-P layer: do the atoms stay in their planes?"            # energy and band step with P one plane further out, Al one plane deeper, both swapped
  nice -n 5 python $D/misplaced.py --np 4 >> $DMT_WORK/queue91_misplaced.log 2>&1 && log "misplaced done" || log "misplaced FAILED (see queue91_misplaced.log)"
fi
if ! python -c "import json,sys;sys.exit(0 if 'Ge_AlP1_pn_fine' in json.load(open('$R/ge_line_up.json')) else 1)" 2>/dev/null; then
  log "half a layer, checkerboard, finer k-point grid"            # the old value (-0.02 eV) used 2x2x1 shifted points
  nice -n 5 python $D/qe_dipole001.py --X Ge --cov 1 --fine --np 4 >> $DMT_WORK/queue91_AlP3.log 2>&1 && python $D/strain_refs.py --np 4 >> $DMT_WORK/queue91_AlP3.log 2>&1 && python $D/ge_line_up.py --np 4 >> $DMT_WORK/queue91_AlP3.log 2>&1 \
    && log "fine done: $(tail -n1 $DMT_WORK/queue91_AlP3.log | cut -c1-300)" || log "fine FAILED (see queue91_AlP3.log)"
fi
if ! python -c "import json,sys;sys.exit(0 if len(json.load(open('$R/si_lattice_screen.json'))) >= 17 else 1)" 2>/dev/null; then
  log "small-gap crystals that fit silicon"                       # the Al-P layer can correct any band position: only lattice, gap and absorption still select
  nice -n 5 python $D/si_lattice_screen.py --np 4 --nk 4 >> $DMT_WORK/queue91_fit.log 2>&1 && log "lattice screen done" || log "lattice screen FAILED (see queue91_fit.log)"
fi
grep -q "small-gap crystals" $DMT_WORK/queue91.log && ! grep -q "lattice screen done\|lattice screen FAILED" $DMT_WORK/queue91.log && log "lattice screen done"      # finished under an earlier shell
if ! python -c "import json,sys;sys.exit(0 if 'stack' in json.load(open('$R/dft_vfeas.json')) else 1)" 2>/dev/null; then
  log "VFeAs on Si(001): line-up"
  nice -n 5 python $D/vfeas.py --np 4 >> $DMT_WORK/queue91_vfeas.log 2>&1 && log "VFeAs done: $(tail -n1 $DMT_WORK/queue91_vfeas.log | cut -c1-300)" || log "VFeAs FAILED (see queue91_vfeas.log)"
fi
if ! python -c "import json,sys;sys.exit(0 if 'optics' in json.load(open('$R/dft_vfeas.json')) else 1)" 2>/dev/null; then
  log "VFeAs: hybrid gap, mixture with VCoGe, absorption"
  for S in hyb mix optics; do nice -n 5 python $D/vfeas.py --stage $S --np 4 >> $DMT_WORK/queue91_vfeas.log 2>&1 && log "VFeAs $S done" || log "VFeAs $S FAILED (see queue91_vfeas.log)"; done
fi
if ! python -c "import json,sys;sys.exit(0 if len(json.load(open('$R/surface_float.json'))) >= 8 else 1)" 2>/dev/null; then
  log "do phosphorus and aluminium float up during growth?"
  nice -n 5 python $D/surface_float.py --np 4 >> $DMT_WORK/queue91_float.log 2>&1 && log "surface done" || log "surface FAILED (see queue91_float.log)"
fi
for P in "B P" "Ga As"; do                                       # does another pair stay where it is put?
  K=${P/ /}
  python -c "import json,sys;r=json.load(open('$R/surface_float.json'));sys.exit(0 if all('${K}_%s_1' % c in r for c in ('ideal', 'P_top', 'Al_top', 'both')) else 1)" 2>/dev/null && continue
  log "surface drift of the pair $P"
  nice -n 5 python $D/surface_float.py --pair $P --np 4 >> $DMT_WORK/queue91_float.log 2>&1 && log "pair $K done" || log "pair $K FAILED (see queue91_float.log)"
done
if ! python -c "import json,sys;sys.exit(0 if 'Ge_BP1_pn_2x1' in json.load(open('$R/ge_line_up.json')) else 1)" 2>/dev/null; then
  log "boron-phosphorus layer, half coverage in rows: line-up"
  nice -n 5 python $D/qe_dipole001.py --X Ge --p B --n P --cov 1 --rows --np 4 >> $DMT_WORK/queue91_BP.log 2>&1 && python $D/strain_refs.py --np 4 >> $DMT_WORK/queue91_BP.log 2>&1 && python $D/ge_line_up.py --np 4 >> $DMT_WORK/queue91_BP.log 2>&1 \
    && log "BP done: $(grep Ge_BP1 $DMT_WORK/queue91_BP.log | tail -n1 | cut -c1-300)" || log "BP FAILED (see queue91_BP.log)"
fi
if ! grep -q '"BP_both_3"' $R/surface_float.json; then
  log "boron-phosphorus under three covering planes"
  nice -n 5 python $D/surface_float.py --pair B P --planes 3 --np 4 >> $DMT_WORK/queue91_float.log 2>&1 && log "BP deep done" || log "BP deep FAILED (see queue91_float.log)"
fi
if ! python -c "import json,sys;sys.exit(0 if (lambda r: all('above' in r.get(n, {}) for n in ('VFeAs', 'ScCoS', 'NbFeP')))(json.load(open('$R/hh_stability.json'))) else 1)" 2>/dev/null; then
  log "would the small cubic compounds exist as such?"
  nice -n 5 python $D/hh_stability.py --np 4 --nk 4 >> $DMT_WORK/queue91_hh.log 2>&1 && log "stability done" || log "stability FAILED (see queue91_hh.log)"
fi
for X in Tl Al B; do                                             # 90 Ry repeats from queue 90 (low value: every element so far moved by -37 meV)
  python -c "import json,sys;sys.exit(0 if 'ecut90' in json.load(open('research/deep_acceptors/results/dft_levels.json'))['$X'] else 1)" && continue
  log "acceptor $X at 90 Ry"
  nice -n 5 python research/deep_acceptors/dft/acceptor_levels.py --el $X --np 4 --recut 90 --summary >> $DMT_WORK/queue90_$X.log 2>&1 && log "acceptor $X done" || log "acceptor $X FAILED (see queue90_$X.log)"
done
log "queue 91 finished"
