#!/bin/bash
# Queue 94 (2026-12-22), before queue 90: atomic dipole layers at Si(001) interfaces (research/interfaces/dft/qe_dipole001.py). Neighbouring
# acceptor and donor planes shift the film's bands by up to ~1 eV over 0.14 nm. Question: can they bring the valence band of an absorber that
# sits too high (Ge here; InSb, FeSi2 later) level with silicon's? Si on both sides measures the dipole itself. 40-48 atoms each.
# Re-ordered 23:4x UTC: relaxations on two shifted k-points (~5x faster); neutral III-V contacts (qe_mixed001.py) added after the first dipole run.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue94.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO || exit 1
D=research/interfaces/dft; W=$DMT_WORK/interfaces/dipole001; mkdir -p $W
M=$DMT_WORK/interfaces/mixed001; mkdir -p $M
has(){ python -c "import json,sys;sys.exit(0 if '$1' in json.load(open('research/interfaces/results/$2.json')) else 1)" 2>/dev/null; }
space(){ local m; while m=$(df -m --output=avail $DMT_WORK | tail -n1); [ $m -lt 700 ]; do log "waiting: $m MB free"; sleep 120; done; }     # a full disk must hold the queue, not fail every step in turn (2026-12-24)
job(){ # driver, tag, work dir, arguments
  local s=$1 t=$2 w=$3; shift 3
  has $t $s || [ -f $w/$t.nogap ] && return
  space; log "$t: gap check, relax, line-up"
  nice -n 5 python $D/qe_$s.py "$@" --np 4 >> $DMT_WORK/queue94_$t.log 2>&1; local rc=$?
  if [ $rc = 0 ]; then log "$t done: $(tail -n1 $DMT_WORK/queue94_$t.log)"; elif [ $rc = 3 ]; then touch $w/$t.nogap; log "$t skipped: no PBE gap"; else log "$t FAILED (see queue94_$t.log)"; fi
}
while pgrep -f "python .*(qe_(dipole001|mixed001|offset)|interface_states|order_energy|hybrid_edge_shift|strain_refs|film_offset|site_deform|contact_hse|ge_line_up).py" >/dev/null; do sleep 10; done     # a run left over from a re-ordered queue
job dipole001 Si_AlP1_pn $W --X Si --p Al --n P --cov 1 --na 11 --nb 9
job mixed001 GaP_III $M --X GaP --side III
job mixed001 GaP_V $M --X GaP --side V
job dipole001 Ge_AlP1_pn $W --X Ge --p Al --n P --cov 1
# 2026-12-23: both GaP contacts done (0.61 eV apart). Next: the same with In and As at the contact, and GaP|Si(110) as the reference between them
job mixed001 GaP_InAs_III $M --X GaP --side III --wet InAs
# where the top filled states sit: a filled state above Ev(Si) on the contact planes traps holes
states(){ local r=$1
  python -c "import json,sys;sys.exit(0 if '$r' in json.load(open('research/interfaces/results/interface_states.json')) else 1)" 2>/dev/null && return
  [ -f $DMT_WORK/interfaces/$r/relax.done ] || return
  space; log "states of $r"; nice -n 5 python $D/interface_states.py --run $r --np 4 >> $DMT_WORK/queue94_states.log 2>&1 && log "states of $r done" || log "states of $r FAILED (see queue94_states.log)"
}
# 2026-12-23 08:1x UTC: the In-As map decides whether that contact can work, so it goes first. The (110) relaxation crawls along a soft shear mode
# (0.01 A and 0.5 mRy per 22-min step, on Si|AlAs such a mode changed the line-up by only ~0.01 eV): one more SCF at the last positions instead of up to 14 steps.
states mixed001/GaP_InAs_III
R=$DMT_WORK/interfaces/SiGaP110; mkdir -p $R
if [ ! -f $R/offset.json ]; then
  log "GaP(110) reference"
  nice -n 5 python $D/qe_offset.py --A Si --B GaP --orientation 110 --apar mean --nA 4 --nB 4 --ecut 60 --np 4 --nk 2 --max-steps 7 --work $R >> $DMT_WORK/queue94_GaP110.log 2>&1 \
    && log "GaP(110) done: $(grep dEv $DMT_WORK/queue94_GaP110.log | tail -n1)" || log "GaP(110) FAILED (see queue94_GaP110.log)"
fi
# 2026-12-23 08:3x UTC: the levels found so far are those of two contacts coupled through 1.2 nm of silicon. 8 more silicon planes separate them.
thick(){ local r=$1
  python -c "import json,sys;sys.exit(0 if '${r}_si17' in json.load(open('research/interfaces/results/interface_states.json')) else 1)" 2>/dev/null && return
  space; log "states of $r, thick silicon"; nice -n 5 python $D/interface_states.py --run $r --thick 8 --np 4 >> $DMT_WORK/queue94_states.log 2>&1 && log "states of ${r}_si17 done" || log "states of ${r}_si17 FAILED (see queue94_states.log)"
}
thick mixed001/GaP_III
thick mixed001/GaP_InAs_III
# one Ga-P layer between silicon and a film whose valence band is higher (GaAs here, InAs in the device): does the contact level stay shallow?
job mixed001 GaAs_GaP_III $M --X GaAs --side III --wet GaP
states mixed001/GaAs_GaP_III
job mixed001 GaP_GaAs_III $M --X GaP --side III --wet GaAs         # the In-As contact holds a level 0.38 eV deep, Ga-P 0.1: is it indium or arsenic?
states mixed001/GaP_GaAs_III
thick mixed001/GaAs_GaP_III                                 # one contact alone under the GaAs film: the level (+0.14 in the thin cell) must stay below Ec(InAs) - Ev(Si) = 0.16-0.24 eV
# thin-cell levels so far: Ga-P 0.09, Ga-As 0.18, In-As 0.36 eV. Shallower ones? Boron (half a layer grows ordered and active on Si(100)) and aluminium
job mixed001 GaP_BP_III $M --X GaP --side III --wet BP; states mixed001/GaP_BP_III
# 2026-12-23 12:3x UTC: with boron the filled level above Ev(Si) is gone (top filled -0.11 eV), an empty one sits at +0.17. Thick silicon and a GaAs film next
thick mixed001/GaP_BP_III
job mixed001 GaAs_BP_III $M --X GaAs --side III --wet BP; states mixed001/GaAs_BP_III
thick mixed001/GaAs_BP_III
job mixed001 GaP_AlP_III $M --X GaP --side III --wet AlP; states mixed001/GaP_AlP_III
# 2026-12-23 14:3x UTC: boron works under GaAs too. (Squeezed InAs on it is out: 11.6 % closes its PBE gap instead of opening it.) What about real boron layers?
# 2x1: boron in rows as reported for Si(100), instead of the checkerboard. sub: boron one plane deeper, as on a bare surface. Same atoms in all three: compare energies.
job mixed001 GaP_BP_III_2x1 $M --X GaP --side III --wet BP --rows --min-gap 0.01; states mixed001/GaP_BP_III_2x1
job mixed001 GaP_BP_III_sub $M --X GaP --side III --wet BP --sub; states mixed001/GaP_BP_III_sub
# which arrangement is lowest? The relax meshes are too coarse for that (false 3 eV between the two cell shapes): one dense SCF each
if [ ! -f $M/order.done ]; then
  log "boron order energies"; nice -n 5 python $D/strain_refs.py --np 4 > $DMT_WORK/queue94_order.log 2>&1
  nice -n 5 python $D/order_energy.py --np 4 GaP_BP_III GaP_BP_III_2x1 GaP_BP_III_sub >> $DMT_WORK/queue94_order.log 2>&1 && touch $M/order.done && log "boron order energies done" || log "boron order energies FAILED (see queue94_order.log)"
fi
for r in mixed001/GaP_V dipole001/Ge_AlP1_pn dipole001/Si_AlP1_pn; do states $r; done
# 2026-12-23 17:0x UTC: buried boron is 0.24 eV per atom lower than boron next to phosphorus. Do gallium and aluminium stay in the contact plane? And how do shift and empty level of
# buried boron move under a film with a higher valence band (GaAs)? It shifts three times as far, which is what InSb would need.
job mixed001 GaP_GaP_III_sub $M --X GaP --side III --wet GaP --sub --smear; states mixed001/GaP_GaP_III_sub
job mixed001 GaP_AlP_III_sub $M --X GaP --side III --wet AlP --sub --smear; states mixed001/GaP_AlP_III_sub
job mixed001 GaAs_BP_III_sub $M --X GaAs --side III --wet BP --sub --min-gap 0.01; states mixed001/GaAs_BP_III_sub
if [ ! -f $M/order2.done ]; then
  log "gallium, aluminium order energies"; nice -n 5 python $D/strain_refs.py --np 4 > $DMT_WORK/queue94_order2.log 2>&1
  T=""; for t in GaP_III GaP_GaP_III_sub GaP_AlP_III GaP_AlP_III_sub GaAs_BP_III GaAs_BP_III_sub; do [ -f $M/$t/relax.done ] && T="$T $t"; done
  nice -n 5 python $D/order_energy.py --np 4 $T >> $DMT_WORK/queue94_order2.log 2>&1 && touch $M/order2.done && log "gallium, aluminium order energies done" || log "gallium, aluminium order energies FAILED (see queue94_order2.log)"
fi
# 2026-12-23 20:1x UTC: buried boron moves GaAs as far as GaP, and its empty level hardly follows the film. Fits Ga(x)In(1-x)Sb (needs ~-0.7 eV; valence band fixed, gap tunable).
# Is the level still above silicon's valence band in thick silicon? Does the shift hold for an antimonide? AlSb keeps a PBE gap when squeezed; GaSb only if its bulk still has one.
thick mixed001/GaAs_BP_III_sub
job mixed001 AlSb_BP_III_sub $M --X AlSb --side III --wet BP --sub --smear; states mixed001/AlSb_BP_III_sub
if [ ! -f $M/gasb.done ]; then
  log "GaSb bulk on silicon's lattice"; (cd $D && nice -n 5 python -c "import qe_mixed001 as M; print(M.K.bulk('GaSb', 4))") > $DMT_WORK/queue94_gasb.log 2>&1; touch $M/gasb.done; log "GaSb bulk: $(tail -n1 $DMT_WORK/queue94_gasb.log)"
fi
# 2026-12-23 21:4x UTC: moving boron one plane deeper adds -0.52 (GaP) and -0.50 eV (GaAs): a property of the silicon side. InP (squeezed by 8 %, gap safe) tests that with a larger film atom.
# Squeezing lifts the top valence band of AlSb by 0.58 eV over the mean, so its stack starts inverted by 0.06 eV: relaxed with smearing, usable if the gap opens.
# Dropped: GaP_InAs_V (second try stopped before a result). A group-V contact moves the film's bands up, the wrong way for InAs and GaInSb.
# 2026-12-23 22:4x UTC: from GaP, GaAs and AlSb on buried boron, Ev(GaInSb) - Ev(Si) comes out at -0.01 to +0.06 eV, but with the HSE shift of InAs. The real shifts, same settings as Si:
for X in AlSb GaAs InAs InSb GaSb InP GaP; do
  python -c "import json,sys;sys.exit(0 if '$X' in json.load(open('research/interfaces/results/dft_hse_edges_sr.json')) else 1)" 2>/dev/null && continue
  log "HSE shift of $X"; nice -n 5 python $D/hybrid_edge_shift.py --mat $X --sr --smear --k 6 --nq 3 --np 4 --results research/interfaces/results/dft_hse_edges_sr.json --work $DMT_WORK/interfaces/hse_sr \
    > $DMT_WORK/queue94_hse_$X.log 2>&1 && log "HSE shift of $X done: $(python -c "import json;r=json.load(open('research/interfaces/results/dft_hse_edges_sr.json'));print('dEv %+.3f, Si %+.3f, gap %.2f'%(r['$X']['dEv'],r['Si']['dEv'],r['$X']['hse_gap']))")" || log "HSE shift of $X FAILED (see queue94_hse_$X.log)"
done
job mixed001 InP_BP_III_sub $M --X InP --side III --wet BP --sub --min-gap 0.01; states mixed001/InP_BP_III_sub
# 2026-12-23 23:5x UTC: InP on buried boron lies 0.27 eV lower than the literature ladder predicts from GaP, GaAs, AlSb. The film (indium) or the contact? Two films without silicon tell.
# AlSb|InSb and AlSb|GaSb replace the literature steps used for Ga(x)In(1-x)Sb.
film(){ python -c "import json,sys;sys.exit(0 if '$1_$2_$3' in json.load(open('research/interfaces/results/film_offset.json')) else 1)" 2>/dev/null && return
  space; log "film step $1|$2"; nice -n 5 python $D/film_offset.py --A $1 --B $2 --apar $3 --np 4 > $DMT_WORK/queue94_film_$1_$2.log 2>&1 && log "film step done: $(tail -n1 $DMT_WORK/queue94_film_$1_$2.log)" || log "film step $1|$2 FAILED (see queue94_film_$1_$2.log)"
}
film GaP InP si; film GaP GaAs si; film AlSb InSb mean; film AlSb GaSb mean
job mixed001 InP_BP_III $M --X InP --side III --wet BP --min-gap 0.01; states mixed001/InP_BP_III
# 2026-12-24 04:1x UTC: AlSb|GaSb and AlSb|InSb put Ga(x)In(1-x)Sb at -0.01 to +0.01 eV on buried boron. How much arsenic brings it to -0.10? Steps to the two arsenides, calculated;
# GaAs -> InAs -> InSb and GaAs -> GaSb also lead from the clean GaAs stack to the antimonides without AlSb, whose stack on silicon had no gap.
film InAs InSb mean; film GaAs InAs mean; film GaAs GaSb mean
# 2026-12-24 12:3x UTC: the two ways to InSb disagree by 0.35 eV (GaAs -> InAs -> InSb: -0.35 eV on buried boron, AlSb -> InSb: +0.01). Suspect: the potential at the atoms, taken as
# fixed when a film is squeezed, moves with the volume, and differently in each material (AlSb on silicon is squeezed by 14 % in volume). Measured here in stacks of one material each.
deform(){ python -c "import json,sys;sys.exit(0 if '$1' in json.load(open('research/interfaces/results/site_deform.json')) else 1)" 2>/dev/null && return
  space; local k=$1; shift; log "volume shift $k"; nice -n 5 python $D/site_deform.py "$@" --np 4 > $DMT_WORK/queue94_deform_$k.log 2>&1 && log "volume shift done: $(tail -n1 $DMT_WORK/queue94_deform_$k.log)" || log "volume shift $k FAILED (see queue94_deform_$k.log)"
}
for X in AlSb GaAs; do deform $X --X $X; deform ${X}_on_si --X $X --on-si; done
for X in InSb InAs GaSb InP GaP; do deform $X --X $X; done; deform InP_on_si --X InP --on-si
# 2026-12-24 05:3x UTC: with boron next to the phosphorus an indium film has a filled level at +0.19 eV above Ev(Si) (GaP -0.11, GaAs +0.02), a hole trap; buried boron has none (-0.14).
# Does the gallium contact, the choice for InAs, also get a deep level under an indium film? With gallium films it is at +0.09 to +0.14. Second line: with smearing, if the stack has no gap.
job mixed001 InP_GaP_III $M --X InP --side III --wet GaP --min-gap 0.01; rm -f $M/InP_GaP_III.nogap
job mixed001 InP_GaP_III $M --X InP --side III --wet GaP --smear; states mixed001/InP_GaP_III
if [ ! -f $M/refs3.done ]; then
  log "strain corrections"; nice -n 5 python $D/strain_refs.py --np 4 > $DMT_WORK/queue94_refs3.log 2>&1 && touch $M/refs3.done && log "strain corrections done" || log "strain corrections FAILED (see queue94_refs3.log)"
fi
# 2026-12-24 17:1x UTC: three films put InAs on the gallium contact at -0.10 to -0.11 eV. The level under the indium film is deep (+0.26 eV), which costs 3-10 % of the holes but no temperature
# (worst is a level at half of Ec(film) - Ev(Si)). Two checks: the level of one contact alone, and the contact without phosphorus (Ga-As), as InAs would really start on it.
thick mixed001/InP_GaP_III
job mixed001 InP_GaAs_III $M --X InP --side III --wet GaAs --min-gap 0.01; states mixed001/InP_GaAs_III
job dipole001 Ge $W --X Ge --cov 0
# 2026-12-24 20:3x UTC: half an Al-P layer moves germanium by -0.63 eV (squeezed film, strain corrected). A thick film relaxes: where does its valence band end up?
deform Ge --X Ge
hse(){ local r=$1 t=${1##*/}; shift; [ $# = 0 ] && set -- --run $r; python -c "import json,sys;sys.exit(0 if '$r' in json.load(open('research/interfaces/results/contact_hse.json')) else 1)" 2>/dev/null && return
  space; log "$t: contact level with HSE06"; nice -n 5 python $D/contact_hse.py "$@" --np 4 >> $DMT_WORK/queue94_hse_$t.log 2>&1 && log "$t HSE done: $(tail -n1 $DMT_WORK/queue94_hse_$t.log)" || log "$t HSE FAILED (see queue94_hse_$t.log)"; }
geline(){ log "relaxed germanium line-up"; nice -n 5 python $D/ge_line_up.py --np 4 > $DMT_WORK/queue94_geline.log 2>&1 && log "relaxed germanium line-up done" || log "relaxed germanium line-up FAILED (see queue94_geline.log)"; }
if ! python -c "import json,sys;sys.exit(0 if 'Ge' in json.load(open('research/interfaces/results/dft_hse_edges_sr.json')) else 1)" 2>/dev/null; then
  space; log "HSE shift of Ge"; nice -n 5 python $D/hybrid_edge_shift.py --mat Ge --sr --smear --k 6 --nq 3 --np 4 --results research/interfaces/results/dft_hse_edges_sr.json --work $DMT_WORK/interfaces/hse_sr > $DMT_WORK/queue94_hse_Ge.log 2>&1 && log "HSE shift of Ge done" || log "HSE shift of Ge FAILED (see queue94_hse_Ge.log)"
fi
[ -f research/interfaces/results/ge_line_up.json ] || geline
# 2026-12-24 20:5x UTC: with arsenic instead of phosphorus at the gallium contact the level under InP rises to +0.39 eV, above the conduction band of InAs (+0.30): it would empty into the film and
# charge the contact. With phosphorus it is at +0.26 to +0.28, close below. Does one plane of gallium before the first indium plane bring it back to the +0.09 of GaP?
job mixed001 InP_GaP_III_onGaP $M --X InP --side III --wet GaP --start GaP --min-gap 0.01; states mixed001/InP_GaP_III_onGaP
job dipole001 Si_GaAs1_pn $W --X Si --p Ga --n As --cov 1
# 2026-12-24 22:0x UTC: one gallium plane before the indium lowers the level from +0.26 to +0.15 eV at the same line-up. That is halfway up the barrier, the worst place for the dark current (30 K).
# Best is +0.20 to +0.27: does half a gallium plane give that? And the level of a single contact for both.
job mixed001 InP_GaP_III_onGaP_half $M --X InP --side III --wet GaP --start GaP --half --min-gap 0.01; states mixed001/InP_GaP_III_onGaP_half
thick mixed001/InP_GaP_III_onGaP_half; thick mixed001/InP_GaP_III_onGaP
# 2026-12-25 01:26 UTC: half a gallium plane gives +0.20/+0.22 eV (43 K, as planned). The other side of the barrier is safer against charging: aluminium lowers the level (GaP: +0.115 -> +0.06 eV),
# so an Al-P contact, with an indium or an aluminium plane next, may land at +0.05..+0.15 eV under InP. At +0.05 eV the limit is 48 K and the level stays 0.25 eV below Ec(InAs).
job mixed001 InP_AlP_III_onAlP $M --X InP --side III --wet AlP --start AlP --min-gap 0.01; states mixed001/InP_AlP_III_onAlP; thick mixed001/InP_AlP_III_onAlP
job mixed001 InP_AlP_III $M --X InP --side III --wet AlP --min-gap 0.01; states mixed001/InP_AlP_III; thick mixed001/InP_AlP_III
job dipole001 Ge_GaAs1_pn $W --X Ge --p Ga --n As --cov 1
# 2026-12-25 03:24 UTC: aluminium in the contact and in the first plane: level +0.04 eV, but the line-up drops by 0.22 eV as well (InAs -0.33: barrier only 0.09 eV). So keep gallium in the contact and
# put aluminium only into the first film plane: does the contact atom alone set the line-up and the first plane alone the level? (Ge_AlP2_pn dropped: a full Al-P layer overshoots by 0.5 eV.)
# 2026-12-25 04:39 UTC: aluminium only in the contact: InAs -0.245 eV, level +0.19 eV, so the first metal plane also moves the line-up when it is aluminium. The recipe stays half gallium, half indium.
# Its limit rests on a PBE level (+0.20 eV): check it with a hybrid functional.
hse mixed001/InP_GaP_III_onGaP_half
job mixed001 InP_GaP_III_onAlP $M --X InP --side III --wet GaP --start AlP --min-gap 0.01; states mixed001/InP_GaP_III_onAlP; thick mixed001/InP_GaP_III_onAlP
# 2026-12-25 06:50 UTC: HSE06 moves the level of the half-gallium contact by +0.03 eV only (InP film). Next the same contact under a real InAs film: PBE gives squeezed InAs no gap, HSE06 should.
# It shows directly how far the level lies below the conduction band of InAs. (Dropped: the InP stack with thick silicon in HSE06, 5 h for a number PBE already gives.)
hse hse_films/InAs_GaP_III_onGaP_half --film InAs --wet GaP --start GaP --half
# 2026-12-25 10:1x UTC: under real (squeezed) InAs the level is at +0.37 eV (HSE06), 0.12 eV higher than under InP and above Ec(InAs) (+0.31): it would charge up. HSE06 again adds only +0.03 eV,
# so the rest runs with PBE alone. Full gallium plane first (expected +0.29), then a spacer: two gallium planes (GaP fits silicon) keep InAs away from the contact, with gallium and with boron in it.
hse hse_films/InAs_GaP_III_onGaP --film InAs --wet GaP --start GaP --pbe-only
hse hse_films/InAs_GaP_III_onGaP2 --film InAs --wet GaP --start GaP --ns 2 --nb 13 --pbe-only
# 2026-12-25 12:4x UTC: the squeezed InAs film has its own valence top 0.41 eV above Ev(Si) (relaxed InAs: 0.10 below), and it mixes into the "level" of the three InAs runs: upper limits only.
# Squeezed InP has its top at -0.18 eV, close to relaxed InAs, so it is the better stand-in; what it lacks is the arsenic next to the gallium plane. That one plane is added here. (Boron spacer dropped: same problem.)
job mixed001 InP_GaP_III_onGaP_afterInAs $M --X InP --side III --wet GaP --start GaP --after InAs --min-gap 0.01; states mixed001/InP_GaP_III_onGaP_afterInAs
# 2026-12-25 13:3x UTC: one arsenic plane lifts the level under InP from +0.15 to +0.24 eV: the film matters more than its valence top alone says. These films hold 4 metal planes, so their own top is
# quantum confined 0.5 eV deep. A film twice as thick (8 metal planes) with that arsenic plane is the closest stand-in for relaxed InAs: first on the spacer (the recipe), then on one gallium plane.
job mixed001 InP_GaP_III_onGaP2_afterInAs_nb17 $M --X InP --side III --wet GaP --start GaP --ns 2 --after InAs --nb 17 --min-gap 0.01; states mixed001/InP_GaP_III_onGaP2_afterInAs_nb17
job mixed001 InP_GaP_III_onGaP_afterInAs_nb17 $M --X InP --side III --wet GaP --start GaP --after InAs --nb 17 --min-gap 0.01; states mixed001/InP_GaP_III_onGaP_afterInAs_nb17
log "queue 94 finished"
