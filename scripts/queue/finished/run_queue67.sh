#!/bin/bash
# Queue 67 (2026-12-10, user: "add them to the pipeline and pause ZrTe work ... focus on these new materials, getting full DFT
# for them and also working on these interfacial dft calculations"): absolute band edges vs vacuum (bulk SR + SOC, relaxed slab)
# for the backside-absorber candidates and the references. Si and Ge first: Ev(Ge)-Ev(Si) vs the explicit Si/Ge(001) interface
# (0.854 eV) measures the interface-dipole error of the slab method. PseudoDojo FR ONCV set in $DMT_WORK/interfaces/pseudo_fr.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue67.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
W=$DMT_WORK/interfaces/ip
for m in Si Ge Bi2Se3 Sb2Te3 Bi2Te3 SnTe InAs SrSn2As2; do   # unrelaxed (fast) first
  [ -f $W/$m/ip.json ] && continue
  log "$m: bulk SR/SOC + slab"
  NR=""; case $m in Ge|Bi2Se3|Sb2Te3|Bi2Te3) NR="--no-relax";; esac
  # InAs(110): BFGS oscillated at total force 0.060-0.067 Ry/bohr for >20 h; user 2026-12-12 accepted the partially relaxed
  # geometry. --no-relax resumes the last ATOMIC_POSITIONS from slab.out.prev (qe_slab_ip.resume_positions) and runs one SCF.
  [ $m = InAs ] && [ -f $W/InAs/slab.out.prev ] && NR="--no-relax"   # vdW QL and H-terminated surfaces barely relax (Ge BFGS oscillated); InAs(110) buckles, so it relaxes; relaxing costs ~5x (Si slab: ~12 min per SCF)
  nice -n 5 python research/interfaces/dft/qe_slab_ip.py --mat $m --work $W --np 4 $NR >> $DMT_WORK/queue67_$m.log 2>&1 \
    && log "$m done: $(python -c "import json;r=json.load(open('$W/$m/ip.json'));print('Ev_vac %.3f dSOC %.3f gapPBE SR/SOC %.3f/%.3f'%(r['Ev_vac'],r['dSOC_VBM'],r['bulk_sr_gap_PBE'],r['bulk_fr_gap_PBE']))")" \
    || log "$m FAILED (see queue67_$m.log)"
done
log "queue 67 finished"
