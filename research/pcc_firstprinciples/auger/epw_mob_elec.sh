#!/bin/bash
# Electron mobility of the 12^3/6^3 EPW model (validation of the conduction bands and couplings used for phonon-assisted Auger).
# Same settings as the diffusion session's 8^3 run ~/work/epw/Si/epw_mob_elec_k60.in (which gave 18518/11505 cm2/Vs at
# 135/185 K, ~1.85x the measured ~10000/6100, because its conduction m_l is 0.34). Runs in $DMT_WORK/pcc_fp/epw_si12/mob_elec_k$NKF
# with links to the setup's files; nothing of the setup is modified. Usage: bash auger/epw_mob_elec.sh [NP] [NKF]
set -e
NP=${1:-16}; NKF=${2:-60}
W=$DMT_WORK/pcc_fp/epw_si12; R=$W/mob_elec_k$NKF
mkdir -p $R; cd $R
for f in crystal.fmt epwdata.fmt si.epmatwp si.ukk vmedata.fmt si_wsvec.dat selecq.fmt save si.save si.xml; do
  [ -e $W/$f ] && ln -sfn $W/$f $f
done
cat > mob.in <<EOI
&inputepw prefix='si', amass(1)=28.0855, outdir='./', dvscf_dir='./save', nbndsub=8, use_ws=.true., asr_typ='crystal',
  nk1=12, nk2=12, nk3=12, nq1=6, nq2=6, nq3=6,
  elph=.true., epwwrite=.false., epwread=.true., wannierize=.false.,
  scattering=.true., scattering_serta=.true., int_mob=.false., carrier=.true., ncarrier=1.0E13,
  iterative_bte=.true., mob_maxiter=200, nstemp=2, temps=135, 185, restart=.true., restart_step=2000,
  efermi_read=.false., fsthick=0.4, degaussw=0.0, mp_mesh_k=.true., vme='wannier',
  nkf1=$NKF, nkf2=$NKF, nkf3=$NKF, nqf1=$NKF, nqf2=$NKF, nqf3=$NKF /
EOI
export OMP_NUM_THREADS=1
mpirun --bind-to none -x OMP_NUM_THREADS -n $NP $QE_BIN/epw.x -nk $NP -in mob.in > mob.out
touch mob.done
grep -A12 -i "Mobility" mob.out | tail -40
