# Collection vs operating temperature and back-layer doping (2026-12-16)

Pipeline: auger/run_auger_ctn.sh (C(T,n) map, 25 points) -> ctn_fit.py (smooth C(T,n) x Coulomb enhancement, auger/coulomb_enh.py)
-> pcc_vs_T.py (mobility, gap narrowing, statistics, contact all at T; profile = default x 0.5/1/2) -> fig_vs_T.py.
Mobility / BGN at 100-300 K: results/hole_mobility_fp_mott_Tscan.json, results/bgn_rpa_Tscan.json.

why_T.py (law 'anch', 50 % depth from 1.08 um at 135 K): colder 100 K -> 1.47, warmer 300 K -> 0.80.
Push/pull balance in kT units (gap-narrowing pull fixed in meV, stronger relative to kT when cold) dominates:
D-fixed check (mobility x T0/T): 135->100 K 50 % at 1.43, 135->300 K 0.80 (hard-coded in fig_vs_T.py).
Then D = mu kT; mobility, gap-narrowing table and Auger are smaller and partly cancel.
Bug fixed: pcc_vs_T.run restored the import-time tables (jellium BGN) for later callers; now restores the current ones.

## Dec 16 evening: Lindhard screening of the Coulomb enhancement
- auger/coulomb_lindhard.py -> results/coulomb_enh_lindhard.json (q-dependent finite-T RPA screening instead of Thomas-Fermi).
- ctn_fit.g / laws take src='tf' (default) or 'lindhard' (env CE_SRC). New law anch_ee = 2.8e-31 x calc(T)/calc(300 K) with g_eh g_ee.
- fold135_lind.py -> curves_135_lind.npz; Fe-55 fold FIT_TAG _t135lind_bs (log ~/work/dmt_fppcc/logs/fold_135lind.log), chi2/103:
  default 248 | calc x g_eh TF 201 | calc x g_eh Lindhard 185 | calc x g_eh g_ee TF 315 / Lindhard 301 | 300 K-anchored eeh Lindhard 209.
  C(135 K, 1e19): g_eh-only Lindhard 2.1e-31 (TF 1.6e-31); with e-e repulsion 0.86e-31. The data want ~2e-31: the e-e factor
  applied to the whole rate over-corrects (it is a lower bound on the enhancement).
