"""Shared physics for the light-dark-matter model backends (higgs_portal, inelastic, electric_dipole, vector_absorption,
alp_absorption, fermionic_absorption). Vendored from DM_target_mats research/ldm_models (report: "Light-dark-matter models for
silicon Skipper-CCDs"); every scattering rate is the loss-function rate dR/domega ~ int dq q^3 |F|^2 Im[-1/eps(q, omega)] eta(v_min)
on the QCDark2 Si response that the qcdark2 backend also reads.

Data: Si_comp.h5 (QCDark2) from epsilon_h5=... or $CCDARK_SENS_QCDARK2_EPSILON; Si optical constants and quenching measurements are
shipped in data/; the Higgs-portal Migdal term reads Si_pDoS.dat from $CCDARK_SENS_DARKELF_DIR/data/Si (data table only)."""
