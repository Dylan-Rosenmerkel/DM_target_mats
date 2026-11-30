#!/bin/bash
# Copy every small result file from the container work dirs (~/work) into the repo, so nothing relevant lives only in the
# ephemeral container. Large files (.gpw, wavefunctions, QE tmp/) are NOT copied; they can be regenerated from the inputs.
# Usage: bash scripts/sync_results.sh   (then commit data/)
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
W=$DMT_WORK; R=$(cd "$(dirname "$0")/.." && pwd); B=$R/data/benchmarks; S=$R/dft/SrSn2As2/runs
cp_if() { [ -f "$1" ] && mkdir -p "$2" && cp -p "$1" "$2/"; }
# GPAW functional benchmark: results + text logs
for f in $W/benchmark/bench_*.json; do cp_if "$f" $B; done
for f in $W/benchmark/bench_*.txt $W/benchmark/bench*.log $W/benchmark/soc_table*.txt; do cp_if "$f" $B/logs/gpaw; done
for f in $W/benchmark/old_Ga_no3d/*.json; do cp_if "$f" $B/old_Ga_no3d; done
# SrCd2Sb2 chain (~/work/srcd2sb2)
for f in $W/srcd2sb2/*.json $W/srcd2sb2/*.txt $W/srcd2sb2/chain.log $W/srcd2sb2/relax.log; do cp_if "$f" $R/dft/SrCd2Sb2/runs; done
for f in $W/srcd2sb2/relax/*.json $W/srcd2sb2/relax/*.log $W/srcd2sb2/relax/chain.log; do cp_if "$f" $R/dft/SrCd2Sb2/runs/relax; done
for f in $W/srcd2sb2/r2z/*.json $W/srcd2sb2/r2z/chain.log; do cp_if "$f" $R/dft/SrCd2Sb2/runs/r2z; done
# plan E: TB09 with semicore LDA setups (records c and setups)
for f in $W/tb09_E/bench_*.json; do cp_if "$f" $B/tb09_E; done
for f in $W/tb09_E/bench_*.txt $W/tb09_E/run.log; do cp_if "$f" $B/tb09_E/logs; done
# QE fully relativistic PBE+SOC: results, inputs, outputs
for f in $W/qe_soc/qe_soc_*.json; do cp_if "$f" $B/qe_soc; done
for d in $W/qe_soc/qe_*/; do m=$(basename $d); for f in $d*.in $d*.out; do cp_if "$f" $B/qe_soc/$m; done; done
cp_if $W/qe_soc/qe_soc.log $B/qe_soc
# HSE06+SOC (QE) and G0W0 (GPAW)
for f in $W/hse/qe_hse_*.json $W/hse/hse.log; do cp_if "$f" $B/hse; done
for d in $W/hse/hse_*/; do m=$(basename $d); for f in $d*.in $d*.out; do cp_if "$f" $B/hse/$m; done; done
for f in $W/gw/g0w0_*.json $W/gw/gw.log $W/gw/*.txt; do cp_if "$f" $B/gw; done
# SrSn2As2 runs
for f in $W/zpr/*.json $W/zpr/*.yaml $W/zpr/*.txt $W/zpr/zpr.log; do cp_if "$f" $S/zpr; done
for f in $W/tb09_lines/*.json $W/tb09_lines/lines_*.txt $W/tb09_lines/lines.log; do cp_if "$f" $S/tb09; done
for f in $W/path_bands/path_*.json $W/path_bands/run.log $W/queue.log; do cp_if "$f" $S/bands; done
for f in $W/r2check/*.json $W/r2check.log $W/qe_r2scan_expt/*.in $W/qe_r2scan_expt/*.out; do cp_if "$f" $B/r2check; done
for f in $W/hse_srsn2as2/*.json $W/hse_srsn2as2/*.in $W/hse_srsn2as2/*.out $W/hse_priority.log; do cp_if "$f" $S/hse; done
for f in $W/diag_as3d/*.json $W/diag_as3d/diag.log; do cp_if "$f" $B/r2check; done
for f in $W/hse_gpaw/*.json $W/hse_gpaw/*.txt $W/hse_gpaw.log $W/hse_gpaw_smoke/*.txt; do cp_if "$f" $S/hse; done
for f in $W/tb09_grid/*.json $W/tb09_grid/*.log; do cp_if "$f" $S/tb09; done
for f in $W/elfrep/*.json $W/elfrep/*.log $W/elfrep/*.txt; do cp_if "$f" $B/elf_repro; done
for f in $W/tb09/*.json $W/tb09/*.txt $W/tb09/tb09.log; do cp_if "$f" $S/tb09; done
for f in $W/defects/*.json $W/defects/*.log $W/defects/*.txt; do cp_if "$f" $S/defects; done
# job logs of the analysis reruns
for f in $W/s8_*.log $W/s9_*.log $W/t5_scans.log $W/regen.log $W/hse_gw.log $W/soc_tb09.log; do cp_if "$f" $R/data/calculations/logs; done
echo "synced; $(cd $R && git status --short | wc -l) changed paths"
