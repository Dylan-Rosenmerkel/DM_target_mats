#!/bin/bash
# Pack latex/ into dist/DM_target_mats_overleaf.zip for Overleaf (New Project -> Upload Project; compiler pdfLaTeX, main file main.tex).
# Build products (aux/log/bbl/pdf) are excluded; figure PDFs/PNGs in latex/figures are kept.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
set -e; cd "$(dirname "$0")/../latex"; mkdir -p ../dist; rm -f ../dist/DM_target_mats_overleaf.zip
zip -qr ../dist/DM_target_mats_overleaf.zip . -x "*.aux" "*.log" "*.bbl" "*.blg" "*.out" "*.toc" "*.fls" "*.fdb_latexmk" "*.synctex.gz" "main.pdf" "parts/*.pdf" "results_summary_*.pdf" "*.xdv" "ccdarksens_integration_plan.pdf"
echo "wrote dist/DM_target_mats_overleaf.zip ($(du -h ../dist/DM_target_mats_overleaf.zip | cut -f1))"
