#!/bin/bash
# Reproduce every table and figure in the paper and its Supplementary Material from the simulation output.
#
#   LAI_RUNS=/path/to/simulation/output ./reproduce.sh
#
# LAI_RUNS  folder holding main/, profiles/ and the sensitivity blocks (default: output/ in this folder,
#           where scripts/run_main.R and scripts/run_cloud_blocks.R write them).
# QUICK=1   a fast end-to-end check (3 bootstrap replicates, 120 scenarios). It writes to analysis/output_quick/,
#           never over the paper's tables, and its numbers do not match the paper.
#
# Tables go to analysis/output/tables/ and figures to analysis/output/figures/.
# Needs R with mgcv, Matrix and ggplot2, and Python 3 with matplotlib (for Figure 1).
# Stop at the first error; run from this script's folder (the repository root).
set -euo pipefail
cd "$(dirname "$0")"
# Output folder: analysis/output_quick for the quick check, otherwise analysis/output.
if [ "${QUICK:-0}" = "1" ]; then export LAI_OUT="analysis/output_quick"; else export LAI_OUT="analysis/output"; fi
export LAI_RUNS="${LAI_RUNS:-output}"
# Tables and Figures 2-4, S1-S4 (R), then Figure 1, the model diagram (Python).
Rscript analysis/reproduce.R
python3 analysis/fig_model.py "$LAI_OUT/figures/fig_model.png"
echo "Done: tables in $LAI_OUT/tables, figures in $LAI_OUT/figures"
