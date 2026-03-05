#!/usr/bin/env bash

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT_DIR}"

./scripts/check_inputs.sh

echo "Step 1/2: generating dual combined outputs (PDF + CSV)..."
bash code/scripts/run_all_scrope_dual_plots.sh

echo "Step 2/2: generating publication-ready main PDF panels..."
Rscript code/scripts/plot_main_scrope_dual_type1.R

echo "Done. Outputs are under ${ROOT_DIR}/figs/dual."
