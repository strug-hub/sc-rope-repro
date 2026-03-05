#!/usr/bin/env bash

# Sequentially run every dual-plotting script (base + od1–od5).

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

declare -a PLOT_SCRIPTS=(
  "code/base_scrope_c400/plot_base_scrope_c400_score.R"
  "code/od1_scrope/plot_od1_scrope_dual.R"
  "code/od2_scrope/plot_od2_scrope_dual.R"
  "code/od3_scrope/plot_od3_scrope_dual.R"
  "code/od4_scrope/plot_od4_scrope_dual.R"
  "code/od5_scrope/plot_od5_scrope_dual.R"
)

for script_rel in "${PLOT_SCRIPTS[@]}"; do
  script_path="${ROOT_DIR}/${script_rel}"
  if [[ ! -f "${script_path}" ]]; then
    echo "Skipping missing script: ${script_path}" >&2
    continue
  fi
  echo "============================================================"
  echo "Running ${script_rel}"
  echo "============================================================"
  Rscript "${script_path}"
done

echo "All plotting scripts completed."
