#!/bin/bash
# Quick runtime/memory probe for od2 scRoPE simulation
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PARAM_FILE="${SCRIPT_DIR}/micro_params_od2_scrope.txt"
ORIG_FILE="${SCRIPT_DIR}/parameter_combinations_od2_scrope.txt"

if [ ! -f "$ORIG_FILE" ]; then
  echo "Missing $ORIG_FILE. Run gen_para_od2_scrope.sh first." >&2
  exit 1
fi

# Build a single-parameter micro file (n_reps=1, n_cores=1)
head -n 1 "$ORIG_FILE" \
  | awk '{ $6 = 1; $8 = 1; print }' > "$PARAM_FILE"

cat <<INFO
Created micro parameter file:
$(cat "$PARAM_FILE")
INFO

# Ensure the R environment is active (optional)
if command -v conda >/dev/null 2>&1; then
  eval "$(conda shell.bash hook)"
  conda activate fresh_r_env >/dev/null 2>&1 || true
fi

echo "Running micro benchmark via /usr/bin/time -v ..."
/usr/bin/time -v Rscript "$SCRIPT_DIR/sim_scrope_od2.R" "$PARAM_FILE"
