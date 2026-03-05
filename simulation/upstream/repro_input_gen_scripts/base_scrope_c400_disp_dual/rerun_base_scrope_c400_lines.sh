#!/bin/bash
# Re-run the toy-style base scRoPE (CPS=400) simulation locally
# so that parameter rows 1 and 3 reproduce the earlier extreme values.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$SCRIPT_DIR"

SOURCE_FILE="$PROJECT_DIR/parameter_combinations_base_scrope_c400.txt"
TEMP_PARAM_FILE="$PROJECT_DIR/debug_params_base_scrope_c400.txt"
RESULT_ROOT="${SIM_DISP_DUAL_BASE_DIR:-$PROJECT_DIR/sim_sand/out/sim_disp_dual/sim_base_scrope_c400_dual}"

if [ ! -f "$SOURCE_FILE" ]; then
  echo "Parameter grid $SOURCE_FILE not found. Run gen_para_base_scrope_c400.sh first." >&2
  exit 1
fi

mkdir -p "$PROJECT_DIR/logs"

HEAD_LINES=3

head -n "$HEAD_LINES" "$SOURCE_FILE" \
  | awk '{ $4 = 20; $6 = 3; print }' \
  > "$TEMP_PARAM_FILE"

eval "$(conda shell.bash hook)"
conda activate fresh_r_env >/dev/null

/usr/bin/time -v Rscript "$PROJECT_DIR/sim_scrope_base_c400.R" "$TEMP_PARAM_FILE"

conda deactivate >/dev/null

format_num() {
  printf '%s' "$1" | sed 's/-/neg/g; s/\./p/g'
}

for line_no in 1 3; do
  read -r sig2 phi CPS n_reps ng n_cores effcell effsub p_cutoff lambda_s < <(sed -n "${line_no}p" "$TEMP_PARAM_FILE")
  sig2_tag=$(format_num "$sig2")
  phi_tag=$(format_num "$phi")
  CPS_tag=$(format_num "$CPS")
  ng_tag=$(format_num "$ng")
  effcell_tag=$(format_num "$effcell")
  effsub_tag=$(format_num "$effsub")
  p_tag=$(format_num "$p_cutoff")
  lambda_tag=$(format_num "$lambda_s")

out_file="$RESULT_ROOT/scrope_dual_base_c400_sig2_${sig2_tag}_phi_${phi_tag}_CPS_${CPS_tag}_ng_${ng_tag}_effcell_${effcell_tag}_effsub_${effsub_tag}_pcutoff_${p_tag}_lambda_${lambda_tag}.rds"

  if [ -f "$out_file" ]; then
    echo "Line ${line_no} results saved to: $out_file"
  else
    echo "Warning: expected output for line ${line_no} not found: $out_file" >&2
  fi
done

echo "Replicate-level seeds remain deterministic. Load the .rds files above to inspect the extreme cases."
