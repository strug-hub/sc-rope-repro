#!/usr/bin/env bash

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TMP_DIR="${ROOT_DIR}/.quickstart_tmp"
PARAM_DIR="${TMP_DIR}/params"
RAW_OUT_ROOT="${TMP_DIR}/save_root"
RAW_SIM_OUT="${RAW_OUT_ROOT}/sim_sand/out/sim_disp_dual"
TARGET_OUT="${ROOT_DIR}/out/sim_disp_dual"

# Fast settings (override if needed)
QUICK_REPS="${QUICK_REPS:-2}"
QUICK_CORES="${QUICK_CORES:-1}"
QUICK_LINES="${QUICK_LINES:-1}"

if ! [[ "${QUICK_REPS}" =~ ^[0-9]+$ ]] || [[ "${QUICK_REPS}" -lt 1 ]]; then
  echo "QUICK_REPS must be a positive integer." >&2
  exit 1
fi
if ! [[ "${QUICK_CORES}" =~ ^[0-9]+$ ]] || [[ "${QUICK_CORES}" -lt 1 ]]; then
  echo "QUICK_CORES must be a positive integer." >&2
  exit 1
fi
if ! [[ "${QUICK_LINES}" =~ ^[0-9]+$ ]] || [[ "${QUICK_LINES}" -lt 1 ]]; then
  echo "QUICK_LINES must be a positive integer." >&2
  exit 1
fi

mkdir -p "${PARAM_DIR}" "${RAW_SIM_OUT}" "${TARGET_OUT}"

build_params() {
  local src_file="$1"
  local out_file="$2"
  local reps_col="$3"
  local cores_col="$4"
  head -n "${QUICK_LINES}" "${src_file}" \
    | awk -v reps="${QUICK_REPS}" -v cores="${QUICK_CORES}" -v rc="${reps_col}" -v cc="${cores_col}" \
      '{ $rc = reps; $cc = cores; print }' > "${out_file}"
}

run_sim() {
  local scenario_dir="$1"
  local sim_script="$2"
  local src_params="$3"
  local reps_col="$4"
  local cores_col="$5"
  local param_file="${PARAM_DIR}/${scenario_dir}.txt"
  local abs_dir="${ROOT_DIR}/upstream/repro_input_gen_scripts/${scenario_dir}"

  build_params "${abs_dir}/${src_params}" "${param_file}" "${reps_col}" "${cores_col}"
  echo "Running ${scenario_dir} quickstart params: ${param_file}"
  (
    cd "${abs_dir}"
    SIM_SAND_SAVE_ROOT="${RAW_OUT_ROOT}" Rscript "${sim_script}" "${param_file}"
  )
}

echo "Generating small quickstart simulation outputs..."
run_sim "base_scrope_c400_disp_dual" "sim_scrope_base_c400.R" "parameter_combinations_base_scrope_c400.txt" 4 6
run_sim "od1_scrope_disp_score_dual" "sim_scrope_od1.R" "parameter_combinations_od1_scrope.txt" 5 7
run_sim "od2_scrope_disp_score_dual" "sim_scrope_od2.R" "parameter_combinations_od2_scrope.txt" 6 8
run_sim "od3_scrope_disp_score_dual" "sim_scrope_od3.R" "parameter_combinations_od3_scrope.txt" 6 8
run_sim "od4_scrope_disp_score_dual" "sim_scrope_od4.R" "parameter_combinations_od4_scrope.txt" 7 8
run_sim "od5_scrope_disp_score_dual" "sim_scrope_od5.R" "parameter_combinations_od5_scrope.txt" 4 6

echo "Copying quickstart .rds outputs into ${TARGET_OUT}..."
for d in sim_base_scrope_c400_dual sim_od1_scrope_dual sim_od2_scrope_dual sim_od3_scrope_dual sim_od4_scrope_dual sim_od5_scrope_dual; do
  mkdir -p "${TARGET_OUT}/${d}"
  find "${RAW_SIM_OUT}/${d}" -maxdepth 1 -type f -name "*.rds" -exec cp -f {} "${TARGET_OUT}/${d}/" \;
done

echo "Running plotting workflow on quickstart outputs..."
"${ROOT_DIR}/scripts/run_pdf_workflow.sh"

echo "Quickstart complete."
echo "PDF outputs are in: ${ROOT_DIR}/figs/dual"
