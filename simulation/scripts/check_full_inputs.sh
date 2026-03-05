#!/usr/bin/env bash

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
INPUT_ROOT="${ROOT_DIR}/out/sim_disp_dual"

scenario_rows=(
  "sim_base_scrope_c400_dual|upstream/repro_input_gen_scripts/base_scrope_c400_disp_dual/parameter_combinations_base_scrope_c400.txt"
  "sim_od1_scrope_dual|upstream/repro_input_gen_scripts/od1_scrope_disp_score_dual/parameter_combinations_od1_scrope.txt"
  "sim_od2_scrope_dual|upstream/repro_input_gen_scripts/od2_scrope_disp_score_dual/parameter_combinations_od2_scrope.txt"
  "sim_od3_scrope_dual|upstream/repro_input_gen_scripts/od3_scrope_disp_score_dual/parameter_combinations_od3_scrope.txt"
  "sim_od4_scrope_dual|upstream/repro_input_gen_scripts/od4_scrope_disp_score_dual/parameter_combinations_od4_scrope.txt"
  "sim_od5_scrope_dual|upstream/repro_input_gen_scripts/od5_scrope_disp_score_dual/parameter_combinations_od5_scrope.txt"
)

failed=0

echo "Checking full-scale simulation inputs in ${INPUT_ROOT}"

for row in "${scenario_rows[@]}"; do
  IFS="|" read -r scenario_dir param_rel_path <<< "${row}"
  param_path="${ROOT_DIR}/${param_rel_path}"
  full_dir="${INPUT_ROOT}/${scenario_dir}"

  if [[ ! -f "${param_path}" ]]; then
    echo "Missing parameter file: ${param_path}" >&2
    failed=1
    continue
  fi

  expected_count="$(awk 'NF {count++} END {print count + 0}' "${param_path}")"
  if [[ "${expected_count}" -le 0 ]]; then
    echo "Parameter file has no valid lines: ${param_path}" >&2
    failed=1
    continue
  fi

  if [[ ! -d "${full_dir}" ]]; then
    echo "Missing input directory: ${full_dir}" >&2
    failed=1
    continue
  fi

  actual_count="$(find -L "${full_dir}" -maxdepth 1 -type f -name "*.rds" | wc -l | tr -d ' ')"

  if [[ "${actual_count}" -ne "${expected_count}" ]]; then
    echo "${scenario_dir}: count mismatch (found ${actual_count}, expected ${expected_count})" >&2
    failed=1
  else
    echo "${scenario_dir}: ${actual_count}/${expected_count} .rds files (OK)"
  fi
done

if [[ "${failed}" -ne 0 ]]; then
  echo "Full input check failed." >&2
  exit 1
fi

echo "Full input check passed."
