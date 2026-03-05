#!/usr/bin/env bash

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
INPUT_ROOT="${ROOT_DIR}/out/sim_disp_dual"

required_dirs=(
  "sim_base_scrope_c400_dual"
  "sim_od1_scrope_dual"
  "sim_od2_scrope_dual"
  "sim_od3_scrope_dual"
  "sim_od4_scrope_dual"
  "sim_od5_scrope_dual"
)

missing=0

for dir_name in "${required_dirs[@]}"; do
  full_dir="${INPUT_ROOT}/${dir_name}"
  if [[ ! -d "${full_dir}" ]]; then
    echo "Missing input directory: ${full_dir}" >&2
    missing=1
    continue
  fi
  # Follow symlinked input directories as well.
  rds_count="$(find -L "${full_dir}" -maxdepth 1 -type f -name '*.rds' | wc -l | tr -d ' ')"
  if [[ "${rds_count}" == "0" ]]; then
    echo "No .rds files found in: ${full_dir}" >&2
    missing=1
  else
    echo "${dir_name}: ${rds_count} .rds files"
  fi
done

if [[ "${missing}" -ne 0 ]]; then
  exit 1
fi

echo "Input check passed."
