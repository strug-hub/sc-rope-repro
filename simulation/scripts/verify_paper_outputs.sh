#!/usr/bin/env bash

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MANIFEST_PATH="${ROOT_DIR}/manifests/paper_outputs.sha256"
WRITE_REFERENCE=0

usage() {
  cat <<'EOF'
Usage:
  ./scripts/verify_paper_outputs.sh [--manifest PATH] [--write-reference]

Options:
  --manifest PATH      Manifest path to read/write (default: manifests/paper_outputs.sha256)
  --write-reference    Generate manifest from current outputs.
  -h, --help           Show this message.

Behavior:
  - Collects `type1_conditional_with_success.csv` files under `figs/dual/*/combined`.
  - Requires the two publication PDFs next to each condition:
    `main/type1_conditional_main_predictor_x.pdf` and
    `main/type1_conditional_main_predictor_z.pdf`.
  - Without `--write-reference`, compares current outputs against the manifest.
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --manifest)
      if [[ $# -lt 2 ]]; then
        echo "--manifest requires a path argument." >&2
        exit 1
      fi
      MANIFEST_PATH="$2"
      shift 2
      ;;
    --write-reference)
      WRITE_REFERENCE=1
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Unknown option: $1" >&2
      usage >&2
      exit 1
      ;;
  esac
done

hash_one() {
  local file_path="$1"
  if command -v shasum >/dev/null 2>&1; then
    shasum -a 256 "${file_path}"
  elif command -v sha256sum >/dev/null 2>&1; then
    sha256sum "${file_path}"
  else
    echo "Neither shasum nor sha256sum is available." >&2
    exit 1
  fi
}

collect_artifacts() {
  local csv_file
  local condition_dir
  local pred
  local pdf_file
  local missing=0

  csv_files=()
  while IFS= read -r csv_file; do
    csv_files+=("${csv_file}")
  done < <(find "figs/dual" -type f -name "type1_conditional_with_success.csv" | awk '/\/combined\//' | sort)
  if [[ "${#csv_files[@]}" -eq 0 ]]; then
    echo "No condition CSV files found under figs/dual." >&2
    return 1
  fi

  : > "${ARTIFACT_LIST_FILE}"
  for csv_file in "${csv_files[@]}"; do
    echo "${csv_file}" >> "${ARTIFACT_LIST_FILE}"
    condition_dir="$(dirname "${csv_file}")"
    for pred in x z; do
      pdf_file="${condition_dir}/main/type1_conditional_main_predictor_${pred}.pdf"
      if [[ ! -f "${pdf_file}" ]]; then
        echo "Missing publication PDF: ${pdf_file}" >&2
        missing=1
      else
        echo "${pdf_file}" >> "${ARTIFACT_LIST_FILE}"
      fi
    done
  done

  if [[ "${missing}" -ne 0 ]]; then
    return 1
  fi

  sort -u "${ARTIFACT_LIST_FILE}" -o "${ARTIFACT_LIST_FILE}"
  return 0
}

build_manifest() {
  local output_manifest="$1"
  : > "${output_manifest}"
  while IFS= read -r rel_path; do
    [[ -z "${rel_path}" ]] && continue
    hash_one "${rel_path}" >> "${output_manifest}"
  done < "${ARTIFACT_LIST_FILE}"
}

normalize_manifest_paths() {
  local input_manifest="$1"
  local output_paths="$2"
  sed -E 's/^[0-9a-fA-F]{64}[[:space:]]+//' "${input_manifest}" \
    | sed -E 's|^\./||' \
    | sort -u > "${output_paths}"
}

ARTIFACT_LIST_FILE="$(mktemp)"
CURRENT_MANIFEST_FILE="$(mktemp)"
CURRENT_PATHS_FILE="$(mktemp)"
REFERENCE_PATHS_FILE="$(mktemp)"
trap 'rm -f "${ARTIFACT_LIST_FILE}" "${CURRENT_MANIFEST_FILE}" "${CURRENT_PATHS_FILE}" "${REFERENCE_PATHS_FILE}"' EXIT

cd "${ROOT_DIR}"
collect_artifacts

artifact_count="$(wc -l < "${ARTIFACT_LIST_FILE}" | tr -d ' ')"
if [[ "${artifact_count}" -eq 0 ]]; then
  echo "Artifact list is empty." >&2
  exit 1
fi

if [[ "${WRITE_REFERENCE}" -eq 1 ]]; then
  mkdir -p "$(dirname "${MANIFEST_PATH}")"
  build_manifest "${MANIFEST_PATH}"
  echo "Reference manifest written: ${MANIFEST_PATH}"
  echo "Artifacts hashed: ${artifact_count}"
  exit 0
fi

if [[ ! -f "${MANIFEST_PATH}" ]]; then
  echo "Reference manifest not found: ${MANIFEST_PATH}" >&2
  echo "Create one with: ./scripts/verify_paper_outputs.sh --write-reference" >&2
  exit 1
fi

build_manifest "${CURRENT_MANIFEST_FILE}"

normalize_manifest_paths "${MANIFEST_PATH}" "${REFERENCE_PATHS_FILE}"
normalize_manifest_paths "${CURRENT_MANIFEST_FILE}" "${CURRENT_PATHS_FILE}"

if ! diff -u "${REFERENCE_PATHS_FILE}" "${CURRENT_PATHS_FILE}" >/dev/null; then
  echo "Artifact file set differs from reference manifest." >&2
  diff -u "${REFERENCE_PATHS_FILE}" "${CURRENT_PATHS_FILE}" || true
  exit 1
fi

if ! diff -u "${MANIFEST_PATH}" "${CURRENT_MANIFEST_FILE}" >/dev/null; then
  echo "Artifact hashes differ from reference manifest." >&2
  diff -u "${MANIFEST_PATH}" "${CURRENT_MANIFEST_FILE}" || true
  exit 1
fi

echo "Paper output verification passed (${artifact_count} artifacts)."
