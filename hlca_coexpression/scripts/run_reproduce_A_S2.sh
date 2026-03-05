#!/usr/bin/env bash
set -euo pipefail

CONFIG_PATH="config/paths.yml"
ANALYSIS_PATH="config/analysis.yml"
NCORE_OVERRIDE=""
SKIP_EXTRACT=0
SKIP_QC=0
SKIP_COEX=0
SKIP_MANUSCRIPT=0
COEX_RESUME="true"
COEX_OVERWRITE="false"
EXTRACT_OVERWRITE=0
ORIG_CWD="$(pwd)"

usage() {
  cat <<'EOF'
Reproduce manuscript co-expression outputs for model A_S2 (paired with A2).

Usage:
  bash scripts/run_reproduce_A_S2.sh [options]

Options:
  --config PATH            Path to paths.yml (default: config/paths.yml)
  --analysis PATH          Path to analysis config (default: config/analysis.yml)
  --ncore N                Override co-expression cores for 02_coexpression_scrope_A2S2.R
  --skip-extract           Skip raw-count extraction stage
  --skip-qc                Skip QC stage
  --skip-coex              Skip A2/A_S2 co-expression stage
  --skip-manuscript        Skip manuscript-output stage
  --extract-overwrite      Force overwrite for extracted raw-count h5ad
  --coex-resume BOOL       Resume partial A2/A_S2 outputs (default: true)
  --coex-overwrite BOOL    Overwrite completed A2/A_S2 outputs (default: false)
  -h, --help               Show this help

Examples:
  bash scripts/run_reproduce_A_S2.sh
  bash scripts/run_reproduce_A_S2.sh --config config/paths.yml --ncore 4
  bash scripts/run_reproduce_A_S2.sh --skip-extract --skip-qc --ncore 4
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --config)
      CONFIG_PATH="${2:?Missing value for --config}"
      shift 2
      ;;
    --analysis)
      ANALYSIS_PATH="${2:?Missing value for --analysis}"
      shift 2
      ;;
    --ncore)
      NCORE_OVERRIDE="${2:?Missing value for --ncore}"
      shift 2
      ;;
    --skip-extract)
      SKIP_EXTRACT=1
      shift
      ;;
    --skip-qc)
      SKIP_QC=1
      shift
      ;;
    --skip-coex)
      SKIP_COEX=1
      shift
      ;;
    --skip-manuscript)
      SKIP_MANUSCRIPT=1
      shift
      ;;
    --extract-overwrite)
      EXTRACT_OVERWRITE=1
      shift
      ;;
    --coex-resume)
      COEX_RESUME="${2:?Missing value for --coex-resume}"
      shift 2
      ;;
    --coex-overwrite)
      COEX_OVERWRITE="${2:?Missing value for --coex-overwrite}"
      shift 2
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Unknown argument: $1" >&2
      usage >&2
      exit 1
      ;;
  esac
done

abspath() {
  case "$1" in
    /*) printf '%s\n' "$1" ;;
    *) printf '%s/%s\n' "${ORIG_CWD}" "$1" ;;
  esac
}

CONFIG_PATH="$(abspath "${CONFIG_PATH}")"
ANALYSIS_PATH="$(abspath "${ANALYSIS_PATH}")"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${REPO_DIR}"

if [[ ! -f "${CONFIG_PATH}" ]]; then
  echo "Missing config file: ${CONFIG_PATH}" >&2
  exit 1
fi
if [[ ! -f "${ANALYSIS_PATH}" ]]; then
  echo "Missing analysis file: ${ANALYSIS_PATH}" >&2
  exit 1
fi

mkdir -p out/logs
LOG_PREFIX="out/logs/reproduce_A_S2"

echo "Reproducing manuscript outputs under out/co-ex/A_S2"
echo "Repo: ${REPO_DIR}"
echo "Config: ${CONFIG_PATH}"
echo "Analysis: ${ANALYSIS_PATH}"

if [[ "${SKIP_EXTRACT}" -eq 0 ]]; then
  extract_cmd=(python3 scripts/00_extract_raw_counts.py --config "${CONFIG_PATH}")
  if [[ "${EXTRACT_OVERWRITE}" -eq 1 ]]; then
    extract_cmd+=(--overwrite)
  fi
  "${extract_cmd[@]}" 2>&1 | tee "${LOG_PREFIX}_00_extract_raw_counts.log"
else
  echo "Skipping stage 00 (extract raw counts)."
fi

if [[ "${SKIP_QC}" -eq 0 ]]; then
  Rscript scripts/01_qc.R --config "${CONFIG_PATH}" --analysis "${ANALYSIS_PATH}" \
    2>&1 | tee "${LOG_PREFIX}_01_qc.log"
else
  echo "Skipping stage 01 (QC)."
fi

if [[ "${SKIP_COEX}" -eq 0 ]]; then
  coex_cmd=(
    Rscript scripts/02_coexpression_scrope_A2S2.R
    --config "${CONFIG_PATH}"
    --analysis "${ANALYSIS_PATH}"
    --resume "${COEX_RESUME}"
    --overwrite "${COEX_OVERWRITE}"
  )
  if [[ -n "${NCORE_OVERRIDE}" ]]; then
    coex_cmd+=(--ncore "${NCORE_OVERRIDE}")
  fi
  "${coex_cmd[@]}" 2>&1 | tee "${LOG_PREFIX}_02_coexpression_A2_AS2.log"
else
  echo "Skipping stage 02 (A2/A_S2 co-expression)."
fi

if [[ "${SKIP_MANUSCRIPT}" -eq 0 ]]; then
  Rscript scripts/03_manuscript_outputs.R \
    --config "${CONFIG_PATH}" \
    --analysis "${ANALYSIS_PATH}" \
    --naive-model A2 \
    --robust-model A_S2 \
    --out-subdir co-ex/A_S2 \
    2>&1 | tee "${LOG_PREFIX}_03_manuscript_outputs_A_S2.log"
else
  echo "Skipping stage 03 (manuscript outputs)."
fi

Rscript scripts/validate_A_S2_outputs.R --config "${CONFIG_PATH}" --analysis "${ANALYSIS_PATH}" \
  2>&1 | tee "${LOG_PREFIX}_validate_A_S2.log"

echo "A_S2 reproduction pipeline finished."
