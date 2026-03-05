#!/bin/bash
#SBATCH --array=1-1%20   # override with: sbatch --array=1-$(wc -l < task_mapping.txt)%20 submit_base_scrope_c400.sh
#SBATCH -N 1
#SBATCH -c 10
#SBATCH --mem=32G
#SBATCH --time=2-00:00:00
#SBATCH --job-name=base_scrope_c400_dual
#SBATCH --output=logs/job_%A_%a.out
#SBATCH --chdir=.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

mkdir -p logs

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

eval "$(conda shell.bash hook)"
conda activate fresh_r_env

TASK_ID=$SLURM_ARRAY_TASK_ID
read _ START_LINE END_LINE < <(awk -v id=$TASK_ID '$1 == id {print $0}' task_mapping.txt)

if [ -z "${START_LINE:-}" ] || [ -z "${END_LINE:-}" ]; then
  echo "Could not find start and end lines for task ID $TASK_ID" >&2
  exit 1
fi

echo "Processing parameter combinations from line $START_LINE to $END_LINE"

PARAM_FILE="parameter_combinations_base_scrope_c400.txt"
TASK_PARAM_FILE="params_for_task_${TASK_ID}.txt"
sed -n "${START_LINE},${END_LINE}p" "$PARAM_FILE" > "$TASK_PARAM_FILE"

/usr/bin/time -v Rscript sim_scrope_base_c400.R "$TASK_PARAM_FILE"

rm -f "$TASK_PARAM_FILE"

conda deactivate
