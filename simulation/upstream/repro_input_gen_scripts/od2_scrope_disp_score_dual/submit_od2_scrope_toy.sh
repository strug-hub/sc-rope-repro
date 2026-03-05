#!/bin/bash
#SBATCH -N 1
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH --time=0:20:00
#SBATCH --job-name=od2_scrope_dual_toy
#SBATCH --output=logs/toy_%j.out
#SBATCH --chdir=.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

mkdir -p logs

eval "$(conda shell.bash hook)"
conda activate fresh_r_env

PARAM_FILE="toy_params_od2_scrope.txt"
SOURCE_FILE="parameter_combinations_od2_scrope.txt"

if [ ! -f "$SOURCE_FILE" ]; then
  echo "Parameter file $SOURCE_FILE not found. Run gen_para_od2_scrope.sh first." >&2
  exit 1
fi

TOY_REPS=${TOY_REPS:-20}
TOY_LINES=${TOY_LINES:-1}
if [ "$TOY_REPS" -lt 1 ]; then
  TOY_REPS=1
fi
if [ "$TOY_LINES" -lt 1 ]; then
  TOY_LINES=1
fi

DEFAULT_CORES=${SLURM_CPUS_ON_NODE:-4}
TOY_CORES=${TOY_CORES:-$DEFAULT_CORES}
if [ "$TOY_CORES" -lt 1 ]; then
  TOY_CORES=1
fi

head -n "$TOY_LINES" "$SOURCE_FILE" \
  | awk -v reps="$TOY_REPS" -v cores="$TOY_CORES" '{ $6 = reps; $8 = cores; print }' \
  > "$PARAM_FILE"

echo "Generated toy parameter line (reps=${TOY_REPS}, cores=${TOY_CORES}):"
cat "$PARAM_FILE"

/usr/bin/time -v Rscript sim_scrope_od2.R "$PARAM_FILE"

conda deactivate
