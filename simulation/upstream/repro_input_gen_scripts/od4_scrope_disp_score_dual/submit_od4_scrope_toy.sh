#!/bin/bash
#SBATCH -N 1
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH --time=0:30:00
#SBATCH --job-name=od4_scrope_dual_toy
#SBATCH --output=logs/toy_%j.out
#SBATCH --chdir=.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

mkdir -p logs

eval "$(conda shell.bash hook)"
conda activate fresh_r_env

PARAM_FILE="toy_params_od4_scrope.txt"
SOURCE_FILE="parameter_combinations_od4_scrope.txt"

if [ ! -f "$SOURCE_FILE" ]; then
  echo "Parameter file $SOURCE_FILE not found. Run gen_para_od4_scrope.sh first." >&2
  exit 1
fi

TOY_REPS=${TOY_REPS:-20}
TOY_LINES=${TOY_LINES:-1}
if ! [[ "$TOY_REPS" =~ ^[0-9]+$ ]] || [ "$TOY_REPS" -lt 1 ]; then
  TOY_REPS=1
fi
if ! [[ "$TOY_LINES" =~ ^[0-9]+$ ]] || [ "$TOY_LINES" -lt 1 ]; then
  TOY_LINES=1
fi

DEFAULT_CORES=${SLURM_CPUS_ON_NODE:-4}
TOY_CORES=${TOY_CORES:-$DEFAULT_CORES}
if ! [[ "$TOY_CORES" =~ ^[0-9]+$ ]] || [ "$TOY_CORES" -lt 1 ]; then
  TOY_CORES=1
fi

head -n "$TOY_LINES" "$SOURCE_FILE" \
  | awk -v reps="$TOY_REPS" -v cores="$TOY_CORES" '{ $7 = reps; $8 = cores; print }' \
  > "$PARAM_FILE"

echo "Generated toy parameter lines (reps=${TOY_REPS}, cores=${TOY_CORES}, lines=${TOY_LINES}):"
cat "$PARAM_FILE"

SIM_SCRIPT=${TOY_SIM_SCRIPT:-sim_scrope_od4.R}
if [ ! -f "$SIM_SCRIPT" ]; then
  echo "Simulation script $SIM_SCRIPT not found" >&2
  exit 1
fi

echo "Running toy simulation with $SIM_SCRIPT"
/usr/bin/time -v Rscript "$SIM_SCRIPT" "$PARAM_FILE"

conda deactivate
