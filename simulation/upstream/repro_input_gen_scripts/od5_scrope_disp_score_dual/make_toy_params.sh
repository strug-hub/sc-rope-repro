#!/bin/bash

PARAM_FILE="parameter_combinations_od5_scrope.txt"
TOY_FILE="toy_params_od5_scrope.txt"
NUM_LINES=${1:-5}

if [ ! -f "$PARAM_FILE" ]; then
  echo "Parameter file $PARAM_FILE not found. Please run gen_para_od5_scrope.sh first." >&2
  exit 1
fi

head -n "$NUM_LINES" "$PARAM_FILE" | \
  awk '{ $4 = 20; $6 = 4; print }' > "$TOY_FILE"

echo "Toy parameter file written to $TOY_FILE (n_reps set to 20, n_cores to 4)."
