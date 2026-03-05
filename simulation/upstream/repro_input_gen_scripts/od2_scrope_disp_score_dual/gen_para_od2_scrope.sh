#!/bin/bash

# ----------------------------
# Parameter generator for scRoPE-adjusted od2 simulations (null only)
# ----------------------------

ng_list=(30 50 100 200)
CPS_list=(400)
sigma_list=(0.5 1 2)
sig2_list=(0.01 0.05 0.1 0.5 1)
phi_list=(0.01 0.1 1 10)
lambda_s_list=(-2 0)
n_reps=500
n_cores=10
p_cutoff=0.05

output_file="parameter_combinations_od2_scrope.txt"
rm -f "$output_file"

for sigma in "${sigma_list[@]}"; do
  sigma_u="$sigma"
  sigma_v="$sigma"
  for sig2 in "${sig2_list[@]}"; do
    for phi in "${phi_list[@]}"; do
      for ng in "${ng_list[@]}"; do
        for CPS in "${CPS_list[@]}"; do
          for lambda_s in "${lambda_s_list[@]}"; do
            effcell=0
            effsub=0
            echo "$sigma_u $sigma_v $sig2 $phi $CPS $n_reps $ng $n_cores $effcell $effsub $p_cutoff $lambda_s" >> "$output_file"
          done
        done
      done
    done
  done
done

echo "Parameter combinations (null only) written to $output_file (\"od2 scRoPE\")."
