#!/bin/bash

# ----------------------------
# Parameter generator for scRoPE-adjusted od1 simulations (null only)
# ----------------------------

k_overdisp_list=(1 0.5 0.2)
ng_list=(30 50 100 200)
CPS_list=(400)
sig2_list=(0.01 0.05 0.1 0.5 1)
phi_list=(0.01 0.1 1 10)
lambda_s_list=(-2 0)
n_reps=500
n_cores=10

output_file="parameter_combinations_od1_scrope.txt"
rm -f "$output_file"

for k_overdisp in "${k_overdisp_list[@]}"; do
  for ng in "${ng_list[@]}"; do
    for CPS in "${CPS_list[@]}"; do
      for sig2 in "${sig2_list[@]}"; do
        for phi in "${phi_list[@]}"; do
          for lambda_s in "${lambda_s_list[@]}"; do
            effcell=0
            effsub=0
            echo "$k_overdisp $sig2 $phi $CPS $n_reps $ng $n_cores $effcell $effsub 0.05 $lambda_s" >> "$output_file"
          done
        done
      done
    done
  done
done

echo "Parameter combinations (null only) written to $output_file (\"od1 scRoPE\")."
