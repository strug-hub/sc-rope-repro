#!/bin/bash

# ----------------------------
# Parameter generator for scRoPE-adjusted od4 simulations (null only)
# ----------------------------

ng_list=(30 50 100 200)
CPS_list=(400)
n_reps=500
n_cores=10
p_cutoff=0.05
lambda_s_list=(-2 0)
phi_list=(0.01 0.1 1 10)
sig2_list=(0.01 0.05 0.1 0.5 1)
gamma_pairs=("0.2 0.5" "0.5 1.0" "1.0 1.5")

effcell=0
effsub=0

output_file="parameter_combinations_od4_scrope.txt"
rm -f "$output_file"

for ng in "${ng_list[@]}"; do
  for CPS in "${CPS_list[@]}"; do
    for lambda_s in "${lambda_s_list[@]}"; do
      for phi in "${phi_list[@]}"; do
        for sig2 in "${sig2_list[@]}"; do
          for gamma_pair in "${gamma_pairs[@]}"; do
            gamma_phi=$(echo "$gamma_pair" | awk '{print $1}')
            gamma_sig2=$(echo "$gamma_pair" | awk '{print $2}')
            echo "$phi $sig2 $gamma_phi $gamma_sig2 $CPS $ng $n_reps $n_cores $effcell $effsub $p_cutoff $lambda_s" >> "$output_file"
          done
        done
      done
    done
  done
done

echo "Parameter combinations (null only) written to $output_file (\"od4 scRoPE\")."
