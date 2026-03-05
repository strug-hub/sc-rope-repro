#!/bin/bash

# ----------------------------
# Parameter generator for scRoPE-adjusted od3 simulations (null only)
# ----------------------------

ng_list=(30 50 100 200)
CPS_list=(400)
n_reps=500
n_cores=10
p_cutoff=0.05
lambda_s_list=(-2 0)

sig2_min=0.01
sig2_max=1
phi_fixed=1
sig2_fixed=0.1
phi_min=0.01
phi_max=10
sig2_vary_min=0.01
sig2_vary_max=1
phi_vary_min=0.01
phi_vary_max=10

output_file="parameter_combinations_od3_scrope.txt"
rm -f "$output_file"

effcell=0
effsub=0

# Scenario 1: vary sig2, fix phi
for ng in "${ng_list[@]}"; do
  for CPS in "${CPS_list[@]}"; do
    for lambda_s in "${lambda_s_list[@]}"; do
      echo "$sig2_min $sig2_max $phi_fixed $phi_fixed $CPS $n_reps $ng $n_cores $effcell $effsub $p_cutoff $lambda_s" >> "$output_file"
    done
  done
done

# Scenario 2: vary phi, fix sig2
for ng in "${ng_list[@]}"; do
  for CPS in "${CPS_list[@]}"; do
    for lambda_s in "${lambda_s_list[@]}"; do
      echo "$sig2_fixed $sig2_fixed $phi_min $phi_max $CPS $n_reps $ng $n_cores $effcell $effsub $p_cutoff $lambda_s" >> "$output_file"
    done
  done
done

# Scenario 3: vary both
for ng in "${ng_list[@]}"; do
  for CPS in "${CPS_list[@]}"; do
    for lambda_s in "${lambda_s_list[@]}"; do
      echo "$sig2_vary_min $sig2_vary_max $phi_vary_min $phi_vary_max $CPS $n_reps $ng $n_cores $effcell $effsub $p_cutoff $lambda_s" >> "$output_file"
    done
  done
done

echo "Parameter combinations (null only) written to $output_file (\"od3 scRoPE\")."
