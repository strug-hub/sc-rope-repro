# Repro Input Generation Scripts Manifest

This bundle contains the script inputs used to generate dual-dispersion simulation outputs under:
`<cluster_output_root>/sim_sand/out/sim_disp_dual/`

Note:
- The six dual simulation scripts (`sim_scrope_base_c400.R`, `sim_scrope_od1.R`, ..., `sim_scrope_od5.R`) include a local portability patch so quickstart runs in strict local environments with `n_cores=1` (serial backend without socket cluster).

## Scenario: base
- Expected output dir: `sim_disp_dual/sim_base_scrope_c400_dual`
- Source script dir: `<remote_project_root>/code/base_scrope_c400_disp_dual`
- Main simulation script:
  - `sim_scrope_base_c400.R` (evidence: line 497 sets `output_dir <- ... sim_disp_dual/sim_base_scrope_c400_dual`)
- Submit scripts:
  - `submit_base_scrope_c400.sh`
  - `submit_base_scrope_c400_toy.sh`
- Parameter generator script:
  - `gen_para_base_scrope_c400.sh`
- Mapping/helper scripts:
  - `create_task_mapping.sh`
  - `rerun_base_scrope_c400_lines.sh` (missing-file rerun helper)
  - `reproduce_toy_datasets_base_scrope_c400.R`
- Parameter files:
  - `parameter_combinations_base_scrope_c400.txt`
  - `toy_params_base_scrope_c400.txt`
  - `task_mapping.txt`

## Scenario: od1
- Expected output dir: `sim_disp_dual/sim_od1_scrope_dual`
- Source script dir: `<remote_project_root>/code/od1_scrope_disp_score_dual`
- Main simulation script:
  - `sim_scrope_od1.R` (evidence: line 501 sets `output_dir <- ... sim_disp_dual/sim_od1_scrope_dual`)
- Submit scripts:
  - `submit_od1_scrope.sh`
  - `submit_od1_scrope_toy.sh`
- Parameter generator script:
  - `gen_para_od1_scrope.sh`
- Mapping/helper scripts:
  - `create_task_mapping.sh`
- Parameter files:
  - `parameter_combinations_od1_scrope.txt`
  - `toy_params_od1_scrope.txt`
  - `task_mapping.txt`

## Scenario: od2
- Expected output dir: `sim_disp_dual/sim_od2_scrope_dual`
- Source script dir: `<remote_project_root>/code/od2_scrope_disp_score_dual`
- Main simulation script:
  - `sim_scrope_od2.R` (evidence: line 509 sets `output_dir <- ... sim_disp_dual/sim_od2_scrope_dual`)
- Submit scripts:
  - `submit_od2_scrope.sh`
  - `submit_od2_scrope_toy.sh`
- Parameter generator script:
  - `gen_para_od2_scrope.sh`
- Mapping/helper scripts:
  - `create_task_mapping.sh`
  - `make_toy_params.sh`
  - `run_micro_od2.sh`
- Parameter files:
  - `parameter_combinations_od2_scrope.txt`
  - `toy_params_od2_scrope.txt`
  - `micro_params_od2_scrope.txt`
  - `params_for_task_9.txt`
  - `task_mapping.txt`

## Scenario: od3
- Expected output dir: `sim_disp_dual/sim_od3_scrope_dual`
- Source script dir: `<remote_project_root>/code/od3_scrope_disp_score_dual`
- Main simulation script:
  - `sim_scrope_od3.R` (evidence: line 508 sets `output_dir <- ... sim_disp_dual/sim_od3_scrope_dual`)
- Submit scripts:
  - `submit_od3_scrope.sh`
  - `submit_od3_scrope_toy.sh`
- Parameter generator script:
  - `gen_para_od3_scrope.sh`
- Mapping/helper scripts:
  - `create_task_mapping.sh`
- Parameter files:
  - `parameter_combinations_od3_scrope.txt`
  - `toy_params_od3_scrope.txt`
  - `task_mapping.txt`

## Scenario: od4
- Expected output dir: `sim_disp_dual/sim_od4_scrope_dual`
- Source script dir: `<remote_project_root>/code/od4_scrope_disp_score_dual`
- Main simulation script:
  - `sim_scrope_od4.R` (evidence: line 507 sets `output_dir <- ... sim_disp_dual/sim_od4_scrope_dual`)
- Submit scripts:
  - `submit_od4_scrope.sh`
  - `submit_od4_scrope_toy.sh`
- Parameter generator script:
  - `gen_para_od4_scrope.sh`
- Mapping/helper scripts:
  - `create_task_mapping.sh`
- Parameter files:
  - `parameter_combinations_od4_scrope.txt`
  - `toy_params_od4_scrope.txt`
  - `task_mapping.txt`
- Additional sim script in folder:
  - `sim_scrope_od4_with_data.R` (targets non-dual `sim_disp/sim_od4_scrope`)

## Scenario: od5
- Expected output dir: `sim_disp_dual/sim_od5_scrope_dual`
- Source script dir: `<remote_project_root>/code/od5_scrope_disp_score_dual`
- Main simulation script:
  - `sim_scrope_od5.R` (evidence: line 495 sets `output_dir <- ... sim_disp_dual/sim_od5_scrope_dual`)
- Submit scripts:
  - `submit_od5_scrope.sh`
  - `submit_od5_scrope_toy.sh`
- Parameter generator script:
  - `gen_para_od5_scrope.sh`
- Mapping/helper scripts:
  - `create_task_mapping.sh`
  - `make_toy_params.sh`
- Parameter files:
  - `parameter_combinations_od5_scrope.txt`
  - `toy_params_od5_scrope.txt`
  - `task_mapping.txt`
- Additional sim script in folder:
  - `sim_scrope_od5_with_data.R` (targets non-dual `sim_disp/sim_od5_scrope`)
