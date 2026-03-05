# sc-RoPE Manuscript Simulation Repro

This is a standalone reproducibility repo for the manuscript:

"sc-RoPE: Robust inference for multi-donor single-cell RNA-sequencing analysis".

It contains both:

1. Upstream SLURM simulation scripts that generate the dual simulation outputs.
2. Local plotting scripts that regenerate publication-ready PDF figures.

This repo supports two use cases:

1. Fast demo run (small toy simulations) to learn workflow quickly.
2. Full-scale reproduction for manuscript-level results.

The main figure outputs are regenerated under:

- `figs/dual/base/combined`
- `figs/dual/od1/combined`
- `figs/dual/od2/combined`
- `figs/dual/od3/combined`
- `figs/dual/od4/combined`
- `figs/dual/od5/combined`

## Start here: quick demo (recommended)

Run a small local demo first (tiny toy simulations + plotting):

```bash
./scripts/run_quickstart_demo.sh
```

Optional tuning:

```bash
QUICK_REPS=2 QUICK_CORES=1 QUICK_LINES=1 ./scripts/run_quickstart_demo.sh
```

What this does:

1. Generates minimal `.rds` inputs for base + od1-od5 using upstream simulation scripts.
2. Copies those demo `.rds` files into `out/sim_disp_dual/sim_*_dual/`.
3. Runs the full local plotting pipeline to produce PDF outputs under `figs/dual/`.

Notes:

- This is for workflow validation, not exact manuscript numbers.
- Temporary generation files are written under `.quickstart_tmp/`.
- Keep `QUICK_CORES=1` if your environment restricts local parallel sockets.

## Repo layout

- `upstream/repro_input_gen_scripts/`
  - Copied from remote SLURM environment.
  - Includes `MANIFEST.md` and `CHECKSUMS.sha256`.
  - Contains scenario script folders:
    - `base_scrope_c400_disp_dual`
    - `od1_scrope_disp_score_dual`
    - `od2_scrope_disp_score_dual`
    - `od3_scrope_disp_score_dual`
    - `od4_scrope_disp_score_dual`
    - `od5_scrope_disp_score_dual`
- `out/sim_disp_dual/`
  - Local copy of downloaded `.rds` simulation outputs used by plotting scripts.
- `code/`
  - Plotting scripts used to regenerate figures.
- `scripts/`
  - `run_quickstart_demo.sh`: tiny local simulation + plotting demo.
  - `check_inputs.sh`: minimal input presence check (quick/demo use).
  - `check_full_inputs.sh`: strict full-scale `.rds` count validation.
  - `run_pdf_workflow.sh`: end-to-end local plotting runner.
  - `verify_paper_outputs.sh`: hash-based paper artifact verification.
- `manifests/`
  - Stores reference checksums (for example, `paper_outputs.sha256`).

## Upstream simulation generation mapping

The recovered simulation scripts write to these dual output folders:

- `base`: `upstream/repro_input_gen_scripts/base_scrope_c400_disp_dual/sim_scrope_base_c400.R` (line 497)
- `od1`: `upstream/repro_input_gen_scripts/od1_scrope_disp_score_dual/sim_scrope_od1.R` (line 501)
- `od2`: `upstream/repro_input_gen_scripts/od2_scrope_disp_score_dual/sim_scrope_od2.R` (line 509)
- `od3`: `upstream/repro_input_gen_scripts/od3_scrope_disp_score_dual/sim_scrope_od3.R` (line 508)
- `od4`: `upstream/repro_input_gen_scripts/od4_scrope_disp_score_dual/sim_scrope_od4.R` (line 507)
- `od5`: `upstream/repro_input_gen_scripts/od5_scrope_disp_score_dual/sim_scrope_od5.R` (line 495)

Each script sets:

- `output_dir <- file.path(save_root, "sim_sand", "out", "sim_disp_dual", "sim_*_dual")`

and targets remote storage under:

- `<cluster_output_root>/sim_sand/out/sim_disp_dual/`

## End-to-end workflow

This section describes the full manuscript-scale path.

### Stage 1 (remote SLURM): generate simulation outputs

Use the scenario scripts in `upstream/repro_input_gen_scripts/*` to generate:

- `sim_base_scrope_c400_dual`
- `sim_od1_scrope_dual`
- `sim_od2_scrope_dual`
- `sim_od3_scrope_dual`
- `sim_od4_scrope_dual`
- `sim_od5_scrope_dual`

Before submitting jobs on SLURM:

- Set output root:
  - `export SIM_SAND_SAVE_ROOT=/path/to/output_root`
- Optional task granularity:
  - `export LINES_PER_TASK=20`

Run these exact commands per scenario:

```bash
# base
cd upstream/repro_input_gen_scripts/base_scrope_c400_disp_dual
bash gen_para_base_scrope_c400.sh
bash create_task_mapping.sh
sbatch --export=ALL,SIM_SAND_SAVE_ROOT="${SIM_SAND_SAVE_ROOT}" \
  --array=1-$(wc -l < task_mapping.txt)%20 submit_base_scrope_c400.sh

# od1
cd ../od1_scrope_disp_score_dual
bash gen_para_od1_scrope.sh
bash create_task_mapping.sh
sbatch --export=ALL,SIM_SAND_SAVE_ROOT="${SIM_SAND_SAVE_ROOT}" \
  --array=1-$(wc -l < task_mapping.txt)%20 submit_od1_scrope.sh

# od2
cd ../od2_scrope_disp_score_dual
bash gen_para_od2_scrope.sh
bash create_task_mapping.sh
sbatch --export=ALL,SIM_SAND_SAVE_ROOT="${SIM_SAND_SAVE_ROOT}" \
  --array=1-$(wc -l < task_mapping.txt)%20 submit_od2_scrope.sh

# od3
cd ../od3_scrope_disp_score_dual
bash gen_para_od3_scrope.sh
bash create_task_mapping.sh
sbatch --export=ALL,SIM_SAND_SAVE_ROOT="${SIM_SAND_SAVE_ROOT}" \
  --array=1-$(wc -l < task_mapping.txt)%20 submit_od3_scrope.sh

# od4
cd ../od4_scrope_disp_score_dual
bash gen_para_od4_scrope.sh
bash create_task_mapping.sh
sbatch --export=ALL,SIM_SAND_SAVE_ROOT="${SIM_SAND_SAVE_ROOT}" \
  --array=1-$(wc -l < task_mapping.txt)%20 submit_od4_scrope.sh

# od5
cd ../od5_scrope_disp_score_dual
bash gen_para_od5_scrope.sh
bash create_task_mapping.sh
sbatch --export=ALL,SIM_SAND_SAVE_ROOT="${SIM_SAND_SAVE_ROOT}" \
  --array=1-$(wc -l < task_mapping.txt)%20 submit_od5_scrope.sh
```

### Stage 2 (download): copy outputs to local repo

Place downloaded results under:

- `out/sim_disp_dual/sim_base_scrope_c400_dual/*.rds`
- `out/sim_disp_dual/sim_od1_scrope_dual/*.rds`
- `out/sim_disp_dual/sim_od2_scrope_dual/*.rds`
- `out/sim_disp_dual/sim_od3_scrope_dual/*.rds`
- `out/sim_disp_dual/sim_od4_scrope_dual/*.rds`
- `out/sim_disp_dual/sim_od5_scrope_dual/*.rds`

Validate that full-scale input counts match the upstream parameter grids:

```bash
./scripts/check_full_inputs.sh
```

### Stage 3 (local): regenerate publication PDFs

The local PDF workflow is two-step:

1. Run dual plotting scripts (base + od1-od5) from `code/scripts/run_all_scrope_dual_plots.sh`.
   - These scripts read `out/sim_disp_dual/sim_*_dual/*.rds`.
   - They write combined/scenario CSVs and PDF plots under `figs/dual/*`.
2. Run `code/scripts/plot_main_scrope_dual_type1.R`.
   - This reads `type1_conditional_with_success.csv` from each `figs/dual/*/combined/...` folder.
   - It writes publication-style PDFs to `.../main/type1_conditional_main_predictor_{x,z}.pdf`.

Run the local pipeline:

```bash
./scripts/run_pdf_workflow.sh
```

Reference-manifest workflow for strict reproducibility checks:

```bash
# One-time: after canonical full-scale run
./scripts/verify_paper_outputs.sh --write-reference

# Future reruns: verify exact match against committed manifest
./scripts/verify_paper_outputs.sh
```

## Dependencies

R packages used by plotting scripts:

- `dplyr`
- `tidyr`
- `purrr`
- `stringr`
- `readr`
- `ggplot2`

Additional R packages used by upstream simulation scripts:

- `scRoPE`
- `Matrix`
- `doParallel`
- `doRNG`
- `foreach`

## Run

For full paper-figure plotting from existing `out/sim_disp_dual/*.rds` inputs:

```bash
./scripts/run_pdf_workflow.sh
```

## Output

Generated PDFs appear under `figs/dual/*/combined/**` including `main/` publication-ready panels.

## License

This repository is released under the GNU General Public License v2.0 (GPL-2.0).
