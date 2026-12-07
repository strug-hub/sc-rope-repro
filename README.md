# sc-RoPE simulations and Human Lung Cell Atlas analysis

This repository accompanies *sc-RoPE: Robust inference for multi-donor single-cell RNA-sequencing analysis*. It contains the simulation study and the analysis of co-expression between CFTR and candidate modifier genes in the Human Lung Cell Atlas (HLCA). Both workflows use version 0.4.1 of the [scRoPE R package](https://github.com/strug-hub/scRoPE/tree/v0.4.1).

## Get started

- **Simulations.** From the top of the checkout, run `cd simulation`. The first example generates two datasets and fits two models to each. A second example shows how the same four fresh fits produce a Table S2 row and a Figure S2B point. [Simulation setup and commands](simulation/README.md) · [Worked figure and table example](simulation/docs/from-fits-to-displays.md)
- **HLCA.** From the top of the checkout, run `cd hlca_coexpression`. To inspect the results quickly, use the saved fits to regenerate the figures, tables and workbook. To fit the models yourself, start with the public H5AD and follow the primary analysis for all 49 eligible gene–cell-type pairs. [Regenerate the displays](hlca_coexpression/README.md#paper-results) · [Run from the public data](hlca_coexpression/README.md#run-the-primary-analysis)

Each workflow has its own package versions and installation instructions. You can run either one independently.

## Linux and macOS

The fitting workflows use R 4.5.2 and source builds of scRoPE 0.4.1. For the HLCA analysis use Python 3.13. On Linux, install a C/C++ and Fortran toolchain and the system libraries needed by the locked R packages. Simulation figures can use Liberation Sans or DejaVu Sans. Table S9 records timings and peak memory on the machine that runs it. Its published measurements were made on macOS. [Simulation setup](simulation/README.md#run-a-first-example) · [HLCA setup](hlca_coexpression/README.md#run-the-primary-analysis) · [Timing and memory](simulation/benchmark/README.md)

The original simulation study included Linux runs. The combined workflows were checked on macOS. An on-demand Ubuntu 24.04 workflow rebuilds both sets of displays from saved results and checks the Linux memory measurement. Choose `all` to also fit one Table S12 dataset and compare both contrasts with the paper, or `reports-only` to skip that fit. A full refit of the public HLCA dataset on Linux remains unverified. [Ubuntu workflow](.github/workflows/linux.yml)

## Find a paper result

| Paper result | What it covers | Where to start |
|---|---|---|
| Figures 1–3 | Simulation settings, null rejection and detection | [Figure commands](simulation/README.md#reproduce-a-paper-result) |
| Figure 4 and Table 1 | Primary CFTR associations and estimates for alveolar type 2 cells | [HLCA figures and tables](hlca_coexpression/README.md#paper-results) |
| Figures S1–S5 and Tables S2–S8 | Calibration, precision, method comparisons and test availability | [From fits to displays](simulation/docs/from-fits-to-displays.md) · [Designs and source files](simulation/docs/displays.tsv) |
| Table S9 | Runtime and peak memory | [Benchmark](simulation/benchmark/README.md) |
| Figure S6, Tables S10–S11 and the accompanying workbook | HLCA pair-level estimates and sensitivity analyses | [HLCA figures and tables](hlca_coexpression/README.md#paper-results) |
| Table S12 | Joint predictor-dependent dispersion | [Generate, fit and check the 500 replicates](simulation/table-s12/README.md) |
| Table S13 | Small-sample Wald comparisons | [Table command](simulation/README.md#reproduce-a-paper-result) |

Supplementary Table S1 is the analytical two-cell counterexample in the supplement.

## Versions and licenses

The [original submission](https://github.com/strug-hub/sc-rope-repro/tree/d40bb8ba10fe45bcc72ab537102c9f2bc13cb857) is preserved at Git tag `original-submission`. The current workflows document their software versions and checks separately. [Simulation verification](simulation/docs/reproducibility.md) · [HLCA verification](hlca_coexpression/README.md#verification) · [Code licenses and data terms](LICENSE)
