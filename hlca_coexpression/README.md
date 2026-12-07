# CFTR co-expression in the Human Lung Cell Atlas

This workflow reproduces the sc-RoPE analysis of co-expression between CFTR and 13 candidate modifier genes in healthy lung epithelium. The primary analysis starts with data from 102 donors in the Human Lung Cell Atlas and compares model-based and donor-robust standard errors for 49 eligible gene–cell-type pairs. At a Benjamini–Hochberg (BH) threshold of 5%, the donor-robust test identified 18 associations and the model-based test identified 21.

To inspect a figure or table, go directly to the [paper results](#paper-results). To generate new fits from the public CELLxGENE dataset, follow the commands below.

## Run the primary analysis

Use R 4.5.2, Bioconductor 3.21, Python 3.13, Git and an R-compatible C++ toolchain. Allow about 40 GB of free disk and 32 GB of RAM. The H5AD is 21.85 GB. From the top of the checkout, enter this directory with `cd hlca_coexpression`. Run the commands below from here.

On Linux, building the locked R packages from source uses GNU Make, CMake, C/C++17 and Fortran compilers, and development headers for libcurl and OpenSSL. The Python reporting workflow can be run separately using the packages in [reporting/requirements.txt](reporting/requirements.txt).

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt -r reporting/requirements.txt
cp config/paths.example.json config/paths.json
python scripts/install.py --config config/paths.json
python scripts/reproduce.py --config config/paths.json --check
python scripts/report.py --primary --results work/results --out outputs/primary
python reporting/check_displays.py --primary --out outputs/primary
```

The installer builds scRoPE 0.4.1 and installs the R package versions used for the analysis. The analysis script downloads the H5AD on first use, verifies its SHA-256 checksum and reads the raw count matrix. To reuse a downloaded copy, set `raw_h5ad` in `config/paths.json`. The data source record identifies the exact file, the atlas publication and the terms of use. [CELLxGENE collection](https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293) · [Data source record](config/data_source.json)

The analysis retains 250,149 healthy epithelial cells after filtering. The ten cell types with the most donors contribute 240,643 cells. CFTR and the response gene must each be detected in more than 5% of cells in a cell type. Figure 4A shows the resulting screen and primary associations. Figure 4B compares the two standard errors for the same fitted slope.

Within each cell type, the predictor is CFTR expression per 1,000 unique molecular identifiers (UMIs), centered within donor. The offset uses total raw counts across the 27,614 retained genes. The primary model adjusts for sex and anatomical region score. Each test applies BH across the same 49 pairs. The file `work/results/R0_selected_49.csv` contains the reported slopes, both sets of standard errors and their adjusted p-values. The `--check` option compares the newly computed results with those used in the paper.

## Run the sensitivity analyses

Set `work_dir` to `work-all` in a copy of the configuration named `config/paths-all.json`. The same H5AD and R library can be reused.

```sh
python scripts/install.py --config config/paths-all.json
python scripts/reproduce.py --all --config config/paths-all.json --check
python scripts/report.py --results work-all/results --out outputs/all
python reporting/check_displays.py --out outputs/all
```

The analysis IDs below appear in the CSV files. R0 is the primary joint large-number (JLN) fit. The other six analyses examine how the CFTR slope changes under different adjustments or donor restrictions.

| Analysis ID | Adjustment or restriction |
|---|---|
| R0 | Primary model with sex and anatomical region score |
| R1 | Add indicators for the dataset of origin. In alveolar epithelium, the other covariates fully determine the region score, so its redundant column is omitted. |
| R2 | Add donor-centered, scaled log detected-gene count and mitochondrial percentage |
| R4 | Apply log(1 + CFTR rate) before centering |
| R5 | Add three within-cell-type expression principal components, excluding CFTR and candidate modifiers when computing them |
| S0 | Restrict to donors with known, consistent smoking status |
| S1 | Add former- and active-smoking indicators to S0 |

The 49 pairs across seven analyses give 343 reporting rows. In the detailed results, `v041_native` records the initial scRoPE fit and `v041_selected` records the fit used for inference after any recovery step. The expression principal components use seed 20261026. A random seed for the primary JLN fit was not recorded. [scRoPE source version](config/release.json) · [R package versions](renv.lock)

## Paper results

| Paper result | Analysis | Output file | Reporting code |
|---|---|---|---|
| Figure 4A–B | Primary expression screen, CFTR slopes and standard errors | `association-map.pdf`, `same-fit-uncertainty.pdf` | `reporting/build_displays.py`, `reporting/build_panels.py` |
| Table 1 | CFTR slopes and intervals for SLC26A9 and SLC6A14 in alveolar type 2 cells, with counts of discoveries across all tested pairs | `hlca-at2.tex` | `reporting/build_at2.py` |
| Figure S6 | Eight eligible SLC26A9 or SLC6A14 associations before and after expression principal-component adjustment | `pc-modifiers.pdf` | `reporting/build_panels.py` |
| Table S10 | All 49 primary slopes, intervals and adjusted p-values | `hlca-primary-results.tex` | `reporting/build_tables.py` |
| Table S11 | Test availability and changes in CFTR associations across the seven analyses | `hlca-sensitivity-results.tex` | `reporting/build_tables.py` |
| Accompanying workbook | Expression screen and pair-level results for each analysis | `hlca-pair-results.xlsx` | `reporting/build_workbook.py` |

The primary commands write Figure 4 and Table S10 to `outputs/primary/`. The full analysis writes every file in the table to `outputs/all/`. To regenerate all figures and tables from the included results without downloading the H5AD or fitting models, use Python 3.13 with `reporting/requirements.txt` installed and run

```sh
python scripts/report.py --results reference/results --out outputs/saved
python reporting/check_displays.py --out outputs/saved
```

To trace a new result back to the counts, see the four analysis stages in order. [Filter cells and genes](scripts/00_prepare_data.py) · [Build model designs](scripts/01_build_designs.R) · [Fit scRoPE](scripts/02_fit.R) · [Calculate intervals, tests and BH adjustments](scripts/03_summarize.R)

## Verification

The fit script checks the counts, donor IDs, offsets and design matrix against a SHA-256 checksum for each published input. If that checksum differs, it checks the entire input again with numerical design entries rounded to eight decimal places. Counts, IDs, offsets and design labels must still match exactly. Values on opposite sides of a rounding boundary fail this second check. The fit always uses the unrounded design matrix. The file `work/fit_input_audit.csv` records which inputs matched exactly. The `--check` option separately compares the fitted values and decisions against the paper.

A clean run from the checksum-verified public H5AD reproduced all 4,312 compared fields across the initial and reported fits for the 49 primary pairs. This run used a previously downloaded H5AD and R dependencies. The sensitivity checks regenerated summaries from saved fits. Table S10 and both Figure 4 panels matched the paper files byte for byte when the panels used the original Arial fonts. The figure scripts use ReportLab’s bundled fonts by default. To reproduce the original typography, pass `--font-dir` to `scripts/report.py` with a folder containing Arial regular, bold and italic. [Primary run and sensitivity checks](validation/primary-clean-run.json) · [Fit comparison](validation/primary-fit-comparison.json)

We also refit all 49 primary pairs from the same prepared inputs on macOS with R's reference BLAS in place of Apple Accelerate. All pairs gave the same test availability, fitting routes and BH decisions. Both Figure 4 panels and Table S10 passed their display checks. The largest absolute changes were 4.52 × 10⁻⁹ for a slope and 1.74 × 10⁻⁸ for an adjusted p-value. Some differences exceeded the relative tolerance in `scripts/verify.py`. A different numerical library can therefore trigger a verification error after the fits have been written. To check the displayed results from such a run, use the `scripts/report.py` and `reporting/check_displays.py` commands above.

## Data and software credits

Sikkema et al. (2023) describe the integrated Human Lung Cell Atlas. Its data are distributed under the source collection’s terms. [Atlas publication](https://doi.org/10.1038/s41591-023-02327-2) · [Data source and terms](config/data_source.json)

This analysis builds on the HLCA co-expression workflow distributed with the original sc-RoPE submission. That workflow and its adaptations use the GPL-2.0 license. The separately installed scRoPE package uses the MIT license. [Original HLCA workflow](https://github.com/strug-hub/sc-rope-repro/tree/d40bb8ba10fe45bcc72ab537102c9f2bc13cb857/hlca_coexpression) · [Workflow license](LICENSE) · [scRoPE package](https://github.com/strug-hub/scRoPE)
