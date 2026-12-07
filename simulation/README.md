# Simulation studies for sc-RoPE

This directory contains the simulation studies for sc-RoPE. You can generate multi-donor single-cell counts, fit scRoPE 0.4.1 and the comparison methods, and calculate rejection rates, coefficient estimates and interval coverage. Each dataset has an assigned random-number stream, so you can regenerate a single replicate directly from its design. To draw the paper figures and tables from the published results, see [Compare with the published study](#compare-with-the-published-study).

## Run a first example

Use R 4.5.2 and Python 3.9 or later. From the top of the checkout, enter this directory with `cd simulation`. Run the commands below from here. The R library can be reused across examples. Installation from source needs an R-compatible compiler and the system libraries required by the packages. The R lockfile includes scRoPE, nebula 1.5.3, edgeR 4.6.1 and their dependencies. The plotting requirements are needed for the paper figures.

```sh
mkdir -p .R-library
export R_LIBS_USER="$PWD/.R-library"
Rscript --vanilla -e 'if (!requireNamespace("renv", quietly=TRUE)) install.packages("renv", repos="https://cloud.r-project.org"); renv::restore(lockfile="renv.lock", library=Sys.getenv("R_LIBS_USER"), prompt=FALSE)'
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r reporting/requirements.txt
Rscript --vanilla scripts/simulate.R FOCUSED_102 1 2 outputs/random-slope JLN_PRIMARY,PGMM WALD --save-counts
```

This example uses the Figure 3 setting with 100 donors, 400 cells per donor and zero random-slope variance. It generates two datasets and fits each using the joint large-number (JLN) approximation and the Poisson–gamma mixed model (PGMM). Open an RDS file under `outputs/random-slope/counts/` to inspect the count matrix, donor identifiers, design matrix, offset and generating slopes. `endpoints.csv` contains each estimate and its model-based and donor-robust Wald results. `summary.csv` gives the numbers of tests requested, valid and rejected, along with mean estimates, empirical standard deviations and interval coverage. To generate just the data, use `--counts-only`.

## Reproduce a paper result

| Result | Command from `simulation/` | Output from the new fits |
|---|---|---|
| Figure 1, reference distributions and dispersion grid | `python scripts/paper.py figure-1 outputs/figure-1` | Donor-level null tests, pointwise Wilson limits and PDF |
| Figure 2, hidden donor and cell variation | `python scripts/paper.py figure-2 outputs/figure-2` | Null and alternative rejection fractions and PDF |
| Figure 3, varying donor variance and omitted slopes | `python scripts/paper.py figure-3 outputs/figure-3` | Twelve estimates from the first 1,000 datasets per arm and PDF |
| Table S12, joint predictor-dependent dispersion | `python table-s12/run.py outputs/s12 --workers 4 --check` | 500 fitted datasets, both contrasts, numerical table and LaTeX |
| Table S13, small-sample Wald comparisons | `python scripts/paper.py table-s13 outputs/s13` | Four paired decisions per eligible fit, numerical table and LaTeX |

For a quick check of any `paper.py` command, append `--replicates 1`. It writes a pilot CSV. The full command uses all 1,000 replicates per design and renders the paper layout. Table S12 has its own 500-replicate design. Its optional `--check` compares finished outputs to the historical fits and printed table.

For Figures S1–S5 and Tables S2–S8, the reader guide shows how to select the datasets, fit the models and turn the new estimates into the plotted points or table entries. Start with four datasets that contribute to both Table S2 and Figure S2B. [From simulation fits to a figure or table](docs/from-fits-to-displays.md)

## Run other study designs

```sh
Rscript --vanilla scripts/simulate.R --list
Rscript --vanilla scripts/simulate.R FIN26_GAMMA_REF_N030_NULL 1 10 outputs/reference JLN_PRIMARY,NEBULA_LN,EDGER_QL
Rscript --vanilla scripts/simulate.R EXT26_SCOPE_BASELINE_N030_NULL 1 5 outputs/dispersion PGMM WALD
python scripts/study.py outputs/estimation-example --case FOCUSED_108 --limit 2
```

The catalog lists 205 cases. Each case names a simulation setting and the methods applied to it. Cases can share simulated datasets. In a `simulate.R` command, the two replicate numbers give the first and last to run, inclusive. The optional test arguments select Wald tests (`WALD`), adjusted score and ratio tests for JLN (`JLN_SCORE_PACE`), the adjusted score test for hierarchical likelihood (`HL_SCORE`), or the comparison package's own test (`NATIVE`).

The last example fits two replicates of the estimation-only experiment in Supplementary Note S3.5. To run the entire catalog, use `python scripts/study.py outputs/study`. The script fits all methods assigned to each case in batches of 100 replicates. Rerunning the same command resumes at the first unfinished batch. Its `analysis/` directory contains pooled estimates, paired comparisons of precision and rejection, and comparisons of optional tests on datasets where all three tests returned valid p-values. When calculating rejection rates, use the `p` column of `endpoints.csv`. Optional tests can also return a `candidate_p` when the package's numerical checks fail.

Cases with DEVIL require the separate package `devil` 0.99.0, from `caravagnalab/devil` at commit `a28cc40`. Its source installer requires CMake on the command path, including for CPU-only builds. With the study library active, install it using `renv::install("caravagnalab/devil@a28cc40", library=Sys.getenv("R_LIBS_USER"))`. The fitting script checks the required package versions. The main figures and Tables S12 and S13 use the other methods.

## Compare with the published study

The `data/` directory contains published summaries and selected per-fit records. To rebuild the figures and check the numerical tables, use the Python plotting packages, the study R library and `pdflatex` with the `standalone`, TikZ, Latin Modern and TeX Gyre Heros packages. On Ubuntu 24.04, install `lmodern` for Figure S4 and `tex-gyre` for Figure S5. [Ubuntu installation commands](../.github/workflows/linux.yml)

```sh
python reporting/rebuild.py outputs/published
```

For plots on Linux, install the regular and bold TrueType faces of Liberation Sans or DejaVu Sans. The plotting scripts search standard system and user font directories. To select a specific installed family, set `SCROPE_FONT_DIR` to its directory. The paper figures used Arial on macOS; fonts affect label appearance and spacing. To check the rendered pixels as well, add `--check-figures` and select the original fonts. This optional check uses Poppler's `pdftoppm` and is sensitive to the TeX and font-rendering versions.

Table S9 includes the original measurements and commands to repeat the timing and memory benchmark. Validation covered all 500 Table S12 fits, one replicate per main-figure design, and selected comparisons with the original method results. The full grid of ordinary simulations has not been rerun for this release. See the validation notes for the observed PGMM and NEBULA numerical differences.

[Simulation designs and display sources](docs/displays.tsv) · [Seeds, software and validation](docs/reproducibility.md) · [Table S9](benchmark/README.md) · [Table S12](table-s12/README.md)

## Code license

The new simulation and reporting code uses the MIT license. Code shared with scRoPE 0.4.1 retains the package's copyright notices. Other R and Python packages retain their own licenses. [MIT license](LICENSE) · [scRoPE notices](LICENSES/scRoPE-MIT.md)

The Table S12 data generator adapts the joint-dispersion simulation from the original study and retains its GPL-2.0 license. [Table S12 generator](table-s12/generate.R) · [Original generator](https://github.com/strug-hub/sc-rope-repro/blob/d40bb8ba10fe45bcc72ab537102c9f2bc13cb857/simulation/upstream/repro_input_gen_scripts/od4_scrope_disp_score_dual/sim_scrope_od4.R#L78-L108) · [GPL-2.0 license](LICENSES/GPL-2.0.txt)
