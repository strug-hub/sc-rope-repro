# Seeds, fitting software and validation

## Inputs to a new simulation

The count generators cover the reference and misspecification designs, mixed gamma/lognormal and hidden-effect designs, and dispersion experiments. To generate counts, the simulation scripts read parameters and random-number stream assignments from `design/`. Fitting uses the selected R packages. The standalone Table S12 experiment has its own parameter and seed files under `table-s12/design/`. Saved estimates and tables enter only when you request a comparison with the paper.

The 205 cases use 276,124 distinct simulated datasets and specify 1,235,807 method calls. Some cases use the same dataset. Use its `input` identifier to pair results from different methods and pool replicates within the range used for the display of interest. For example, Figure 3 uses the first 1,000 datasets in each of four settings. Some of those settings also contribute to analyses with 4,000 replicates.

The files in `design/allocations/` identify the dataset, replicate, random-number stream, method, test and coefficient for each planned fit. They also mark replicates used only for estimation. When the original analysis replaced a dataset, these files identify the replacement. A new run attempts every planned fit in the selected range, including fits skipped in the original analysis. The archived records document which fits the original analysis completed, which pairs it could compare and how long the fits took.

For the paper, the sc-RoPE methods were refitted with scRoPE 0.4.1. The comparisons with NEBULA, edgeR and DEVIL use those methods’ saved results from the original study. In the calibration CSV, `source_role` identifies which procedure produced a row and `recorded_version` gives the available version information. The source commit and R package versions for the scRoPE refits are in [software.json](../design/software.json).

## Random numbers and numerical comparisons

The ordinary simulations use R’s L’Ecuyer-CMRG generator with Inversion normals and Rejection sampling. The script sets the master seed to 1032964926. A dataset’s stream rank is the number of calls to `parallel::nextRNGStream` starting from that initial state. Within a dataset, `parallel::nextRNGSubStream` assigns separate random numbers to the layout, predictors, latent effects, counts and fitting methods. Datasets with the `SCROPEV3F` prefix use the first 399 named substreams. Later designs allow 591. Table S12 uses its independently recorded master seed 20261126 and separate streams for generation and fitting.

Reconstructing the streams reproduced all 117,835 saved random-number states for `SCROPEV3F` datasets. Of 449,128 scRoPE fitting records, 81,590 also saved the method’s random-number state. All 81,590 matched. For the other 367,538, the script derives the fitting stream from the dataset rank and the method’s assigned substream. Some original comparison-method records omit the package version or dataset identifier. The version table distinguishes versions recorded for an individual fit from versions documented for the study as a whole. [Comparator versions](comparator-versions.csv)

For FOCUSED_001, replicate 1, the 100-gene count matrix, donor IDs, offsets and cell layout matched the original inputs. The checksum for the continuous design matrix differed. The cause remains unresolved. All inputs matched for FOCUSED_102, replicate 1. Use `--save-counts` with `scripts/simulate.R` to inspect either dataset.

## Runs checked on 7 December 2026

| Scope | Check and outcome |
|---|---|
| Planned fits | `Rscript --vanilla scripts/check-design.R` checked the stream rank for each case, confirmed that each replicate–method–test combination occurred once within its case and verified the complete replicate range for every point in Figures 1–3. |
| Table S12 | A clean directory contained the R and Python scripts, blank layout, seeds and package versions. After all 500 fits and the table were written, a separate comparison matched 500 generated-input checksums, 5,000 numerical values, the recorded fit status and fitting procedure, and all 18 printed values. [Validation results](../table-s12/validation/from-seed.json) |
| Figures 1–3 and Table S13 | Fresh runs with one replicate per design produced 32, 68 and 12 plotted estimates respectively and all four S13 rows. A separate rendering check used the full published point summaries to exercise each PDF layout. The three full 1,000-replicate-per-design workflows were not rerun. |
| Other experiments | Checks included original and replacement datasets, the 50-donor edgeR analysis, hidden-variation and dispersion generators, optional score and ratio tests, count export and estimation-only runs split into batches. |
| Individual test results | In 239 selected comparisons, test availability and all decisions at 5% matched. The largest absolute p-value differences were 0.00069002 for PGMM and 0.00000177 for NEBULA-LN. The cause of the PGMM differences remains unresolved. The selected comparisons include methods fitted to the same dataset. [Differences by method](sample-comparison.csv) |
| Figures and tables from saved results | The reporting scripts rebuilt eight figures and compared their pixels at 120 dpi. They regenerated the TeX for the grouped supplementary tables and reproduced Table S9 from the original measurements. |
| DEVIL and installation | The DEVIL 0.99.0 source archive matched the checksum recorded for the study. Its installer stopped at the CMake check on the validation machine, so a fresh DEVIL fit remains unverified. The scRoPE installation check used the specified source version and cached dependencies. A complete installation from online package registries remains unverified. |

After the [first example](../README.md#run-a-first-example), run `Rscript --vanilla scripts/compare-example.R outputs/random-slope` to compare each estimate, standard error, p-value and rejection decision with the original fit. Rejection rates use the number of available tests as the denominator. The estimation-only case FOCUSED_108 compares estimates with the reference values 0 and 0.4.

The remaining supplementary layouts can be reproduced from the compact reference summaries using `reporting/rebuild.py`. To make a display from new simulations, the reader guide works through a Table S2 row and Figure S2B point and gives the data selections and calculations for the other layouts. [From simulation fits to a figure or table](from-fits-to-displays.md)

The original Table S12 typesetting script is missing. A blank layout and independent reporter reproduce the printed table.
