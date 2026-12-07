# From simulation fits to a figure or table

The same 200-donor null experiment contributes a row to Table S2 and a point to Figure S2B. The table reports the joint large-number (JLN) estimate and compares model-based and donor-robust uncertainty. The figure uses the donor-robust rejection fraction from those same fits. The example below builds both from four newly simulated datasets.

## Reproduce one row and one point

Activate the R library described in the [installation instructions](../README.md#run-a-first-example). From the `simulation/` directory, choose two new output directories and run

```sh
Rscript --vanilla scripts/simulate.R EXT26_NEXT_GAMMA_BOTH_MEDIUM_MP_N200_NULL 1 4 outputs/supplement-example JLN_PRIMARY WALD
Rscript --vanilla examples/supplement-row.R outputs/supplement-example outputs/supplement-display
```

1. **Generate four datasets and fit JLN.** The case specifies mean-preserving hidden variation at both donor and cell levels. The design file identifies each dataset and its random-number stream. The script fits JLN once per dataset. In `outputs/supplement-example/`, `inputs.csv` records the input IDs and count hashes, `endpoints.csv` contains the estimated slopes, SEs, intervals and p-values, and `session-info.txt` records the software used. Add `--save-counts` to the first command to inspect the generated matrices.
2. **Read the Table S2 row.** In `summary.csv`, select the donor coefficient (`target = z`), first for `test = model` and then for `test = robust`. Both rows share their mean estimate and empirical SD. Each procedure has its own mean SE divided by that SD, coverage among finite intervals and rejection among available tests. The second command writes these ten paper columns to `outputs/supplement-display/table-s2-row.csv`.
3. **Read the Figure S2B point.** Count robust donor p-values below 0.05 and divide by the number of available, finite robust donor p-values. The second command writes those counts, the fraction and its pointwise 95% Wilson interval to `figure-s2b-point.csv` and plots them in `figure-s2b-point.pdf`. This point also appears in Figures S2F and S3D. The individual calculations are in the [worked R script](../examples/supplement-row.R).

In the four-replicate check, one of four robust tests rejected and three of four robust intervals covered the true coefficient of zero. The published comparison for this setting uses **1,000** replicates, with 52/1,000 rejections and 948/1,000 intervals covering zero. To run that one complete setting, change the replicate range to `1 1000` and choose fresh output paths. Compare counts before comparing rounded percentages. [Published Figure S2 points](../data/calibration/Data-S1-calibration.csv) · [Published Table S2 rows](../data/estimation/data-s2a-estimation.csv)

## Extend the example to another display

Start with the case, target, method and allocation specified in the [display index](displays.tsv). Use the linked CSVs below to identify the design rows and see which columns the reporting code reads. Generate the numerical columns under your own output directory. For a single method, use `simulate.R` as above. For all allocated methods in one case, use `python scripts/study.py outputs/my-study --case CASE_ID`, replacing `CASE_ID` with the selected case. Repeat `--case` for additional cases. The script pools results across batches. Under `analysis/`, it writes summaries for each method, paired comparisons, and comparisons restricted to datasets with valid Wald, score and ratio tests.

| Paper result | What to calculate from fresh fits | Published columns and reporting code |
|---|---|---|
| Figures S1–S3 | Select rows by `drawn_panels`. Match on `case_id`, `target_coordinate` and `method_route`. Use rejection and Wilson limits as above. S1E–F use mean SE divided by empirical SD. | [Calibration points](../data/calibration/Data-S1-calibration.csv) · [Figure code](../reporting/figures_s1_s3.py) |
| Figure S4 | For the rows with `shown_in_figure_s4 = 1`, calculate model-based and robust JLN null rejection and Wilson limits by target, dispersion scenario and donor count. | [Dispersion points](../data/scope/data-s5-dispersion.csv) · [Figure code](../reporting/figures.py) |
| Figure S5 | Panel A uses `paired-comparisons.csv` for the JLN-to-PGMM ratio of empirical SDs and its paired Monte Carlo limits. Panel B uses method-specific rejection and coverage for each cell-effect null and its alternative. | [Precision results](../data/estimation/data-s2b-precision.csv) · [Figure code](../reporting/dispersion_precision_data.py) |
| Table S2 | Repeat the worked row for the four donor counts and the indicated nulls and alternatives, using the generating coefficient for each target. | [Estimation rows](../data/estimation/data-s2a-estimation.csv) · [Table code](../reporting/estimation.py) |
| Table S3 | For donor `z`, tabulate rejected/valid and Wilson limits for robust JLN, robust PGMM and model-based PGMM. Panel A uses the moderate hidden-variation nulls. Panel B uses the balanced and unequal cell-count designs listed in the display index. | [Panel A](../data/calibration/Data-S1-calibration.csv) · [Panel B](../data/estimation/data-s2b-precision.csv) · [Table code](../reporting/donor_tests.py) |
| Table S4 | Pair JLN and DEVIL results for the same simulated dataset and coefficient. Use jointly valid tests for the paired rejection rates and jointly finite estimates for the SD ratio. For alternatives, also compute the matching null. The [installation instructions](../README.md#run-other-study-designs) identify the DEVIL version. | [DEVIL comparison](../data/estimation/data-s2c-devil.csv) · [Table code](../reporting/estimation.py) |
| Table S5 | Within each reference donor design, use `paired-comparisons.csv` to count both rejecting, JLN only and comparator only among jointly valid donor tests for JLN versus NEBULA-LN or edgeR. | [Decision counts](../data/estimation/data-s2d-disagreement.csv) · [Table code](../reporting/estimation.py) |
| Table S6 | For FOCUSED_001–012, tabulate rejected/valid by target and test. Use the robust Wald, adjusted score (`Score`) and Pace-adjusted ratio (`Pace`) p-values that passed numerical checks. Each printed cell has its own valid denominator. The file `optional-common.csv` restricts the comparison to datasets where all three tests returned valid p-values. | [Optional-test counts](../data/accounting/Data-S3-optional-null-tests.csv) · [Table code](../reporting/tables.py) |
| Table S7 | Group rejection counts by centering, level and magnitude of hidden variation, donor count, target and method. Include the combinations used in the study. The calibration file lists the design, and the cohort file records the planned and valid test counts. | [Calibration](../data/calibration/Data-S1-calibration.csv) · [Scientific cohorts](../data/accounting/Data-S3-scientific-cohorts.csv) · [Table code](../reporting/hidden_variation.py) |
| Table S8 | For A, compare planned and valid donor tests. For B, report the numbers of tests skipped before fitting, attempted and returned without a valid p-value. For C, count each focal-gene Wald fit once across coefficients and cases that share a dataset. Report how many fits used the recovery procedure and how many completed attempts produced no valid requested p-value. The archived records identify skips and recoveries in the published run. | [Calibration](../data/calibration/Data-S1-calibration.csv) · [Optional tests](../data/accounting/Data-S3-optional-null-tests.csv) · [Calls](../data/integrated/tables/availability.csv) · [Routes](../data/integrated/tables/selected_routes_by_call.csv) · [Table code](../reporting/tables.py) |

For example, run this in R from the `simulation/` directory to attach the published panel assignments to the point you just generated. The calibration file supplies the design labels. All numerical results in the joined row come from your four fits.

```r
paper <- read.csv("data/calibration/Data-S1-calibration.csv")
point <- read.csv("outputs/supplement-display/figure-s2b-point.csv")
keys <- c("case_id", "target_coordinate", "method_route")
labels <- c("drawn_panels", "donors", "mechanism", "donor_nu", "cell_multiplier_variance_1_over_gamma")
layout <- paper[nzchar(trimws(paper$drawn_panels)), c(keys, labels)]
stopifnot(!anyDuplicated(layout[keys]))
joined <- merge(point, layout, by = keys)
stopifnot(nrow(joined) == nrow(point))
joined[c("drawn_panels", "reject_p_lt_0p05", "valid_tests")]
#   drawn_panels     reject_p_lt_0p05  valid_tests
#   S2B; S2F; S3D                  1            4
```

For complete Figures S1–S3, repeat this join with one fresh row for every key in `layout`. Map `JLN_PRIMARY / WALD / robust` to `JLN_WALD_ROBUST` as in the worked example. The comparison packages already report the method and test identifier in `endpoints.csv` under `test`. Supply fresh `rejection_probability`, `wilson_95_low`, `wilson_95_high` and, for S1E–F, `mean_se_over_empirical_sd`. Check that every drawn key matches exactly one fresh summary. Save the joined file as `outputs/my-study/calibration-points.csv` and run

```sh
python reporting/figures_s1_s3.py --data outputs/my-study/calibration-points.csv --out outputs/my-study/figures
```

The renderer expects all panels and uses the published axis limits. Its shared 200-donor label in S3B assumes robust JLN and corrected HL have the same rejection rate. If the rates differ or an interval falls outside the axis, give the fresh plot separate labels or wider limits as needed. For a subset or a small pilot, use the one-point plot in the example. For the other layouts, use the linked reporting code for row order, labels and rounding. Several reporting scripts check that the sample sizes and numbers of missing results agree with the published run. When adapting a layout, give the new display its own observed denominators and caption.

When pooling replicates, use individual fit results or the pooled `case-summaries.csv`. An unweighted average of batch rejection rates gives unequal weight to replicates when denominators differ. The pooled SD also requires information about differences between batch means. Within a case, pair methods by `input` and `target`. Some cases share datasets and some use replacements. Use `p` for decisions and count failed fits when reporting availability. A fresh run also attempts fits skipped in the original analysis. To report skips, recovery procedures or timings for a new run, record them during fitting. [Seed allocation, versions and historical run comparisons](reproducibility.md)

Figures 1–3 and Tables S12–S13 have [dedicated fresh-run commands](../README.md#reproduce-a-paper-result). Table S9 has a [timing and memory workflow](../benchmark/README.md). Table S1 is an analytical two-cell calculation.
