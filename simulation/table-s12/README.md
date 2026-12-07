# Table S12. Joint predictor-dependent dispersion

Table S12 is a separate simulation experiment with its own generating model and random seed. Each of its 500 datasets has 200 donors and approximately 400 cells per donor. Both conditional slopes are zero. The donor multiplier induces a marginal between-donor contrast of 0.05 × (exp(1.5) − 1), or 0.17408. The marginal within-donor contrast is zero. Both columns use the same joint large-number (JLN) fits.

With the study R library active, run from the `simulation/` directory.

```sh
python3 table-s12/run.py outputs/s12 --workers 4
```

The command reconstructs 1,000 random-number streams from master seed 20261126, one for generation and one for fitting per replicate. It checks each stream against the assignments in `design/`. Each replicate runs in a single-threaded R process and saves the fitted results and a checksum for the input. [generate.R](generate.R) and [fit.R](fit.R) implement the experiment. [report.R](report.R) reads the new fits, calculates both contrasts using `summarize-slopes.R` and fills the table.

The output directory contains `fits/`, `input-hashes.csv`, `fitted-contrasts.csv`, `table-s12-numeric.csv` and `table-s12.tex`. Add `--check` to compare the finished table, generated inputs, estimated coefficients, standard errors, p-values and test availability with the original results. Only that comparison reads the files in `reference/`. The original typesetting script could not be located. The supplied layout reconstructs the table from the fitted values.

The full `--check` requires exact input checksums and permits an absolute difference of at most `1e-8` for fitted numerical quantities. Across platforms, small differences in floating-point calculations can affect a serialized input checksum. The [Ubuntu check](../../.github/workflows/linux.yml) reports the first replicate's checksum agreement separately and compares both fitted contrasts, the test availability and the fitting route. [Full validation on macOS](validation/from-seed.json)
