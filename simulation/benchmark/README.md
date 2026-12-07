# Table S9. Single-core running time and peak memory use

From the `simulation/` directory, use Python 3 to reconstruct the table and a CSV with one row per timing measurement.

```sh
python3 benchmark/report.py results/s9-report
```

The script reads 69 original measurements, including 12 Poisson–gamma mixed model (PGMM) fits. It computes medians, ranges and the four paired JLN/PGMM time ratios, then compares the TeX and CSV with the paper's reference files. The five- and 20-target experiments use the same 96-gene edgeR input, so they share the same three edgeR measurements.

## Repeat the measurements

The measurement script has memory samplers for macOS and Linux. Use R 4.5.2, scRoPE 0.4.1 (commit `c87c9069b5d8ebb2e43fd802c6c9827cba5f789e`), nebula 1.5.3 and edgeR 4.6.1. Install those packages and their dependencies in the active R library. Input preparation also requires digest and jsonlite. On macOS, a C compiler configured for R builds the helper that reads the process peak from `getrusage`. On Linux, the worker must be able to read `VmHWM` from its own `/proc/<pid>/status`. It converts the kernel's KiB to bytes before reporting GiB. The preflight checks that the active sampler returns a measurement.

```sh
python3 benchmark/measure.py --check results/s9-preflight
python3 benchmark/measure.py results/s9-measurements
python3 benchmark/report.py results/s9-new-table --measurements results/s9-measurements/results
```

Each command needs a new output directory. The first regenerates the three input datasets and the gene subsets for each workload, then checks their recorded hashes. The second runs each measurement in its own single-threaded R process. The third builds Table S9 from the new measurements. Running times and peak resident memory depend on the hardware and other processes using it. The original platform and package versions are recorded in [environment.json](reference/environment.json).

## Benchmark inputs and code

* `panels/P{1,2,3}.rds` contain the counts, predictors, offsets, gene identities and sampling streams. Each corresponding PGMM file contains its fit settings and random-number stream. The manifest records the original file checksums. Input preparation checks the contents of all seven workloads and the random-number streams against SHA-256 hashes of their uncompressed R version 2 XDR serialization. This verifies the values across compression libraries.
* `code/prepare-inputs.R` replays the archived generator with 96 genes, verifies the original first 20 count rows, and builds the four workload subsets using the original predictors. The same panel drives all compared methods.
* The R fitting scripts retain the original model settings, pseudobulk filtering and quasi-likelihood analysis, NEBULA result extraction and memory measurements. The environment file lists checksums for the original scripts.
* `reference/calls.json` contains the measurements and test results from every completed call and a checksum for each original record. `report.py` applies the original paired-median calculations and table formatting.
