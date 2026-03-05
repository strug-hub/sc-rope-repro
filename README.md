# sc-RoPE Manuscript Reproducibility

Reproducibility repository for the manuscript:

**"sc-RoPE: Robust inference for multi-donor single-cell RNA-sequencing analysis"**

This repository contains two workflows:

- `simulation/`: simulation generation and manuscript figure regeneration
- `hlca_coexpression/`: HLCA CFTR co-expression analysis and output tables/figures

## scRoPE Package

The core method package is maintained at:

- https://github.com/strug-hub/scRoPE

Typical R installation:

```r
install.packages("remotes")
remotes::install_github("strug-hub/scRoPE")
```

See the package repository for full installation and dependency instructions.

## Repository Layout

- `simulation/`
  - Quick demo and full simulation-to-figure workflow
  - Main entry points: `scripts/run_quickstart_demo.sh`, `scripts/run_pdf_workflow.sh`
- `hlca_coexpression/`
  - HLCA raw data -> QC -> co-expression -> manuscript outputs
  - Main entry point: `scripts/run_reproduce_A_S2.sh`

Each module has a detailed local guide:

- `simulation/README.md`
- `hlca_coexpression/README.md`

## Reproducing Results

### 1) Simulation module

Run from `simulation/`:

```bash
./scripts/run_quickstart_demo.sh
```

For full figure regeneration from prepared simulation inputs:

```bash
./scripts/run_pdf_workflow.sh
```

### 2) HLCA co-expression module

Run from `hlca_coexpression/`:

1. Download the HLCA `.h5ad` file (see module README).
2. Configure `config/paths.yml`.
3. Run:

```bash
bash scripts/run_reproduce_A_S2.sh --config config/paths.yml --analysis config/analysis.yml
```

## Outputs

- Simulation figures: `simulation/figs/dual/...`
- Co-expression outputs: `hlca_coexpression/out/co-ex/A_S2/...`

## Notes

- Large/generated files are intentionally ignored by `.gitignore` rules.
- This repository is intended to be a clean manuscript reproducibility entry point.

## License

This combined repository is released under **GNU GPL-2.0**. See the top-level `LICENSE`.
