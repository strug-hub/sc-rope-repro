# HLCA CFTR Co-expression scRoPE Reproducibility

This repository reproduces the manuscript co-expression results in `out/co-ex/A_S2`.

## 1. Download Raw Data
Download the HLCA `.h5ad` file from the CellxGene collection:
- https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293

File used in this analysis:
- `cd9ac225-682a-4f39-b0de-29caeb532bec.h5ad`

## 2. Configure Paths
Create `config/paths.yml` from the template:

```bash
cp config/paths.yml.example config/paths.yml
```

Edit `config/paths.yml` with absolute paths:
- `raw_h5ad`: downloaded file path
- `raw_counts_h5ad`: path for extracted raw-count `.h5ad`
- `derived_root`: directory for QC/intermediate files
- `output_root`: directory for final outputs

## 3. Run Reproducibility Pipeline
Run all steps (extract -> QC -> co-expression -> manuscript outputs):

```bash
bash scripts/run_reproduce_A_S2.sh --config config/paths.yml --analysis config/analysis.yml
```

`config/analysis.yml` is set to full dataset (`core_only: false`).

## 4. Optional Fast Rerun (Skip 00/01)
If `derived_root` already contains:
- `counts_qc_H_f_core_Epithelial.rds`
- `sce_qc_H_f_core_Epithelial.rds`

run:

```bash
bash scripts/run_reproduce_A_S2.sh --config config/paths.yml --analysis config/analysis.yml --skip-extract --skip-qc
```

## 5. Expected Outputs
After successful completion:
- `out/co-ex/A_S2/main_table_coexpression_results.csv`
- `out/co-ex/A_S2/supplementary_table_coexpression_complete.csv`
- `out/co-ex/A_S2/filtering_summary.csv`
- `out/co-ex/A_S2/model_manifest.csv`
- `out/co-ex/A_S2/figure1_coexpression_heatmap.pdf`
- `out/co-ex/A_S2/figure2_coexpression_dotplot.pdf`

## Required Packages
R:
- `scRoPE`, `SingleCellExperiment`, `HDF5Array`, `zellkonverter`, `scuttle`, `scater`
- `dplyr`, `tidyr`, `readr`, `ggplot2`, `pheatmap`, `tibble`, `yaml`, `Matrix`, `scales`

Python:
- `scanpy`, `anndata`, `numpy`, `pyyaml`

## License
This repository is released under the GNU General Public License v2.0 (GPL-2.0). See `LICENSE`.
