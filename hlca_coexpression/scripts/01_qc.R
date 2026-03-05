#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(yaml)
  library(SingleCellExperiment)
  library(scuttle)
  library(scater)
  library(zellkonverter)
  library(HDF5Array)
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  args[idx + 1]
}

config_path <- get_arg("--config", "config/paths.yml")
analysis_path <- get_arg("--analysis", "config/analysis.yml")

if (!file.exists(config_path)) stop("Missing config file: ", config_path)
if (!file.exists(analysis_path)) stop("Missing analysis file: ", analysis_path)

cfg <- yaml::read_yaml(config_path)
ana <- yaml::read_yaml(analysis_path)

raw_counts_h5ad <- cfg$raw_counts_h5ad
derived_root <- cfg$derived_root

if (!file.exists(raw_counts_h5ad)) stop("Missing raw_counts_h5ad: ", raw_counts_h5ad)
dir.create(derived_root, recursive = TRUE, showWarnings = FALSE)

message("Reading raw counts h5ad: ", raw_counts_h5ad)
sce <- zellkonverter::readH5AD(raw_counts_h5ad, use_hdf5 = TRUE, reader = "R")

keep_condition <- sce$lung_condition %in% unlist(ana$qc$keep_conditions)
sce_sub <- sce[, keep_condition]

mito_genes <- grepl("^MT-", rowData(sce_sub)$feature_name, ignore.case = TRUE)
sce_sub <- scuttle::addPerCellQC(
  sce_sub,
  subsets = list(Mito = mito_genes),
  assay.type = "X"
)

keep_cells <- sce_sub$sum >= ana$qc$min_counts &
  sce_sub$sum <= ana$qc$max_counts &
  sce_sub$detected >= ana$qc$min_genes &
  sce_sub$detected <= ana$qc$max_genes &
  sce_sub$subsets_Mito_percent <= ana$qc$max_mito_percent

sce_qc <- sce_sub[, keep_cells]

keep_genes <- rowSums(assay(sce_qc, "X") > 0) >= ana$qc$min_cells_per_gene
sce_qc <- sce_qc[keep_genes, ]

h5_dir <- file.path(derived_root, "sce_qc_hdf5")
message("Writing HDF5 SCE: ", h5_dir)
# Legacy export settings (matching prior analysis code):
# - chunkdim = c(2000, 2000)
# - level = 6
HDF5Array::saveHDF5SummarizedExperiment(
  sce_qc,
  dir = h5_dir,
  replace = TRUE,
  chunkdim = c(2000L, 2000L),
  level = 6L,
  verbose = TRUE
)

sce_qc_H <- sce_qc[, sce_qc$lung_condition == "Healthy"]

freq_table <- table(sce_qc_H$donor_id)
valid_donors <- names(freq_table[freq_table >= ana$coexpression$donor_min_cells])
sce_qc_H_f <- sce_qc_H[, sce_qc_H$donor_id %in% valid_donors]

if (isTRUE(ana$coexpression$core_only)) {
  sce_qc_H_f <- sce_qc_H_f[, sce_qc_H_f$core_or_extension == "core"]
}

if (isTRUE(ana$coexpression$epithelial_only)) {
  sce_qc_H_f <- sce_qc_H_f[, sce_qc_H_f$ann_level_1 == "Epithelial"]
}

counts_mat <- assay(sce_qc_H_f, "X")
counts_dgc <- as(counts_mat, "dgCMatrix")
counts_path <- file.path(derived_root, "counts_qc_H_f_core_Epithelial.rds")
saveRDS(counts_dgc, counts_path)

sce_path <- file.path(derived_root, "sce_qc_H_f_core_Epithelial.rds")
# Save metadata-only SCE (no assays) to avoid out-of-memory serialization errors.
sce_meta <- SingleCellExperiment::SingleCellExperiment(
  assays = list(),
  rowData = rowData(sce_qc_H_f),
  colData = colData(sce_qc_H_f)
)
saveRDS(sce_meta, sce_path)

qc_summary <- data.frame(
  metric = c("cells_input", "cells_post_qc", "genes_post_qc", "healthy_post_filter", "donors_healthy_post_filter"),
  value = c(ncol(sce), ncol(sce_qc), nrow(sce_qc), ncol(sce_qc_H_f), length(unique(sce_qc_H_f$donor_id)))
)
write.csv(qc_summary, file.path(derived_root, "qc_summary.csv"), row.names = FALSE)

message("QC stage complete.")
message("Wrote: ", h5_dir)
message("Wrote: ", counts_path)
message("Wrote: ", sce_path)
