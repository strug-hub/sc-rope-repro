#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  args[idx + 1]
}

config_path <- get_arg("--config", "config/paths.yml")
analysis_path <- get_arg("--analysis", "config/analysis.yml")
out_subdir <- get_arg("--out-subdir", "co-ex/A_S2")

if (!file.exists(config_path)) stop("Missing config file: ", config_path)
if (!file.exists(analysis_path)) stop("Missing analysis file: ", analysis_path)

if (!requireNamespace("yaml", quietly = TRUE)) {
  stop("Package 'yaml' is required for validation.")
}

cfg <- yaml::read_yaml(config_path)
out_root <- cfg$output_root
config_dir <- dirname(normalizePath(config_path))
repo_dir <- dirname(config_dir)
if (!grepl("^(/|[A-Za-z]:[/\\\\])", out_root)) {
  out_root <- file.path(repo_dir, out_root)
}
out_dir <- file.path(out_root, out_subdir)

required_files <- c(
  "main_table_coexpression_results.csv",
  "supplementary_table_coexpression_complete.csv",
  "filtering_summary.csv",
  "model_manifest.csv",
  "figure1_coexpression_heatmap.pdf",
  "figure2_coexpression_dotplot.pdf"
)

missing_files <- required_files[!file.exists(file.path(out_dir, required_files))]
if (length(missing_files) > 0) {
  stop(
    "Missing expected A_S2 output file(s) in ", out_dir, ": ",
    paste(missing_files, collapse = ", ")
  )
}

read_manifest <- function(path) {
  x <- read.csv(path, header = FALSE, stringsAsFactors = FALSE)
  if (ncol(x) < 2) stop("Unexpected manifest format: ", path)
  stats::setNames(x[[2]], x[[1]])
}

manifest <- read_manifest(file.path(out_dir, "model_manifest.csv"))
if (!identical(unname(manifest["naive_model"]), "A2")) {
  stop("Expected naive_model=A2 in model_manifest.csv, found: ", manifest["naive_model"])
}
if (!identical(unname(manifest["robust_model"]), "A_S2")) {
  stop("Expected robust_model=A_S2 in model_manifest.csv, found: ", manifest["robust_model"])
}

main_tbl <- read.csv(file.path(out_dir, "main_table_coexpression_results.csv"), stringsAsFactors = FALSE, check.names = FALSE)
supp_tbl <- read.csv(file.path(out_dir, "supplementary_table_coexpression_complete.csv"), stringsAsFactors = FALSE, check.names = FALSE)
filt_tbl <- read.csv(file.path(out_dir, "filtering_summary.csv"), stringsAsFactors = FALSE, check.names = FALSE)

req_main_cols <- c("Cell Type", "Modifier Gene", "FDR (Robust, BH)", "Significance Class")
req_supp_cols <- c("Cell Type", "Cell Type (HLCA)", "Modifier Gene", "FDR (Robust, BH)", "Significance Class")
req_filt_cols <- c("Filter Status", "Significance Class", "n_rows")

for (nm in req_main_cols) if (!(nm %in% colnames(main_tbl))) stop("Missing column in main table: ", nm)
for (nm in req_supp_cols) if (!(nm %in% colnames(supp_tbl))) stop("Missing column in supplementary table: ", nm)
for (nm in req_filt_cols) if (!(nm %in% colnames(filt_tbl))) stop("Missing column in filtering summary: ", nm)

if (nrow(main_tbl) == 0) stop("Main table is empty: ", file.path(out_dir, "main_table_coexpression_results.csv"))
if (nrow(supp_tbl) == 0) stop("Supplementary table is empty: ", file.path(out_dir, "supplementary_table_coexpression_complete.csv"))
if (nrow(filt_tbl) == 0) stop("Filtering summary is empty: ", file.path(out_dir, "filtering_summary.csv"))

cat("A_S2 output validation passed.\n")
cat("Output directory:", out_dir, "\n")
cat("main_table rows:", nrow(main_tbl), "\n")
cat("supplementary_table rows:", nrow(supp_tbl), "\n")
cat("filtering_summary rows:", nrow(filt_tbl), "\n")
