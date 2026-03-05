#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(yaml)
  library(HDF5Array)
  library(scRoPE)
  library(dplyr)
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  args[idx + 1]
}
parse_logical <- function(x, default = FALSE) {
  if (is.null(x)) return(default)
  lx <- tolower(trimws(as.character(x)))
  if (lx %in% c("true", "t", "1", "yes", "y")) return(TRUE)
  if (lx %in% c("false", "f", "0", "no", "n")) return(FALSE)
  default
}

config_path <- get_arg("--config", "config/paths.yml")
analysis_path <- get_arg("--analysis", "config/analysis.yml")
ncore_override_arg <- get_arg("--ncore", NULL)
overwrite_arg <- get_arg("--overwrite", "false")
resume_arg <- get_arg("--resume", "true")
opt_arg <- get_arg("--opt", NULL)
fallback_arg <- get_arg("--fallback-to-trust", NULL)
low_mfs_threshold_arg <- get_arg("--low-mfs-threshold", NULL)
use_hl_for_low_mfs_arg <- get_arg("--use-hl-for-low-mfs", NULL)
rerun_low_mfs_only_arg <- get_arg("--rerun-low-mfs-only", "false")

if (!file.exists(config_path)) stop("Missing config file: ", config_path)
if (!file.exists(analysis_path)) stop("Missing analysis file: ", analysis_path)

cfg <- yaml::read_yaml(config_path)
ana <- yaml::read_yaml(analysis_path)

overwrite <- parse_logical(overwrite_arg, default = FALSE)
resume <- parse_logical(resume_arg, default = TRUE)
ncore_to_use <- if (!is.null(ncore_override_arg)) as.integer(ncore_override_arg) else as.integer(ana$coexpression$ncore)
if (is.na(ncore_to_use) || ncore_to_use < 1) stop("Invalid --ncore value: ", ncore_override_arg)
opt_to_use <- if (!is.null(opt_arg)) as.character(opt_arg) else if (!is.null(ana$coexpression$opt)) as.character(ana$coexpression$opt) else "lbfgs"
if (!opt_to_use %in% c("lbfgs", "trust")) stop("Invalid --opt value: ", opt_to_use, ". Allowed: lbfgs, trust")
fallback_to_trust <- if (!is.null(fallback_arg)) {
  parse_logical(fallback_arg, default = TRUE)
} else if (!is.null(ana$coexpression$fallback_to_trust)) {
  parse_logical(ana$coexpression$fallback_to_trust, default = TRUE)
} else {
  TRUE
}
low_mfs_threshold <- if (!is.null(low_mfs_threshold_arg)) {
  as.numeric(low_mfs_threshold_arg)
} else if (!is.null(ana$coexpression$hl_mfs_threshold)) {
  as.numeric(ana$coexpression$hl_mfs_threshold)
} else {
  30
}
if (is.na(low_mfs_threshold) || low_mfs_threshold <= 0) {
  stop("Invalid --low-mfs-threshold value: ", low_mfs_threshold_arg)
}
use_hl_for_low_mfs <- if (!is.null(use_hl_for_low_mfs_arg)) {
  parse_logical(use_hl_for_low_mfs_arg, default = TRUE)
} else if (!is.null(ana$coexpression$use_hl_for_low_mfs)) {
  parse_logical(ana$coexpression$use_hl_for_low_mfs, default = TRUE)
} else {
  TRUE
}
rerun_low_mfs_only <- parse_logical(rerun_low_mfs_only_arg, default = FALSE)

derived_root <- cfg$derived_root
output_root <- cfg$output_root

sce_path <- file.path(derived_root, "sce_qc_H_f_core_Epithelial.rds")
counts_path <- file.path(derived_root, "counts_qc_H_f_core_Epithelial.rds")

if (!file.exists(sce_path)) stop("Missing SCE file from QC stage: ", sce_path)
if (!file.exists(counts_path)) stop("Missing count matrix from QC stage: ", counts_path)

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

sce_full <- readRDS(sce_path)
counts_full <- readRDS(counts_path)

cell_df <- as.data.frame(SummarizedExperiment::colData(sce_full))
ct_donor <- cell_df %>%
  group_by(cell_type) %>%
  summarise(
    num_cells = n(),
    num_donors = n_distinct(donor_id),
    mfs = num_cells / pmax(num_donors, 1),
    .groups = "drop"
  ) %>%
  arrange(desc(num_donors))
mfs_lookup <- ct_donor$mfs
names(mfs_lookup) <- ct_donor$cell_type

if (!is.null(ana$targets$target_celltypes) && length(ana$targets$target_celltypes) > 0) {
  target_celltypes <- unlist(ana$targets$target_celltypes)
} else {
  target_celltypes <- head(ct_donor$cell_type, 10)
}

covariates <- if (!is.null(ana$coexpression_covariates$A2)) {
  unlist(ana$coexpression_covariates$A2)
} else {
  c("anatomical_region_ccf_score", "sex")
}

validate_covariates <- function(sce_obj, covariates_to_use) {
  all_cols <- colnames(SummarizedExperiment::colData(sce_obj))
  missing_cov <- setdiff(covariates_to_use, all_cols)
  if (length(missing_cov) > 0) {
    stop(
      "Missing covariate column(s) in colData: ",
      paste(missing_cov, collapse = ", ")
    )
  }
}
validate_covariates(sce_full, covariates)

build_pred <- function(sce_ct, counts_ct, cftr_gene, covariates_to_use = NULL, scale_factor = 1000, celltype_name = NULL) {
  donor_ids <- as.character(sce_ct$donor_id)
  lib_size <- colSums(counts_ct)

  feat_names <- SummarizedExperiment::rowData(sce_ct)$feature_name
  cftr_idx <- which(feat_names == cftr_gene)
  if (length(cftr_idx) == 0) stop("CFTR not found in feature_name")

  cftr_scaled <- as.numeric((counts_ct[cftr_idx, ] / lib_size) * scale_factor)

  df_cftr <- data.frame(donor_id = donor_ids, cftr_scaled = cftr_scaled)
  mean_by_donor <- df_cftr %>% group_by(donor_id) %>% summarise(mean_cftr_scaled = mean(cftr_scaled), .groups = "drop")
  df_cftr <- left_join(df_cftr, mean_by_donor, by = "donor_id")
  df_cftr$CFTR_centered <- df_cftr$cftr_scaled - df_cftr$mean_cftr_scaled

  pred_data <- data.frame(CFTR_centered = df_cftr$CFTR_centered)
  if (!is.null(covariates_to_use) && length(covariates_to_use) > 0) {
    for (cv in covariates_to_use) {
      cv_vec <- SummarizedExperiment::colData(sce_ct)[[cv]]
      if (anyNA(cv_vec)) {
        stop(
          "Covariate '", cv, "' has NA values for cell type '",
          celltype_name, "'."
        )
      }
      pred_data[[cv]] <- cv_vec
    }
  }

  mm <- model.matrix(~ ., data = pred_data)

  var_cols <- apply(mm, 2, var)
  int_idx <- which(colnames(mm) == "(Intercept)")
  if (length(int_idx) == 1) {
    zero_var <- names(var_cols[-int_idx])[var_cols[-int_idx] == 0]
    if (length(zero_var) > 0) mm <- mm[, !colnames(mm) %in% zero_var, drop = FALSE]
  }

  list(pred = mm, id = donor_ids, offset = as.numeric(lib_size), cftr_pct = mean(counts_ct[cftr_idx, ] > 0) * 100)
}

run_model <- function(celltype_name, sce_all, counts_all, cftr_gene = "CFTR", covariates_to_use = NULL, scale_factor = 1000, ncore = 1, opt = "lbfgs", fallback_to_trust = TRUE, use_hl_for_low_mfs = TRUE, low_mfs_threshold = 30) {
  idx <- which(sce_all$cell_type == celltype_name)
  if (length(idx) == 0) return(NULL)

  sce_ct <- sce_all[, idx]
  counts_ct <- counts_all[, idx]

  ord <- order(as.character(sce_ct$donor_id))
  sce_ct <- sce_ct[, ord]
  counts_ct <- counts_ct[, ord]

  n_cells <- ncol(counts_ct)
  n_donors <- length(unique(sce_ct$donor_id))
  mfs <- n_cells / pmax(n_donors, 1)
  use_hl <- isTRUE(use_hl_for_low_mfs) && is.finite(mfs) && (mfs < low_mfs_threshold)
  fit_engine <- if (use_hl) "HL" else "LN"

  pred_obj <- build_pred(sce_ct, counts_ct, cftr_gene, covariates_to_use, scale_factor, celltype_name)

  fit_with_opt <- function(opt_value) {
    if (use_hl) {
      scRoPE::scrope_hl(
        count = counts_ct,
        id = pred_obj$id,
        pred = pred_obj$pred,
        offset = pred_obj$offset,
        opt = opt_value,
        ncore = ncore,
        verbose = TRUE
      )
    } else {
      scRoPE::scrope(
        count = counts_ct,
        id = pred_obj$id,
        pred = pred_obj$pred,
        offset = pred_obj$offset,
        opt = opt_value,
        ncore = ncore,
        allow_per_gene_switch = FALSE,
        verbose = TRUE
      )
    }
  }

  used_opt <- opt
  fallback_triggered <- FALSE
  if (use_hl) {
    message(
      "Cell type '", celltype_name, "': mfs=", round(mfs, 2),
      " < ", low_mfs_threshold, " -> using scrope_hl."
    )
    re_obj <- fit_with_opt(opt)
  } else {
    re_obj <- tryCatch(
      fit_with_opt(opt),
      error = function(e) {
        if (fallback_to_trust && identical(opt, "lbfgs")) {
          message(
            "scRoPE failed with opt='lbfgs' for cell type '", celltype_name,
            "'. Retrying with opt='trust'. Error: ", conditionMessage(e)
          )
          used_opt <<- "trust"
          fallback_triggered <<- TRUE
          fit_with_opt("trust")
        } else {
          stop(e)
        }
      }
    )
  }

  feat_names <- SummarizedExperiment::rowData(sce_ct)$feature_name
  match_idx <- match(re_obj$summary$gene, rownames(counts_ct))
  re_obj$summary$feature_name <- feat_names[match_idx]

  frac_nonzero_vec <- rowSums(counts_ct > 0) / n_cells * 100
  names(frac_nonzero_vec) <- rownames(counts_ct)
  re_obj$summary$pct_cells_nonzero <- frac_nonzero_vec[re_obj$summary$gene]

  re_obj_naive <- re_obj
  re_obj_robust <- re_obj

  pick_first_col <- function(df, candidates) {
    hit <- candidates[candidates %in% colnames(df)]
    if (length(hit) == 0) return(NULL)
    hit[[1]]
  }
  rank_idx <- function(x, n) {
    if (is.null(x) || !is.atomic(x) || length(x) != n) return(seq_len(n))
    base::order(x, na.last = TRUE)
  }

  naive_p_col <- pick_first_col(re_obj_naive$summary, c("p_naive_CFTR_centered", "p_CFTR_centered"))
  robust_p_col <- pick_first_col(re_obj_robust$summary, c("p_robust_CFTR_centered", "p_CFTR_centered"))

  if (!is.null(naive_p_col)) {
    re_obj_naive$summary$adj_p_cftr_centered <- p.adjust(re_obj_naive$summary[[naive_p_col]], method = "BH")
  } else {
    re_obj_naive$summary$adj_p_cftr_centered <- rep(NA_real_, nrow(re_obj_naive$summary))
  }

  if (!is.null(robust_p_col)) {
    re_obj_robust$summary$adj_p_cftr_centered <- p.adjust(re_obj_robust$summary[[robust_p_col]], method = "BH")
  } else {
    re_obj_robust$summary$adj_p_cftr_centered <- rep(NA_real_, nrow(re_obj_robust$summary))
  }

  if (all(c("se_CFTR_centered", "se_robust_CFTR_centered") %in% colnames(re_obj_robust$summary))) {
    re_obj_robust$summary$adj_factor <- re_obj_robust$summary$se_robust_CFTR_centered / re_obj_robust$summary$se_CFTR_centered
  }

  list(
    naive = list(
      re_obj = re_obj_naive,
      rank_tab = re_obj_naive$summary[rank_idx(re_obj_naive$summary$adj_p_cftr_centered, nrow(re_obj_naive$summary)), ],
      n_cells = n_cells,
      n_donors = n_donors,
      mfs = mfs,
      cftr_pct_express = pred_obj$cftr_pct,
      scale_factor_used = scale_factor,
      optimizer_used = used_opt,
      optimizer_fallback_triggered = fallback_triggered,
      fit_engine = fit_engine
    ),
    robust = list(
      re_obj = re_obj_robust,
      rank_tab = re_obj_robust$summary[rank_idx(re_obj_robust$summary$adj_p_cftr_centered, nrow(re_obj_robust$summary)), ],
      n_cells = n_cells,
      n_donors = n_donors,
      mfs = mfs,
      cftr_pct_express = pred_obj$cftr_pct,
      scale_factor_used = scale_factor,
      optimizer_used = used_opt,
      optimizer_fallback_triggered = fallback_triggered,
      fit_engine = fit_engine
    )
  )
}

naive_path <- file.path(output_root, "results_list_ct_A2_scrope.rds")
robust_path <- file.path(output_root, "results_list_ct_A_S2_scrope.rds")
partial_naive_path <- file.path(output_root, "results_list_ct_A2_scrope.partial.rds")
partial_robust_path <- file.path(output_root, "results_list_ct_A_S2_scrope.partial.rds")

if (!overwrite && !rerun_low_mfs_only && file.exists(naive_path) && file.exists(robust_path)) {
  message("Skipping A2 / A_S2 because outputs already exist.")
  quit(save = "no", status = 0)
}
if (rerun_low_mfs_only && !(file.exists(naive_path) && file.exists(robust_path))) {
  stop("--rerun-low-mfs-only requires existing A2/A_S2 output files.")
}

message("Running model A2 / A_S2 with covariates: ", paste(covariates, collapse = ", "))
message("Using ncore = ", ncore_to_use)
message("Using opt = ", opt_to_use)
message("fallback_to_trust = ", fallback_to_trust)
message("use_hl_for_low_mfs = ", use_hl_for_low_mfs, " | low_mfs_threshold = ", low_mfs_threshold)
message("rerun_low_mfs_only = ", rerun_low_mfs_only)

results_naive <- list()
results_robust <- list()
if (file.exists(naive_path) && file.exists(robust_path)) {
  results_naive <- readRDS(naive_path)
  results_robust <- readRDS(robust_path)
  if (rerun_low_mfs_only) {
    message("Loaded existing outputs; will rerun only low-mfs cell types.")
  }
}
if (resume && !rerun_low_mfs_only && file.exists(partial_naive_path) && file.exists(partial_robust_path)) {
  message("Resuming from partial files for A2 / A_S2")
  results_naive <- readRDS(partial_naive_path)
  results_robust <- readRDS(partial_robust_path)
}

for (ct in target_celltypes) {
  ct_mfs <- unname(mfs_lookup[ct])
  ct_is_low_mfs <- is.finite(ct_mfs) && (ct_mfs < low_mfs_threshold)

  if (rerun_low_mfs_only && !ct_is_low_mfs) {
    message("Skipping non-low-mfs cell type: ", ct, " (mfs=", round(ct_mfs, 2), ")")
    next
  }
  if (!rerun_low_mfs_only && !is.null(results_naive[[ct]]) && !is.null(results_robust[[ct]])) {
    message("Skipping already completed cell type: ", ct)
    next
  }

  message("Running cell type: ", ct, " (mfs=", round(ct_mfs, 2), ")")
  res <- run_model(
    celltype_name = ct,
    sce_all = sce_full,
    counts_all = counts_full,
    cftr_gene = ana$coexpression$target_gene,
    covariates_to_use = covariates,
    scale_factor = ana$coexpression$scale_factor,
    ncore = ncore_to_use,
    opt = opt_to_use,
    fallback_to_trust = fallback_to_trust,
    use_hl_for_low_mfs = use_hl_for_low_mfs,
    low_mfs_threshold = low_mfs_threshold
  )

  if (!is.null(res)) {
    results_naive[[ct]] <- res$naive
    results_robust[[ct]] <- res$robust
    saveRDS(results_naive, partial_naive_path)
    saveRDS(results_robust, partial_robust_path)
  }
}

saveRDS(results_naive, naive_path)
saveRDS(results_robust, robust_path)
if (file.exists(partial_naive_path)) file.remove(partial_naive_path)
if (file.exists(partial_robust_path)) file.remove(partial_robust_path)

dir.create(file.path(output_root, "co-ex"), recursive = TRUE, showWarnings = FALSE)
write.csv(
  data.frame(model = "A2", covariates = paste(covariates, collapse = ", "), stringsAsFactors = FALSE),
  file.path(output_root, "co-ex", "covariate_model_manifest.csv"),
  row.names = FALSE
)

message("Co-expression A2/A_S2 stage complete.")
message("Wrote: ", naive_path)
message("Wrote: ", robust_path)
