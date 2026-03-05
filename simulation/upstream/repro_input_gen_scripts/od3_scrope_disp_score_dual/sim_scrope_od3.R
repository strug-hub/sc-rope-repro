#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(scRoPE))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(doParallel))
suppressPackageStartupMessages(library(doRNG))
suppressPackageStartupMessages(library(foreach))

grab_numeric <- function(row, name) {
  if (!is.null(row) && name %in% colnames(row)) {
    return(as.numeric(row[[name]]))
  }
  NA_real_
}

grab_status <- function(row, prefix, term) {
  col <- if (nzchar(term)) paste0(prefix, "_", term) else prefix
  if (!is.null(row) && col %in% colnames(row)) {
    return(row[[col]])
  }
  NA
}

resolve_hl_col <- function(summary_row, prefix, term) {
  suffix <- if (nzchar(term)) paste0("_", term) else ""
  direct <- paste0(prefix, suffix)
  if (!is.null(summary_row) && direct %in% colnames(summary_row)) {
    return(direct)
  }
  alt_prefix <- switch(prefix,
    "p_hl_wald_adj" = "p_robust",
    "hl_wald_adj" = "wald_stat",
    "hl_wald_success" = "wald_success",
    "hl_wald_failure" = "wald_failure",
    prefix
  )
  alt <- paste0(alt_prefix, suffix)
  if (!is.null(summary_row) && alt %in% colnames(summary_row)) {
    return(alt)
  }
  NA_character_
}

grab_hl_numeric <- function(summary_row, prefix, term) {
  col <- resolve_hl_col(summary_row, prefix, term)
  if (!is.na(col)) {
    return(grab_numeric(summary_row, col))
  }
  NA_real_
}

grab_hl_raw <- function(summary_row, prefix, term) {
  col <- resolve_hl_col(summary_row, prefix, term)
  if (!is.na(col) && !is.null(summary_row) && col %in% colnames(summary_row)) {
    return(summary_row[[col]])
  }
  NA
}

get_success_rate <- function(sim_df, cols) {
  df <- sim_df
  if ("status" %in% colnames(df)) {
    df <- df[df$status == "success", , drop = FALSE]
  }
  vapply(cols, function(col) {
    if (!nzchar(col) || !col %in% colnames(df)) {
      return(NA_real_)
    }
    vals <- df[[col]]
    if (length(vals) == 0) {
      return(NA_real_)
    }
    success <- ifelse(is.na(vals), 0, vals != 0)
    mean(success)
  }, numeric(1))
}

simulate_and_compare <- function(rep_id, sig2_min, sig2_max, phi_min, phi_max, CPS, ng, lambda_s,
                                 effcell = 0, effsub = 0, p_cutoff = 0.05) {
  fs <- rpois(ng, CPS)
  fs[fs == 0] <- 1
  n <- sum(fs)

  df <- data.frame(num = seq_len(n))
  df$x <- rnorm(n)
  zt <- rbinom(ng, 1, 0.5)
  df$z <- rep(zt, times = fs)
  df$id <- rep(seq_len(ng), times = fs)

  sig2_i <- runif(ng, min = sig2_min, max = sig2_max)
  shape_subj <- 1 / (exp(sig2_i) - 1)
  rate_subj <- 1 / (exp(sig2_i / 2) * (exp(sig2_i) - 1))
  omega_i <- rgamma(ng, shape = shape_subj, rate = rate_subj)
  df$ref <- rep(omega_i, times = fs)

  phi_i <- runif(ng, min = phi_min, max = phi_max)
  df$phi_i <- rep(phi_i, times = fs)
  df$wincell <- rgamma(n, shape = 1 / df$phi_i, rate = 1 / df$phi_i)
  df$offset <- 1

  eta_ij <- lambda_s + effcell * df$x + effsub * df$z + log(df$ref) + log(df$wincell)
  mu <- exp(eta_ij)
  df$y <- rpois(n, lambda = mu)

  pred <- cbind("(Intercept)" = 1, x = df$x, z = df$z)

  count_mat <- Matrix::Matrix(matrix(df$y, nrow = 1), sparse = TRUE)
  rownames(count_mat) <- "gene1"
  colnames(count_mat) <- paste0("cell", seq_len(n))

  sc_ln <- scRoPE:::scrope(
    count = count_mat,
    id = df$id,
    pred = pred,
    offset = df$offset,
    ncore = 1,
    verbose = FALSE,
    cpc = 0,
    mincp = 1,
    allow_per_gene_switch = FALSE,
    use_betas = "final_betas",
    additional_tests = c("score", "lrt"),
    lrt_include_scale = TRUE,
    keep_diagnostics = FALSE
  )
  sc_ln_summary <- sc_ln$summary[1, , drop = FALSE]
  sc_ln_overdisp <- sc_ln$overdispersion[1, , drop = FALSE]

  sc_hl <- scRoPE:::scrope_hl(
    count = count_mat,
    id = df$id,
    pred = pred,
    offset = df$offset,
    ncore = 1,
    verbose = FALSE,
    cpc = 0,
    mincp = 1,
    additional_tests = c("score", "lrt"),
    lrt_include_scale = TRUE,
    keep_diagnostics = FALSE
  )
  sc_hl_summary <- sc_hl$summary[1, , drop = FALSE]
  sc_hl_overdisp <- sc_hl$overdispersion[1, , drop = FALSE]

  nebula_ln <- scRoPE::nebula(
    count = count_mat,
    id = df$id,
    pred = pred,
    offset = df$offset,
    model = "NBGMM",
    method = "LN",
    verbose = FALSE,
    cpc = 0,
    mincp = 1,
    ncore = 1
  )
  nebula_ln_summary <- nebula_ln$summary[1, , drop = FALSE]
  nebula_ln_overdisp <- nebula_ln$overdispersion[1, , drop = FALSE]

  nebula_hl <- scRoPE::nebula(
    count = count_mat,
    id = df$id,
    pred = pred,
    offset = df$offset,
    model = "NBGMM",
    method = "HL",
    verbose = FALSE,
    cpc = 0,
    mincp = 1,
    ncore = 1
  )
  nebula_hl_summary <- nebula_hl$summary[1, , drop = FALSE]
  nebula_hl_overdisp <- nebula_hl$overdispersion[1, , drop = FALSE]

  data.frame(
    p_nebula_LN_x = grab_numeric(nebula_ln_summary, "p_x"),
    p_nebula_LN_z = grab_numeric(nebula_ln_summary, "p_z"),
    beta_nebula_LN_x = grab_numeric(nebula_ln_summary, "logFC_x"),
    beta_nebula_LN_z = grab_numeric(nebula_ln_summary, "logFC_z"),
    p_nebula_HL_x = grab_numeric(nebula_hl_summary, "p_x"),
    p_nebula_HL_z = grab_numeric(nebula_hl_summary, "p_z"),
    beta_nebula_HL_x = grab_numeric(nebula_hl_summary, "logFC_x"),
    beta_nebula_HL_z = grab_numeric(nebula_hl_summary, "logFC_z"),

    p_scrope_ln_wald_x = grab_numeric(sc_ln_summary, "p_robust_x"),
    p_scrope_ln_wald_z = grab_numeric(sc_ln_summary, "p_robust_z"),
    p_scrope_ln_score_x = grab_numeric(sc_ln_summary, "p_score_adj_x"),
    p_scrope_ln_score_z = grab_numeric(sc_ln_summary, "p_score_adj_z"),
    p_scrope_ln_lrt_x = grab_numeric(sc_ln_summary, "p_lrt_adj_x"),
    p_scrope_ln_lrt_z = grab_numeric(sc_ln_summary, "p_lrt_adj_z"),
    beta_scrope_ln_x = grab_numeric(sc_ln_summary, "logFC_x"),
    beta_scrope_ln_z = grab_numeric(sc_ln_summary, "logFC_z"),
    scrope_ln_wald_stat_x = grab_numeric(sc_ln_summary, "wald_stat_x"),
    scrope_ln_wald_stat_z = grab_numeric(sc_ln_summary, "wald_stat_z"),
    scrope_ln_score_stat_x = grab_numeric(sc_ln_summary, "score_adj_x"),
    scrope_ln_score_stat_z = grab_numeric(sc_ln_summary, "score_adj_z"),
    scrope_ln_lrt_stat_x = grab_numeric(sc_ln_summary, "lrt_adj_x"),
    scrope_ln_lrt_stat_z = grab_numeric(sc_ln_summary, "lrt_adj_z"),
    scrope_ln_lrt_scale_x = grab_numeric(sc_ln_summary, "lrt_scale_x"),
    scrope_ln_lrt_scale_z = grab_numeric(sc_ln_summary, "lrt_scale_z"),
    scrope_ln_lrt_method_x = grab_status(sc_ln_summary, "lrt_method", "x"),
    scrope_ln_lrt_method_z = grab_status(sc_ln_summary, "lrt_method", "z"),
    scrope_ln_wald_success_x = grab_status(sc_ln_summary, "wald_success", "x"),
    scrope_ln_wald_success_z = grab_status(sc_ln_summary, "wald_success", "z"),
    scrope_ln_wald_failure_x = grab_status(sc_ln_summary, "wald_failure", "x"),
    scrope_ln_wald_failure_z = grab_status(sc_ln_summary, "wald_failure", "z"),
    scrope_ln_score_success_x = grab_status(sc_ln_summary, "score_success", "x"),
    scrope_ln_score_success_z = grab_status(sc_ln_summary, "score_success", "z"),
    scrope_ln_score_failure_x = grab_status(sc_ln_summary, "score_failure", "x"),
    scrope_ln_score_failure_z = grab_status(sc_ln_summary, "score_failure", "z"),
    scrope_ln_lrt_success_x = grab_status(sc_ln_summary, "lrt_success", "x"),
    scrope_ln_lrt_success_z = grab_status(sc_ln_summary, "lrt_success", "z"),
    scrope_ln_lrt_failure_x = grab_status(sc_ln_summary, "lrt_failure", "x"),
    scrope_ln_lrt_failure_z = grab_status(sc_ln_summary, "lrt_failure", "z"),
    scrope_ln_test_status = grab_status(sc_ln_summary, "test_status", ""),
    scrope_ln_test_failure_detail = grab_status(sc_ln_summary, "test_failure_detail", ""),
    overdisp_scrope_ln_Subject = grab_numeric(sc_ln_overdisp, "Subject"),
    overdisp_scrope_ln_Cell = grab_numeric(sc_ln_overdisp, "Cell"),

    p_scrope_hl_wald_x = grab_hl_numeric(sc_hl_summary, "p_hl_wald_adj", "x"),
    p_scrope_hl_wald_z = grab_hl_numeric(sc_hl_summary, "p_hl_wald_adj", "z"),
    p_scrope_hl_score_x = grab_hl_numeric(sc_hl_summary, "p_hl_score", "x"),
    p_scrope_hl_score_z = grab_hl_numeric(sc_hl_summary, "p_hl_score", "z"),
    p_scrope_hl_lrt_x = grab_hl_numeric(sc_hl_summary, "p_hl_lrt", "x"),
    p_scrope_hl_lrt_z = grab_hl_numeric(sc_hl_summary, "p_hl_lrt", "z"),
    beta_scrope_hl_x = grab_numeric(sc_hl_summary, "logFC_x"),
    beta_scrope_hl_z = grab_numeric(sc_hl_summary, "logFC_z"),
    scrope_hl_wald_stat_x = grab_hl_numeric(sc_hl_summary, "hl_wald_adj", "x"),
    scrope_hl_wald_stat_z = grab_hl_numeric(sc_hl_summary, "hl_wald_adj", "z"),
    scrope_hl_score_stat_x = grab_hl_numeric(sc_hl_summary, "hl_score_adj", "x"),
    scrope_hl_score_stat_z = grab_hl_numeric(sc_hl_summary, "hl_score_adj", "z"),
    scrope_hl_lrt_stat_x = grab_hl_numeric(sc_hl_summary, "hl_lrt_adj", "x"),
    scrope_hl_lrt_stat_z = grab_hl_numeric(sc_hl_summary, "hl_lrt_adj", "z"),
    scrope_hl_lrt_scale_x = grab_hl_numeric(sc_hl_summary, "hl_lrt_scale", "x"),
    scrope_hl_lrt_scale_z = grab_hl_numeric(sc_hl_summary, "hl_lrt_scale", "z"),
    scrope_hl_lrt_method_x = grab_hl_raw(sc_hl_summary, "hl_lrt_method", "x"),
    scrope_hl_lrt_method_z = grab_hl_raw(sc_hl_summary, "hl_lrt_method", "z"),
    scrope_hl_wald_success_x = grab_hl_numeric(sc_hl_summary, "hl_wald_success", "x"),
    scrope_hl_wald_success_z = grab_hl_numeric(sc_hl_summary, "hl_wald_success", "z"),
    scrope_hl_wald_failure_x = grab_hl_raw(sc_hl_summary, "hl_wald_failure", "x"),
    scrope_hl_wald_failure_z = grab_hl_raw(sc_hl_summary, "hl_wald_failure", "z"),
    scrope_hl_score_success_x = grab_hl_numeric(sc_hl_summary, "hl_score_success", "x"),
    scrope_hl_score_success_z = grab_hl_numeric(sc_hl_summary, "hl_score_success", "z"),
    scrope_hl_score_failure_x = grab_hl_raw(sc_hl_summary, "hl_score_failure", "x"),
    scrope_hl_score_failure_z = grab_hl_raw(sc_hl_summary, "hl_score_failure", "z"),
    scrope_hl_lrt_success_x = grab_hl_numeric(sc_hl_summary, "hl_lrt_success", "x"),
    scrope_hl_lrt_success_z = grab_hl_numeric(sc_hl_summary, "hl_lrt_success", "z"),
    scrope_hl_lrt_failure_x = grab_hl_raw(sc_hl_summary, "hl_lrt_failure", "x"),
    scrope_hl_lrt_failure_z = grab_hl_raw(sc_hl_summary, "hl_lrt_failure", "z"),
    scrope_hl_test_status = grab_hl_raw(sc_hl_summary, "test_status", ""),
    scrope_hl_test_failure_detail = grab_hl_raw(sc_hl_summary, "test_failure_detail", ""),
    overdisp_scrope_hl_Subject = grab_numeric(sc_hl_overdisp, "Subject"),
    overdisp_scrope_hl_Cell = grab_numeric(sc_hl_overdisp, "Cell"),

    overdisp_nebula_LN_Subject = grab_numeric(nebula_ln_overdisp, "Subject"),
    overdisp_nebula_LN_Cell = grab_numeric(nebula_ln_overdisp, "Cell"),
    overdisp_nebula_HL_Subject = grab_numeric(nebula_hl_overdisp, "Subject"),
    overdisp_nebula_HL_Cell = grab_numeric(nebula_hl_overdisp, "Cell"),

    sig2_min = sig2_min,
    sig2_max = sig2_max,
    phi_min = phi_min,
    phi_max = phi_max,
    CPS = CPS,
    ng = ng,
    effcell = effcell,
    effsub = effsub,
    p_cutoff = p_cutoff,
    lambda_s = lambda_s
  )
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Please provide the parameter file as the only argument.")
}

param_file <- args[1]
params <- read.table(param_file, header = FALSE)
if (ncol(params) < 12) {
  stop("Parameter file must have 12 columns: sig2_min sig2_max phi_min phi_max CPS n_reps ng n_cores effcell effsub p_cutoff lambda_s")
}

n_cores <- as.integer(params[1, 8])
if (is.na(n_cores) || n_cores < 1) n_cores <- 1
cl <- NULL
if (n_cores == 1) {
  registerDoSEQ()
} else {
  use_fork <- identical(Sys.getenv("SIM_USE_FORK_CLUSTER", ""), "1") && .Platform$OS.type == "unix"
  if (use_fork) {
    cl <- parallel::makeForkCluster(n_cores)
  } else {
    cl <- makeCluster(n_cores)
  }
  registerDoParallel(cl)
}
registerDoRNG(seed = 2024)

n_reps <- as.integer(params[1, 6])
if (is.na(n_reps) || n_reps < 1) {
  stop("Invalid number of replicates in parameter file.")
}

param_grid <- expand.grid(param_index = seq_len(nrow(params)), rep = seq_len(n_reps))

simulation_results <- foreach(
  idx = seq_len(nrow(param_grid)), .combine = "rbind",
  .packages = c("scRoPE", "Matrix")
) %dorng% {
  param_idx <- param_grid$param_index[idx]
  rep_id <- param_grid$rep[idx]

  sig2_min <- as.numeric(params[param_idx, 1])
  sig2_max <- as.numeric(params[param_idx, 2])
  phi_min <- as.numeric(params[param_idx, 3])
  phi_max <- as.numeric(params[param_idx, 4])
  CPS <- as.numeric(params[param_idx, 5])
  ng <- as.integer(params[param_idx, 7])
  effcell <- as.numeric(params[param_idx, 9])
  effsub <- as.numeric(params[param_idx, 10])
  p_cutoff <- as.numeric(params[param_idx, 11])
  lambda_s <- as.numeric(params[param_idx, 12])

  tryCatch({
    res <- simulate_and_compare(
      rep_id = rep_id,
      sig2_min = sig2_min,
      sig2_max = sig2_max,
      phi_min = phi_min,
      phi_max = phi_max,
      CPS = CPS,
      ng = ng,
      lambda_s = lambda_s,
      effcell = effcell,
      effsub = effsub,
      p_cutoff = p_cutoff
    )
    res$replicate <- rep_id
    res$param_idx <- param_idx
    res$status <- "success"
    res$error_message <- NA_character_
    res$error_call <- NA_character_
    res
  }, error = function(e) {
    data.frame(
      p_nebula_LN_x = NA_real_,
      p_nebula_LN_z = NA_real_,
      beta_nebula_LN_x = NA_real_,
      beta_nebula_LN_z = NA_real_,
      p_nebula_HL_x = NA_real_,
      p_nebula_HL_z = NA_real_,
      beta_nebula_HL_x = NA_real_,
      beta_nebula_HL_z = NA_real_,

      p_scrope_ln_wald_x = NA_real_,
      p_scrope_ln_wald_z = NA_real_,
      p_scrope_ln_score_x = NA_real_,
      p_scrope_ln_score_z = NA_real_,
      p_scrope_ln_lrt_x = NA_real_,
      p_scrope_ln_lrt_z = NA_real_,
      beta_scrope_ln_x = NA_real_,
      beta_scrope_ln_z = NA_real_,
      scrope_ln_wald_stat_x = NA_real_,
      scrope_ln_wald_stat_z = NA_real_,
      scrope_ln_score_stat_x = NA_real_,
      scrope_ln_score_stat_z = NA_real_,
      scrope_ln_lrt_stat_x = NA_real_,
      scrope_ln_lrt_stat_z = NA_real_,
      scrope_ln_lrt_scale_x = NA_real_,
      scrope_ln_lrt_scale_z = NA_real_,
      scrope_ln_lrt_method_x = NA,
      scrope_ln_lrt_method_z = NA,
      scrope_ln_wald_success_x = NA,
      scrope_ln_wald_success_z = NA,
      scrope_ln_wald_failure_x = NA,
      scrope_ln_wald_failure_z = NA,
      scrope_ln_score_success_x = NA,
      scrope_ln_score_success_z = NA,
      scrope_ln_score_failure_x = NA,
      scrope_ln_score_failure_z = NA,
      scrope_ln_lrt_success_x = NA,
      scrope_ln_lrt_success_z = NA,
      scrope_ln_lrt_failure_x = NA,
      scrope_ln_lrt_failure_z = NA,
      scrope_ln_test_status = NA,
      scrope_ln_test_failure_detail = NA,
      overdisp_scrope_ln_Subject = NA_real_,
      overdisp_scrope_ln_Cell = NA_real_,

      p_scrope_hl_wald_x = NA_real_,
      p_scrope_hl_wald_z = NA_real_,
      p_scrope_hl_score_x = NA_real_,
      p_scrope_hl_score_z = NA_real_,
      p_scrope_hl_lrt_x = NA_real_,
      p_scrope_hl_lrt_z = NA_real_,
      beta_scrope_hl_x = NA_real_,
      beta_scrope_hl_z = NA_real_,
      scrope_hl_wald_stat_x = NA_real_,
      scrope_hl_wald_stat_z = NA_real_,
      scrope_hl_score_stat_x = NA_real_,
      scrope_hl_score_stat_z = NA_real_,
      scrope_hl_lrt_stat_x = NA_real_,
      scrope_hl_lrt_stat_z = NA_real_,
      scrope_hl_lrt_scale_x = NA_real_,
      scrope_hl_lrt_scale_z = NA_real_,
      scrope_hl_lrt_method_x = NA,
      scrope_hl_lrt_method_z = NA,
      scrope_hl_wald_success_x = NA,
      scrope_hl_wald_success_z = NA,
      scrope_hl_wald_failure_x = NA,
      scrope_hl_wald_failure_z = NA,
      scrope_hl_score_success_x = NA,
      scrope_hl_score_success_z = NA,
      scrope_hl_score_failure_x = NA,
      scrope_hl_score_failure_z = NA,
      scrope_hl_lrt_success_x = NA,
      scrope_hl_lrt_success_z = NA,
      scrope_hl_lrt_failure_x = NA,
      scrope_hl_lrt_failure_z = NA,
      scrope_hl_test_status = NA,
      scrope_hl_test_failure_detail = NA,
      overdisp_scrope_hl_Subject = NA_real_,
      overdisp_scrope_hl_Cell = NA_real_,

      overdisp_nebula_LN_Subject = NA_real_,
      overdisp_nebula_LN_Cell = NA_real_,
      overdisp_nebula_HL_Subject = NA_real_,
      overdisp_nebula_HL_Cell = NA_real_,

      sig2_min = sig2_min,
      sig2_max = sig2_max,
      phi_min = phi_min,
      phi_max = phi_max,
      CPS = CPS,
      ng = ng,
      effcell = effcell,
      effsub = effsub,
      p_cutoff = p_cutoff,
      lambda_s = lambda_s,
      replicate = rep_id,
      param_idx = param_idx,
      status = "failed",
      error_message = conditionMessage(e),
      error_call = paste(deparse(conditionCall(e)), collapse = " ")
    )
  })
}

if (!is.null(cl)) stopCluster(cl)

format_num <- function(x) {
  gsub("-", "neg", gsub("\\.", "p", as.character(x)))
}

get_error_rate <- function(sim_df, cols, success_cols = NULL) {
  if ("status" %in% colnames(sim_df)) {
    sim_df <- sim_df[sim_df$status == "success", , drop = FALSE]
  }
  if (nrow(sim_df) == 0) {
    return(rep(NA_real_, length(cols)))
  }
  rates <- numeric(length(cols))
  for (idx in seq_along(cols)) {
    col <- cols[idx]
    if (!col %in% colnames(sim_df)) {
      rates[idx] <- NA_real_
      next
    }
    mask <- rep(TRUE, nrow(sim_df))
    if (!is.null(success_cols) && length(success_cols) >= idx) {
      success_col <- success_cols[idx]
      if (!is.null(success_col) && success_col %in% colnames(sim_df)) {
        success_vals <- sim_df[[success_col]]
        mask <- ifelse(is.na(success_vals), FALSE, success_vals != 0)
      }
    }
    pvals <- sim_df[[col]]
    cutoff <- sim_df$p_cutoff
    valid <- mask & !is.na(pvals) & !is.na(cutoff)
    rates[idx] <- if (any(valid)) {
      mean(pvals[valid] < cutoff[valid])
    } else {
      NA_real_
    }
  }
  rates
}

mean_or_na <- function(x) {
  if (all(is.na(x))) {
    return(NA_real_)
  }
  mean(x, na.rm = TRUE)
}

collect_dispersion <- function(sim_df, subject_col, cell_col) {
  if ("status" %in% colnames(sim_df)) {
    sim_df <- sim_df[sim_df$status == "success", , drop = FALSE]
  }
  data.frame(
    Subject = mean_or_na(sim_df[[subject_col]]),
    Cell = mean_or_na(sim_df[[cell_col]])
  )
}

save_root <- Sys.getenv("SIM_SAND_SAVE_ROOT", unset = ".")
output_dir <- file.path(save_root, "sim_sand", "out", "sim_disp_dual", "sim_od3_scrope_dual")
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

for (idx in unique(simulation_results$param_idx)) {
  slice <- simulation_results[simulation_results$param_idx == idx, , drop = FALSE]
  num_failed <- sum(slice$status != "success", na.rm = TRUE)
  slice_success <- slice[slice$status == "success", , drop = FALSE]

  nebula_ln_rates <- get_error_rate(slice, c("p_nebula_LN_x", "p_nebula_LN_z"))
  nebula_hl_rates <- get_error_rate(slice, c("p_nebula_HL_x", "p_nebula_HL_z"))

  sc_ln_wald_rates <- get_error_rate(slice, c("p_scrope_ln_wald_x", "p_scrope_ln_wald_z"),
    success_cols = c("scrope_ln_wald_success_x", "scrope_ln_wald_success_z")
  )
  sc_ln_score_rates <- get_error_rate(slice, c("p_scrope_ln_score_x", "p_scrope_ln_score_z"),
    success_cols = c("scrope_ln_score_success_x", "scrope_ln_score_success_z")
  )
  sc_ln_lrt_rates <- get_error_rate(slice, c("p_scrope_ln_lrt_x", "p_scrope_ln_lrt_z"),
    success_cols = c("scrope_ln_lrt_success_x", "scrope_ln_lrt_success_z")
  )

  sc_hl_wald_rates <- get_error_rate(slice, c("p_scrope_hl_wald_x", "p_scrope_hl_wald_z"),
    success_cols = c("scrope_hl_wald_success_x", "scrope_hl_wald_success_z")
  )
  sc_hl_score_rates <- get_error_rate(slice, c("p_scrope_hl_score_x", "p_scrope_hl_score_z"),
    success_cols = c("scrope_hl_score_success_x", "scrope_hl_score_success_z")
  )
  sc_hl_lrt_rates <- get_error_rate(slice, c("p_scrope_hl_lrt_x", "p_scrope_hl_lrt_z"),
    success_cols = c("scrope_hl_lrt_success_x", "scrope_hl_lrt_success_z")
  )

  sc_ln_wald_success <- get_success_rate(slice, c("scrope_ln_wald_success_x", "scrope_ln_wald_success_z"))
  sc_ln_score_success <- get_success_rate(slice, c("scrope_ln_score_success_x", "scrope_ln_score_success_z"))
  sc_ln_lrt_success <- get_success_rate(slice, c("scrope_ln_lrt_success_x", "scrope_ln_lrt_success_z"))

  sc_hl_wald_success <- get_success_rate(slice, c("scrope_hl_wald_success_x", "scrope_hl_wald_success_z"))
  sc_hl_score_success <- get_success_rate(slice, c("scrope_hl_score_success_x", "scrope_hl_score_success_z"))
  sc_hl_lrt_success <- get_success_rate(slice, c("scrope_hl_lrt_success_x", "scrope_hl_lrt_success_z"))

  row <- if (nrow(slice_success) > 0) slice_success[1, , drop = FALSE] else slice[1, , drop = FALSE]

  type1_error_rates <- data.frame(
    method = rep(
      c(
        "Nebula_LN", "Nebula_HL",
        "scRoPE_LN_Wald", "scRoPE_LN_Score", "scRoPE_LN_LRT",
        "scRoPE_HL_Wald", "scRoPE_HL_Score", "scRoPE_HL_LRT"
      ),
      each = 2
    ),
    predictor = rep(c("x", "z"), times = 8),
    error_rate = c(
      nebula_ln_rates,
      nebula_hl_rates,
      sc_ln_wald_rates,
      sc_ln_score_rates,
      sc_ln_lrt_rates,
      sc_hl_wald_rates,
      sc_hl_score_rates,
      sc_hl_lrt_rates
    ),
    success_rate = c(
      rep(1, 4),
      sc_ln_wald_success,
      sc_ln_score_success,
      sc_ln_lrt_success,
      sc_hl_wald_success,
      sc_hl_score_success,
      sc_hl_lrt_success
    ),
    sig2_min = row$sig2_min,
    sig2_max = row$sig2_max,
    phi_min = row$phi_min,
    phi_max = row$phi_max,
    CPS = row$CPS,
    ng = row$ng,
    effcell = row$effcell,
    effsub = row$effsub,
    p_cutoff = row$p_cutoff,
    lambda_s = row$lambda_s
  )

  file_stub <- sprintf(
    "scrope_dual_od3_sig2_min_%s_sig2_max_%s_phi_min_%s_phi_max_%s_CPS_%s_ng_%s_effcell_%s_effsub_%s_pcutoff_%s_lambda_%s.rds",
    format_num(row$sig2_min),
    format_num(row$sig2_max),
    format_num(row$phi_min),
    format_num(row$phi_max),
    format_num(row$CPS),
    format_num(row$ng),
    format_num(row$effcell),
    format_num(row$effsub),
    format_num(row$p_cutoff),
    format_num(row$lambda_s)
  )

  slice$param_idx <- NULL

  dispersion_summary <- rbind(
    scRoPE_LN = collect_dispersion(slice, "overdisp_scrope_ln_Subject", "overdisp_scrope_ln_Cell"),
    scRoPE_HL = collect_dispersion(slice, "overdisp_scrope_hl_Subject", "overdisp_scrope_hl_Cell"),
    Nebula_LN = collect_dispersion(slice, "overdisp_nebula_LN_Subject", "overdisp_nebula_LN_Cell"),
    Nebula_HL = collect_dispersion(slice, "overdisp_nebula_HL_Subject", "overdisp_nebula_HL_Cell")
  )

  saveRDS(
    list(
      type1_error_rates = type1_error_rates,
      simulation_results = slice,
      num_failed = num_failed,
      dispersion_summary = dispersion_summary
    ),
    file = file.path(output_dir, file_stub)
  )

  message(
    "Saved combined od3 scRoPE LN/HL results to ",
    file.path(output_dir, file_stub),
    "; failed replicates: ",
    num_failed
  )
}
