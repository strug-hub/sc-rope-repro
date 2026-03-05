#!/usr/bin/env Rscript

# Recreate the 3×20 toy simulations for base_scrope_c400 from scratch.
# Generates the exact datasets and analysis outputs that the original toy run
# produced (same RNG streams, same results) without needing prior .rds files.

suppressPackageStartupMessages(library(scRoPE))
suppressPackageStartupMessages(library(Matrix))

simulate_and_capture <- function(sig2, phi, CPS, ng, lambda_s,
                                 effcell = 0, effsub = 0, p_cutoff = 0.05) {
  fs <- rpois(ng, CPS)
  fs[fs == 0] <- 1
  n <- sum(fs)

  df <- data.frame(num = seq_len(n))
  df$x <- rnorm(n)
  zt <- rbinom(ng, 1, 0.5)
  df$z <- rep(zt, times = fs)
  df$id <- rep(seq_len(ng), times = fs)

  shape_subj <- 1 / (exp(sig2) - 1)
  rate_subj <- 1 / (exp(sig2 / 2) * (exp(sig2) - 1))
  omega_i <- rgamma(ng, shape = shape_subj, rate = rate_subj)
  df$ref <- rep(omega_i, times = fs)

  df$wincell <- rgamma(n, shape = 1 / phi, rate = 1 / phi)
  df$offset <- rep(1, n)

  eta_ij <- lambda_s + effcell * df$x + effsub * df$z + log(df$ref) + log(df$wincell)
  mu <- exp(eta_ij)
  df$y <- rpois(n, lambda = mu)

  pred <- cbind(Intercept = 1, x = df$x, z = df$z)
  colnames(pred) <- c("(Intercept)", "x", "z")

  count_mat <- Matrix::Matrix(matrix(df$y, nrow = 1), sparse = TRUE)
  rownames(count_mat) <- "gene1"
  colnames(count_mat) <- paste0("cell", seq_len(n))

  grab <- function(row, name) {
    if (!is.null(row) && name %in% colnames(row)) {
      return(as.numeric(row[[name]]))
    }
    NA_real_
  }

  sc_fit <- scRoPE::scrope(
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
    lrt = TRUE,
    lrt_include_scale = TRUE,
    keep_diagnostics = FALSE
  )

  sc_summary <- sc_fit$summary[1, , drop = FALSE]
  sc_overdisp <- sc_fit$overdispersion[1, , drop = FALSE]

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
  ln_summary <- nebula_ln$summary[1, , drop = FALSE]
  ln_overdisp <- nebula_ln$overdispersion[1, , drop = FALSE]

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
  hl_summary <- nebula_hl$summary[1, , drop = FALSE]
  hl_overdisp <- nebula_hl$overdispersion[1, , drop = FALSE]

  result_row <- data.frame(
    p_nebula_LN_x = grab(ln_summary, "p_x"),
    p_nebula_LN_z = grab(ln_summary, "p_z"),
    p_nebula_HL_x = grab(hl_summary, "p_x"),
    p_nebula_HL_z = grab(hl_summary, "p_z"),
    p_adj_wald_x = grab(sc_summary, "p_robust_x"),
    p_adj_wald_z = grab(sc_summary, "p_robust_z"),
    p_adj_lrt_x = grab(sc_summary, "p_lrt_adj_x"),
    p_adj_lrt_z = grab(sc_summary, "p_lrt_adj_z"),
    lrt_stat_x = grab(sc_summary, "lrt_adj_x"),
    lrt_stat_z = grab(sc_summary, "lrt_adj_z"),
    lrt_scale_x = grab(sc_summary, "lrt_scale_x"),
    lrt_scale_z = grab(sc_summary, "lrt_scale_z"),
    overdisp_nebula_LN_Subject = grab(ln_overdisp, "Subject"),
    overdisp_nebula_LN_Cell = grab(ln_overdisp, "Cell"),
    overdisp_nebula_HL_Subject = grab(hl_overdisp, "Subject"),
    overdisp_nebula_HL_Cell = grab(hl_overdisp, "Cell"),
    sig2 = sig2,
    phi = phi,
    CPS = CPS,
    ng = ng,
    effcell = effcell,
    effsub = effsub,
    p_cutoff = p_cutoff,
    lambda_s = lambda_s
  )

  list(
    result_row = result_row,
    data = list(
      df = df,
      pred = pred,
      count_mat = count_mat
    )
  )
}

format_num <- function(x) {
  gsub("-", "neg", gsub("\\.", "p", as.character(x)))
}

args_full <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_full, value = TRUE)
if (length(file_arg) > 0) {
  script_path <- sub("^--file=", "", file_arg[1])
  script_dir <- dirname(normalizePath(script_path))
} else {
  script_dir <- getwd()
}
if (!length(script_dir)) {
  script_dir <- getwd()
}

param_file <- file.path(script_dir, "toy_params_base_scrope_c400.txt")
if (!file.exists(param_file)) {
  stop("Expected toy parameter file not found at ", param_file)
}

params <- read.table(param_file, header = FALSE)
if (ncol(params) < 10) {
  stop("Toy parameter file must have 10 columns")
}

save_dir <- file.path(script_dir, "debug_datasets")
if (!dir.exists(save_dir)) {
  dir.create(save_dir, recursive = TRUE)
}

summary_dir <- file.path(script_dir, "debug_summaries")
if (!dir.exists(summary_dir)) {
  dir.create(summary_dir, recursive = TRUE)
}

RNGkind("L'Ecuyer-CMRG")
set.seed(1234)

params$param_index <- seq_len(nrow(params))
n_reps_vec <- as.integer(params[, 4])
if (length(unique(n_reps_vec)) != 1L) {
  stop("Toy parameter rows must all use the same number of replicates")
}
n_reps <- unique(n_reps_vec)

combo_order <- expand.grid(param_index = params$param_index, rep = seq_len(n_reps))
result_store <- lapply(n_reps_vec, function(x) vector("list", x))

for (row_idx in seq_len(nrow(combo_order))) {
  idx <- combo_order$param_index[row_idx]
  rep_id <- combo_order$rep[row_idx]

  sig2 <- as.numeric(params[idx, 1])
  phi <- as.numeric(params[idx, 2])
  CPS <- as.numeric(params[idx, 3])
  ng <- as.numeric(params[idx, 5])
  effcell <- as.numeric(params[idx, 7])
  effsub <- as.numeric(params[idx, 8])
  p_cutoff <- as.numeric(params[idx, 9])
  lambda_s <- as.numeric(params[idx, 10])

  capture <- simulate_and_capture(sig2, phi, CPS, ng, lambda_s, effcell, effsub, p_cutoff)
  result_store[[idx]][[rep_id]] <- capture$result_row

  out_path <- file.path(
    save_dir,
    sprintf("base_scrope_c400_param%02d_rep%03d.rds", idx, rep_id)
  )

  saveRDS(
    list(
      param_index = idx,
      replicate = rep_id,
      parameters = list(
        sig2 = sig2,
        phi = phi,
        CPS = CPS,
        ng = ng,
        effcell = effcell,
        effsub = effsub,
        p_cutoff = p_cutoff,
        lambda_s = lambda_s
      ),
      dataset = capture$data,
      results = capture$result_row
    ),
    file = out_path
  )
}

for (idx in params$param_index) {
  sig2 <- as.numeric(params[idx, 1])
  phi <- as.numeric(params[idx, 2])
  CPS <- as.numeric(params[idx, 3])
  ng <- as.numeric(params[idx, 5])
  effcell <- as.numeric(params[idx, 7])
  effsub <- as.numeric(params[idx, 8])
  p_cutoff <- as.numeric(params[idx, 9])
  lambda_s <- as.numeric(params[idx, 10])

  file_stub <- sprintf(
    "sig2_%s_phi_%s_CPS_%s_ng_%s_effcell_%s_effsub_%s_pcutoff_%s_lambda_%s",
    format_num(sig2), format_num(phi), format_num(CPS), format_num(ng),
    format_num(effcell), format_num(effsub), format_num(p_cutoff), format_num(lambda_s)
  )

  sim_results <- do.call(rbind, result_store[[idx]])

  summary_file <- file.path(
    summary_dir,
    sprintf("summary_%s.rds", file_stub)
  )

  saveRDS(
    list(
      simulation_results = sim_results,
      num_failed = 0L
    ),
    file = summary_file
  )
}

message("Finished regenerating toy datasets. Files are in \"", save_dir, "\" and \"", summary_dir, "\".")
