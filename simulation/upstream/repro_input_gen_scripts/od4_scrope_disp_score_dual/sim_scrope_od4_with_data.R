#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(scRoPE))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(doParallel))
suppressPackageStartupMessages(library(doRNG))
suppressPackageStartupMessages(library(foreach))

simulate_and_compare <- function(rep_id, phi, sig2, gamma_phi, gamma_sig2, CPS, ng,
                                 lambda_s, effcell = 0, effsub = 0, p_cutoff = 0.05,
                                 dataset_path = NULL, param_idx = NA_integer_) {
  fs <- rpois(ng, CPS)
  fs[fs == 0] <- 1
  n <- sum(fs)

  df <- data.frame(num = seq_len(n))
  df$x <- rnorm(n)
  zt <- rbinom(ng, 1, 0.5)
  df$z <- rep(zt, times = fs)
  df$id <- rep(seq_len(ng), times = fs)

  sig2_i <- sig2 * exp(gamma_sig2 * zt)
  shape_subj <- 1 / (exp(sig2_i) - 1)
  rate_subj <- 1 / (exp(sig2_i / 2) * (exp(sig2_i) - 1))
  omega_i <- rgamma(ng, shape = shape_subj, rate = rate_subj)
  df$ref <- rep(omega_i, times = fs)

  phi_ij <- phi * exp(gamma_phi * df$x)
  df$wincell <- rgamma(n, shape = 1 / phi_ij, rate = 1 / phi_ij)

  df$offset <- rep(1, n)
  eta_ij <- lambda_s + effcell * df$x + effsub * df$z + log(df$ref) + log(df$wincell)
  mu <- exp(eta_ij)
  df$y <- rpois(n, lambda = mu)

  pred <- cbind(`(Intercept)` = 1, x = df$x, z = df$z)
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

  if (!is.null(dataset_path)) {
    rng_state <- .Random.seed
    dataset_payload <- list(
      param_index = param_idx,
      replicate = rep_id,
      parameters = list(
        phi = phi,
        sig2 = sig2,
        gamma_phi = gamma_phi,
        gamma_sig2 = gamma_sig2,
        CPS = CPS,
        ng = ng,
        effcell = effcell,
        effsub = effsub,
        p_cutoff = p_cutoff,
        lambda_s = lambda_s
      ),
      rng_seed = rng_state,
      data = list(
        df = df,
        pred = pred,
        count_mat = count_mat
      )
    )
    saveRDS(dataset_payload, dataset_path)
  }

  result_fields <- c(
    list(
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
      lrt_scale_z = grab(sc_summary, "lrt_scale_z")
    ),
    list(
      overdisp_scrope_Subject = grab(sc_overdisp, "Subject"),
      overdisp_scrope_Cell = grab(sc_overdisp, "Cell"),
      overdisp_nebula_LN_Subject = grab(ln_overdisp, "Subject"),
      overdisp_nebula_LN_Cell = grab(ln_overdisp, "Cell"),
      overdisp_nebula_HL_Subject = grab(hl_overdisp, "Subject"),
      overdisp_nebula_HL_Cell = grab(hl_overdisp, "Cell"),
      phi = phi,
      sig2 = sig2,
      gamma_phi = gamma_phi,
      gamma_sig2 = gamma_sig2,
      CPS = CPS,
      ng = ng,
      effcell = effcell,
      effsub = effsub,
      p_cutoff = p_cutoff,
      lambda_s = lambda_s
    )
  )

  res <- as.data.frame(result_fields, stringsAsFactors = FALSE)
  res$status <- "success"
  res
}

format_num <- function(x) {
  gsub("-", "neg", gsub("\\.", "p", as.character(x)))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Please provide the parameter file as the only argument.")
}

param_file <- args[1]
params <- read.table(param_file, header = FALSE)
if (ncol(params) < 12) {
  stop("Parameter file must have 12 columns: phi sig2 gamma_phi gamma_sig2 CPS ng n_reps n_cores effcell effsub p_cutoff lambda_s")
}

n_cores <- as.integer(params[1, 8])
if (is.na(n_cores) || n_cores < 1) n_cores <- 1
cl <- makeCluster(n_cores)
registerDoParallel(cl)
registerDoRNG(seed = 1234)

n_reps <- as.integer(params[1, 7])
if (is.na(n_reps) || n_reps < 1) {
  stop("Invalid number of replicates in parameter file.")
}

param_grid <- expand.grid(param_index = seq_len(nrow(params)), rep = seq_len(n_reps))

save_root <- Sys.getenv("SIM_SAND_SAVE_ROOT", unset = ".")
output_dir <- file.path(save_root, "sim_sand", "out", "sim_disp", "sim_od4_scrope")
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

dataset_dir <- file.path(output_dir, "datasets")
if (!dir.exists(dataset_dir)) {
  dir.create(dataset_dir, recursive = TRUE)
}

dataset_file_name <- function(param_idx, rep_id, phi, sig2, gamma_phi, gamma_sig2, CPS, ng, lambda_s) {
  sprintf(
    "dataset_param%03d_rep%04d_phi_%s_sig2_%s_gamma_phi_%s_gamma_sig2_%s_CPS_%s_ng_%s_lambda_%s.rds",
    param_idx,
    rep_id,
    format_num(phi),
    format_num(sig2),
    format_num(gamma_phi),
    format_num(gamma_sig2),
    format_num(CPS),
    format_num(ng),
    format_num(lambda_s)
  )
}

simulation_results <- foreach(idx = seq_len(nrow(param_grid)), .combine = 'rbind',
                              .packages = c("scRoPE", "Matrix")) %dorng% {
  param_idx <- param_grid$param_index[idx]
  rep_id <- param_grid$rep[idx]

  phi <- as.numeric(params[param_idx, 1])
  sig2 <- as.numeric(params[param_idx, 2])
  gamma_phi <- as.numeric(params[param_idx, 3])
  gamma_sig2 <- as.numeric(params[param_idx, 4])
  CPS <- as.numeric(params[param_idx, 5])
  ng <- as.integer(params[param_idx, 6])
  effcell <- as.numeric(params[param_idx, 9])
  effsub <- as.numeric(params[param_idx, 10])
  p_cutoff <- as.numeric(params[param_idx, 11])
  lambda_s <- as.numeric(params[param_idx, 12])

  dataset_path <- file.path(
    dataset_dir,
    dataset_file_name(param_idx, rep_id, phi, sig2, gamma_phi, gamma_sig2, CPS, ng, lambda_s)
  )

  tryCatch({
    res <- simulate_and_compare(
      rep_id = rep_id,
      phi = phi,
      sig2 = sig2,
      gamma_phi = gamma_phi,
      gamma_sig2 = gamma_sig2,
      CPS = CPS,
      ng = ng,
      lambda_s = lambda_s,
      effcell = effcell,
      effsub = effsub,
      p_cutoff = p_cutoff,
      dataset_path = dataset_path,
      param_idx = param_idx
    )
    res$param_idx <- param_idx
    res
  }, error = function(e) {
    failure_fields <- c(
      list(
        p_nebula_LN_x = NA_real_,
        p_nebula_LN_z = NA_real_,
        p_nebula_HL_x = NA_real_,
        p_nebula_HL_z = NA_real_,
        p_adj_wald_x = NA_real_,
        p_adj_wald_z = NA_real_,
        p_adj_lrt_x = NA_real_,
        p_adj_lrt_z = NA_real_,
        lrt_stat_x = NA_real_,
        lrt_stat_z = NA_real_,
        lrt_scale_x = NA_real_,
        lrt_scale_z = NA_real_
      ),
      list(
        overdisp_scrope_Subject = NA_real_,
        overdisp_scrope_Cell = NA_real_,
        overdisp_nebula_LN_Subject = NA_real_,
        overdisp_nebula_LN_Cell = NA_real_,
        overdisp_nebula_HL_Subject = NA_real_,
        overdisp_nebula_HL_Cell = NA_real_,
        phi = phi,
        sig2 = sig2,
        gamma_phi = gamma_phi,
        gamma_sig2 = gamma_sig2,
        CPS = CPS,
        ng = ng,
        effcell = effcell,
        effsub = effsub,
        p_cutoff = p_cutoff,
        lambda_s = lambda_s,
        status = "failed",
        param_idx = param_idx
      )
    )

    as.data.frame(failure_fields, stringsAsFactors = FALSE)
  })
}

stopCluster(cl)

get_error_rate <- function(sim_df, cols) {
  if (!all(cols %in% colnames(sim_df))) {
    return(rep(NA_real_, length(cols)))
  }
  pvals <- sim_df[, cols, drop = FALSE]
  comp <- sweep(pvals, 1, sim_df$p_cutoff, FUN = "<")
  colMeans(comp, na.rm = TRUE)
}

mean_or_na <- function(x) {
  if (all(is.na(x))) {
    return(NA_real_)
  }
  mean(x, na.rm = TRUE)
}

collect_dispersion <- function(sim_df, subject_col, cell_col) {
  data.frame(
    Subject = mean_or_na(sim_df[[subject_col]]),
    Cell = mean_or_na(sim_df[[cell_col]])
  )
}

manifest_entries <- list()

for (idx in unique(simulation_results$param_idx)) {
  param_slice <- simulation_results[simulation_results$param_idx == idx, , drop = FALSE]
  success_mask <- param_slice$status == "success"
  num_failed <- sum(!success_mask, na.rm = TRUE)
  sim_res <- param_slice
  sim_res$status <- NULL

  nebula_ln_rates <- get_error_rate(sim_res, c("p_nebula_LN_x", "p_nebula_LN_z"))
  nebula_hl_rates <- get_error_rate(sim_res, c("p_nebula_HL_x", "p_nebula_HL_z"))
  adj_wald_rates <- get_error_rate(sim_res, c("p_adj_wald_x", "p_adj_wald_z"))
  adj_lrt_rates <- get_error_rate(sim_res, c("p_adj_lrt_x", "p_adj_lrt_z"))

  param_row <- sim_res[1, , drop = FALSE]

  type1_error_rates <- data.frame(
    method = rep(c("Nebula_LN", "Nebula_HL", "Adj_Wald", "Adj_LRT"), each = 2),
    predictor = rep(c("x", "z"), times = 4),
    error_rate = c(nebula_ln_rates, nebula_hl_rates, adj_wald_rates, adj_lrt_rates),
    phi = param_row$phi,
    sig2 = param_row$sig2,
    gamma_phi = param_row$gamma_phi,
    gamma_sig2 = param_row$gamma_sig2,
    CPS = param_row$CPS,
    ng = param_row$ng,
    effcell = param_row$effcell,
    effsub = param_row$effsub,
    p_cutoff = param_row$p_cutoff,
    lambda_s = param_row$lambda_s
  )

  output_file <- file.path(
    output_dir,
    sprintf(
      "scrope_od4_phi_%s_sig2_%s_gamma_phi_%s_gamma_sig2_%s_CPS_%s_ng_%s_effcell_%s_effsub_%s_pcutoff_%s_lambda_%s.rds",
      format_num(param_row$phi),
      format_num(param_row$sig2),
      format_num(param_row$gamma_phi),
      format_num(param_row$gamma_sig2),
      format_num(param_row$CPS),
      format_num(param_row$ng),
      format_num(param_row$effcell),
      format_num(param_row$effsub),
      format_num(param_row$p_cutoff),
      format_num(param_row$lambda_s)
    )
  )

  sim_res$param_idx <- NULL

  dispersion_summary <- rbind(
    scRoPE = collect_dispersion(sim_res, "overdisp_scrope_Subject", "overdisp_scrope_Cell"),
    Nebula_LN = collect_dispersion(sim_res, "overdisp_nebula_LN_Subject", "overdisp_nebula_LN_Cell"),
    Nebula_HL = collect_dispersion(sim_res, "overdisp_nebula_HL_Subject", "overdisp_nebula_HL_Cell")
  )

  saveRDS(
    list(
      type1_error_rates = type1_error_rates,
      simulation_results = sim_res,
      num_failed = num_failed,
      dispersion_summary = dispersion_summary
    ),
    file = output_file
  )

  if (any(success_mask)) {
    successful_reps <- which(success_mask)
    manifest_entries[[length(manifest_entries) + 1]] <- data.frame(
      param_idx = idx,
      replicate = successful_reps,
      dataset_file = vapply(
        successful_reps,
        function(rep_id) dataset_file_name(idx, rep_id,
                                           param_row$phi, param_row$sig2,
                                           param_row$gamma_phi, param_row$gamma_sig2,
                                           param_row$CPS, param_row$ng,
                                           param_row$lambda_s),
        character(1)
      ),
      stringsAsFactors = FALSE
    )
  }

  message("Saved od4 scRoPE results to ", output_file,
          "; failed replicates: ", num_failed)
}

if (length(manifest_entries)) {
  manifest <- do.call(rbind, manifest_entries)
  manifest$dataset_path <- file.path(dataset_dir, manifest$dataset_file)
  manifest_path <- file.path(output_dir, "dataset_manifest_od4_scrope.csv")
  write.csv(manifest, manifest_path, row.names = FALSE)
  message("Dataset manifest written to ", manifest_path)
  message("Raw datasets stored under ", dataset_dir)
}
