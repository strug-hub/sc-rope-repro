#!/usr/bin/env Rscript
script <- gsub("~+~", " ", sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())][1]), fixed = TRUE)
source(file.path(dirname(script), "lib/common.R"))
verify_versions()
out <- file.path(WORK, "results")
dir.create(out, showWarnings = FALSE)
csv <- function(x, n) write_csv(x, file.path(out, n))
for (n in c("eligibility_130.csv", "ionocyte_support.csv")) file.copy(file.path(WORK, "protocol", n),
  file.path(out, n), overwrite = TRUE)
reg <- read.csv(file.path(WORK, "protocol/block_registry.csv"))
req <- read.csv(file.path(ROOT, "config/requests_49.csv"))
rows <- list()
routes <- list()
contracts <- list()
runtime <- list()
warning_rows <- list()
for (i in seq_len(nrow(reg))) {
  b <- readRDS(file.path(WORK, "protocol/design_blocks", paste0(reg$block_id[i], ".rds")))
  p <- file.path(WORK, "checkpoints", paste0(b$block_id, "__auto.rds"))
  verify_cp(p)
  cp <- readRDS(p)
  stopifnot(is.na(cp$error), !is.null(cp$fit))
  audit <- read.csv(file.path(WORK,"fit_input_audit.csv"))
  stopifnot(cp$release_commit == "c87c9069b5d8ebb2e43fd802c6c9827cba5f789e",
    identical(unique(audit$input_sha256[audit$block_id==b$block_id]),cp$input_sha256))
  selected <- cp$fit
  rt <- selected$recovery$routes
  rt$request_id <- b$requests$request_id[match(rt$gene, b$requests$gene)]
  rt$specification_id <- b$specification_id
  routes[[b$block_id]] <- rt
  runtime[[i]] <- data.frame(block_id = b$block_id, specification_id = b$specification_id, elapsed_seconds = cp$elapsed,
    warnings = length(cp$warnings))
  if (length(cp$warnings)) warning_rows[[b$block_id]] <- data.frame(block_id = b$block_id,
    specification_id = b$specification_id, warning = cp$warnings)
  for (arm in c("v041_native", "v041_selected")) {
    f <- if (arm == "v041_native")
      selected$recovery$primary else selected
    sm <- f$summary
    j <- match(b$requests$gene, sm$gene)
    stopifnot(!anyNA(j), !anyDuplicated(j), length(j) == nrow(sm))
    sm <- sm[j, , drop = FALSE]
    term <- b$predictor_term
    ca <- f$coefficient_availability
    ca <- ca[ca$coefficient == term, , drop = FALSE]
    ca <- ca[match(sm$gene, ca$gene), , drop = FALSE]
    stopifnot(identical(as.character(ca$gene), as.character(sm$gene)))
    ok <- ca$available & ca$reference_available & ca$statistic_available
    stopifnot(!anyNA(ok), identical(ok, sm[[paste0("wald_success_", term)]]))
    stopifnot(all(!ok | ca$point_available & ca$covariance_available & ca$interval_available & ca$estimable),
      all(!ok | ca$beta == sm[[paste0("logFC_", term)]]), all(!ok | ca$robust_se == sm[[paste0("se_robust_",
        term)]]))
    ga <- f$availability[match(sm$gene, f$availability$gene), , drop = FALSE]
    rr <- rt[match(sm$gene, rt$gene), ]
    model_ok <- ca$model_available
    paired <- ok & model_ok
    stopifnot(!anyNA(model_ok), all(!model_ok | ca$point_available & ca$model_supported & ca$model_covariance_available & ca$model_interval_available),
      identical(model_ok,sm[[paste0("model_wald_success_",term)]]),
      all(ca$model_p_value[model_ok]==sm[[paste0("p_naive_",term)]][model_ok]),
      all(ca$model_se[model_ok]==sm[[paste0("se_",term)]][model_ok]),
      all(ca$beta[model_ok]==sm[[paste0("logFC_",term)]][model_ok]),
      all(is.finite(ca$model_p_value[model_ok])),all(ca$model_se[model_ok]>0),
      all(abs(2*pnorm(-abs(ca$beta[model_ok]/ca$model_se[model_ok]))-ca$model_p_value[model_ok])<1e-10))
    z <- data.frame(request_id = b$requests$request_id, gene = sm$gene, cell_type = b$cell_type,
      block_id = b$block_id, specification_id = b$specification_id, arm = arm, available = ok,
      point_available = ca$point_available, beta = ifelse(ca$point_available, ca$beta, NA), robust_se = ifelse(ok,
        ca$robust_se, NA), p = ifelse(ok, ca$p_value, NA), model_available = model_ok, paired_available = paired, model_covariance_convention=ca$model_covariance_convention, model_failure_reason=ca$model_failure_reason, model_se = ifelse(model_ok,
        sm[[paste0("se_", term)]], NA), model_p = ifelse(model_ok, sm[[paste0("p_naive_", term)]],
        NA), source = ca$source, route = ifelse(ca$source == "native" & ok, "ordinary_jln", ca$route),
      status = ca$status, gene_status = ga$status, sampling_target = ca$sampling_target, selection_adjusted = ca$selection_adjusted,
      failure_reason = ca$failure_reason, fixed_donor_variance = if (arm == "v041_selected")
        rr$fixed_donor_variance else NA_real_, fixed_cell_overdispersion = if (arm == "v041_selected")
        rr$fixed_cell_overdispersion else NA_real_, n_cells = length(b$cell_ids), n_donors = length(unique(b$donor_id)), predictor_iqr = b$predictor_iqr,
      predictor_definition = b$predictor_definition, stringsAsFactors = FALSE)
    rows[[paste(arm, b$block_id)]] <- z
    ca$request_id <- b$requests$request_id
    ca$specification_id <- b$specification_id
    ca$arm <- arm
    contracts[[paste(arm, b$block_id)]] <- ca
  }
  a <- rows[[paste("v041_selected", b$block_id)]]
  n <- rows[[paste("v041_native", b$block_id)]]
  ok <- n$available
  stopifnot(all(a$available[ok]), all(a$source[ok] == "native"), all(a$beta[ok] == n$beta[ok]), all(a$robust_se[ok] ==
    n$robust_se[ok]))
}
d <- do.call(rbind, rows)
rownames(d) <- NULL
d <- d[order(match(d$specification_id, specs), match(d$arm, c("v041_native", "v041_selected")), match(d$request_id,
  req$request_id)), ]
d$p_for_BH <- ifelse(d$available, d$p, 1)
d$q_global49 <- NA_real_
d$model_q_common49 <- NA_real_
d$robust_q_common49 <- NA_real_
for (s in specs) for (a in c("v041_native", "v041_selected")) {
  ii <- which(d$specification_id == s & d$arm == a)
  z <- d[ii, ]
  stopifnot(length(ii) == 49, !anyDuplicated(z$request_id), setequal(z$request_id, req$request_id))
  stopifnot(all(!z$available | is.finite(z$beta) & is.finite(z$robust_se) & z$robust_se > 0 & is.finite(z$p)),
    all(abs(2 * pnorm(-abs(z$beta[z$available]/z$robust_se[z$available])) - z$p[z$available]) < 1e-10))
  d$q_global49[ii] <- p.adjust(z$p_for_BH, "BH", n = 49)
  d$model_q_common49[ii] <- p.adjust(ifelse(z$paired_available, z$model_p, 1), "BH", n = 49)
  d$robust_q_common49[ii] <- p.adjust(ifelse(z$paired_available, z$p, 1), "BH", n = 49)
}
d$bh49_below_005 <- d$available & d$q_global49 < 0.05
d$ci_lower <- ifelse(d$available, d$beta - qnorm(0.975) * d$robust_se, NA)
d$ci_upper <- ifelse(d$available, d$beta + qnorm(0.975) * d$robust_se, NA)
d$model_ci_lower <- ifelse(d$model_available, d$beta - qnorm(0.975) * d$model_se, NA)
d$model_ci_upper <- ifelse(d$model_available, d$beta + qnorm(0.975) * d$model_se, NA)
d$beta_per_iqr <- d$beta * d$predictor_iqr
d$se_per_iqr <- d$robust_se * d$predictor_iqr
d$ci_lower_per_iqr <- d$ci_lower * d$predictor_iqr
d$ci_upper_per_iqr <- d$ci_upper * d$predictor_iqr
d$robust_model_se_ratio <- ifelse(d$paired_available, d$robust_se/d$model_se, NA)
csv(d, "results_long.csv")
csv(d[d$specification_id == "R0_reference" & d$arm == "v041_selected", ], "R0_selected_49.csv")
csv(do.call(rbind, routes), if (full_run) "recovery_routes_343.csv" else "recovery_routes_49.csv")
csv(do.call(rbind, contracts), "focal_coefficient_availability.csv")
csv(do.call(rbind, runtime), "runtime.csv")
csv(if (length(warning_rows)) do.call(rbind, warning_rows) else data.frame(block_id = character(),
  specification_id = character(), warning = character()), "fit_warnings.csv")
summary <- do.call(rbind, lapply(specs, function(s) do.call(rbind, lapply(c("v041_native", "v041_selected"),
  function(a) {
    z <- d[d$specification_id == s & d$arm == a, ]
    data.frame(specification_id = s, arm = a, requested = 49, available = sum(z$available), native = sum(z$available &
      z$source == "native"), recovered = sum(z$available & z$source == "recovery"), unavailable = sum(!z$available),
      BH49_below_005 = sum(z$bh49_below_005))
  }))))
csv(summary, "availability_summary.csv")
paired_rows <- d[d$paired_available, ]
csv(paired_rows,"paired_same_fit_wald.csv")
rs <- do.call(rbind,lapply(split(paired_rows,list(paired_rows$arm,paired_rows$specification_id),drop=TRUE),function(z) {
  data.frame(arm=z$arm[1],specification_id=z$specification_id[1],paired=nrow(z),
    paired_native=sum(z$source=="native"),paired_recovered=sum(z$source=="recovery"),
    SE_ratio_min=min(z$robust_model_se_ratio),SE_ratio_median=median(z$robust_model_se_ratio),
    SE_ratio_max=max(z$robust_model_se_ratio),robust_SE_larger=sum(z$robust_model_se_ratio>1),
    robust_SE_smaller=sum(z$robust_model_se_ratio<1),
    model_BH49_below_005=sum(z$model_q_common49<0.05),robust_BH49_below_005=sum(z$robust_q_common49<0.05),
    model_only_BH=sum(z$model_q_common49<0.05 & z$robust_q_common49>=0.05),
    robust_only_BH=sum(z$model_q_common49>=0.05 & z$robust_q_common49<0.05))
}))
csv(rs,"robust_vs_model_summary.csv")
print(summary, row.names = FALSE)
print(rs, row.names = FALSE)

if (!full_run) quit(save = "no", status = 0L)
comparisons <- list()
pairs <- data.frame(reference = c(rep("R0_reference", 5), "S0_smoking_reference"), comparison = c("R1_dataset",
  "R2_quality", "R4_log_cftr", "R5_state", "S0_smoking_reference", "S1_smoking_adjusted"))
pairwise <- function(x, y, label) {
  y <- y[match(x$request_id, y$request_id), ]
  ok <- x$available & y$available
  common_units <- x$predictor_definition == y$predictor_definition
  equalna <- function(a, b) (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)
  z <- data.frame(comparison = label, arm = x$arm, request_id = x$request_id, gene = x$gene, cell_type = x$cell_type,
    reference_spec = x$specification_id, comparison_spec = y$specification_id, reference_available = x$available,
    comparison_available = y$available, common_available = ok, reference_source = x$source, comparison_source = y$source,
    reference_route = x$route, comparison_route = y$route, route_category_changed = ifelse(ok, x$route !=
      y$route, NA), fixed_constraints_changed = ifelse(ok, !equalna(x$fixed_donor_variance, y$fixed_donor_variance) |
      !equalna(x$fixed_cell_overdispersion, y$fixed_cell_overdispersion), NA), reference_sampling_target = x$sampling_target,
    comparison_sampling_target = y$sampling_target, reference_beta = x$beta, comparison_beta = y$beta,
    reference_se = x$robust_se, comparison_se = y$robust_se, reference_ci_lower = x$ci_lower, reference_ci_upper = x$ci_upper,
    comparison_ci_lower = y$ci_lower, comparison_ci_upper = y$ci_upper, reference_beta_IQR = x$beta_per_iqr,
    comparison_beta_IQR = y$beta_per_iqr, reference_se_IQR = x$se_per_iqr, comparison_se_IQR = y$se_per_iqr,
    common_predictor_units = common_units, beta_change = ifelse(ok & common_units, y$beta - x$beta,
      NA), SE_ratio = ifelse(ok & common_units, y$robust_se/x$robust_se, NA), beta_IQR_change = ifelse(ok,
      y$beta_per_iqr - x$beta_per_iqr, NA), SE_IQR_ratio = ifelse(ok, y$se_per_iqr/x$se_per_iqr,
      NA), sign_changed = ifelse(ok, sign(x$beta) != sign(y$beta), NA), reference_q = x$q_global49,
    comparison_q = y$q_global49, reference_BH = x$bh49_below_005, comparison_BH = y$bh49_below_005,
    reference_cells = x$n_cells, comparison_cells = y$n_cells, reference_donors = x$n_donors, comparison_donors = y$n_donors)
  z$relative_beta_change_pct <- ifelse(ok & common_units & abs(x$beta) > 1e-12, 100 * (y$beta - x$beta)/abs(x$beta),
    NA)
  z
}
for (a in c("v041_native", "v041_selected")) for (i in seq_len(nrow(pairs))) {
  x <- d[d$arm == a & d$specification_id == pairs$reference[i], ]
  y <- d[d$arm == a & d$specification_id == pairs$comparison[i], ]
  comparisons[[paste(a, i)]] <- pairwise(x, y, paste0(pairs$reference[i], "__to__", pairs$comparison[i]))
}
c <- do.call(rbind, comparisons)
csv(c, "matched_sensitivity_comparisons_588.csv")
metrics <- do.call(rbind, lapply(split(c, paste(c$arm, c$comparison)), function(z) {
  ok <- z$common_available
  sig <- z$reference_BH
  data.frame(arm = z$arm[1], comparison = z$comparison[1], reference_available = sum(z$reference_available),
    comparison_available = sum(z$comparison_available), common_available = sum(ok), route_changed = sum(z$route_category_changed,
      na.rm = TRUE), sign_changes = sum(z$sign_changed, na.rm = TRUE), reference_BH = sum(sig),
    reference_BH_still_available = sum(sig & z$comparison_available), reference_BH_retained = sum(sig &
      z$comparison_BH), reference_BH_unavailable = sum(sig & !z$comparison_available), median_abs_beta_IQR_change = if (any(ok))
      median(abs(z$beta_IQR_change[ok])) else NA, median_SE_IQR_ratio = if (any(ok))
      median(z$SE_IQR_ratio[ok]) else NA, max_abs_beta_IQR_change = if (any(ok))
      max(abs(z$beta_IQR_change[ok])) else NA)
}))
csv(metrics, "comparison_summary.csv")
