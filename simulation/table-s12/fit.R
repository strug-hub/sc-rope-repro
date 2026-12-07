# Public JLN call, fit options and extraction from the verified 500-replicate study.
s6b_fit_options <- list(
  model = "LN", ln_estimator = "joint_ln", ln_operational_fallback = "none",
  recovery = "auto", ln_recovery = "auto", opt = "lbfgs", min = c(1e-4, 1e-4),
  max = c(10, 1000), cpc = 0, mincp = 1, ncore = 1L, allow_per_gene_switch = FALSE,
  additional_tests = character(), lrt = FALSE, keep_diagnostics = TRUE, verbose = FALSE
)

# Package errors retain their attempt, elapsed time and any warnings. Schema or
# provenance errors stop the calling script for investigation.
run_fit <- function(input) {
  stopifnot(is.matrix(input$count) || inherits(input$count, "Matrix"),
            nrow(input$count) == 1L, length(rownames(input$count)) == 1L,
            is.matrix(input$pred), setequal(colnames(input$pred), c("(Intercept)", "x", "z")),
            ncol(input$pred) == 3L, nrow(input$pred) == ncol(input$count),
            length(input$id) == nrow(input$pred), length(input$offset) == nrow(input$pred),
            !anyNA(input$id), all(input$offset == 1))
  warnings <- messages <- character()
  error <- NA_character_
  started <- proc.time()[["elapsed"]]
  fit <- tryCatch(withCallingHandlers(
    do.call(scRoPE::scrope, c(input[c("count", "id", "pred", "offset")], s6b_fit_options)),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }, message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }), error = function(e) {
      error <<- conditionMessage(e)
      NULL
    })
  elapsed <- proc.time()[["elapsed"]] - started
  s6b_extract(fit, rownames(input$count), "x", warnings, messages, error, elapsed)
}

s6b_extract <- function(fit, gene, target, warnings, messages, error, elapsed) {
  row <- data.frame(point_ok = FALSE, beta = NA_real_,
    model_se_ok = FALSE, robust_se_ok = FALSE, model_ok = FALSE, robust_ok = FALSE,
    model_se = NA_real_, robust_se = NA_real_, model_p = NA_real_, robust_p = NA_real_,
    model_stat = NA_real_, robust_stat = NA_real_, source = NA_character_,
    route = NA_character_, status = "error", point_reason = error, model_reason = error,
    robust_reason = error, native_convergence = NA_integer_, recovery_attempted = NA,
    recovery_outcome = NA_character_, recovery_reason = NA_character_,
    warnings = paste(warnings, collapse = " | "), error = error, elapsed_seconds = elapsed)
  events <- list(warnings = warnings, messages = messages, error = error)
  if (!is.na(error)) return(list(summary = row, public = events))
  sm <- fit$summary
  a <- fit$availability
  cc <- fit$coefficient_availability
  ca <- cc[cc$coefficient == target, , drop = FALSE]
  tt <- fit$test_status
  tests <- tt[tt$contrast == target, , drop = FALSE]
  p <- fit$provenance
  stopifnot(identical(p$route, "LN"), p$estimator %in% c("ln_joint_root", "jln_first_with_recovery"),
    identical(a$requested_model, "LN"), identical(a$effective_model, "LN"),
    nrow(sm) == 1L, nrow(a) == 1L, nrow(ca) == 1L, nrow(tests) == 2L,
    setequal(tests$test, c("wald", "wald_model")), identical(as.character(sm$gene), gene),
    all(ca$gene == gene), all(tests$gene == gene), all(a$gene == gene),
    a$selected_source == ca$source, a$selected_route == ca$route)
  field <- function(prefix) sm[[paste0(prefix, target)]]
  stopifnot(!anyNA(ca[c("point_available", "interval_available", "model_interval_available",
                       "available", "model_available")]))
  row$point_ok <- ca$point_available
  row$model_se_ok <- ca$model_interval_available
  row$robust_se_ok <- ca$interval_available
  row$model_ok <- ca$model_available
  row$robust_ok <- ca$available
  row$beta <- ca$beta
  row$model_se <- if (row$model_se_ok) ca$model_se else NA_real_
  row$robust_se <- if (row$robust_se_ok) ca$robust_se else NA_real_
  row$model_p <- ca$model_p_value
  row$robust_p <- ca$p_value
  row$model_stat <- ca$model_statistic
  row$robust_stat <- ca$statistic
  stopifnot(if (row$point_ok) is.finite(row$beta) && row$beta == field("logFC_") else is.na(row$beta),
    if (row$model_se_ok) row$point_ok && is.finite(row$model_se) && row$model_se > 0 && row$model_se == field("se_") else TRUE,
    if (row$robust_se_ok) row$point_ok && is.finite(row$robust_se) && row$robust_se > 0 && row$robust_se == field("se_robust_") else TRUE,
    row$model_ok == field("model_wald_success_"), row$robust_ok == field("wald_success_"),
    row$model_ok == tests$success[tests$test == "wald_model"], row$robust_ok == tests$success[tests$test == "wald"])
  check_wald <- function(ok, se_ok, se, stat, pval, reported_stat, reported_p) {
    if (ok) stopifnot(se_ok, is.finite(stat), is.finite(pval), stat >= 0, pval >= 0, pval <= 1,
      stat == reported_stat, pval == reported_p,
      abs(stat - (row$beta / se)^2) < 1e-8 * max(1, stat),
      abs(pval - pchisq(stat, df = 1, lower.tail = FALSE)) < 1e-10)
  }
  check_wald(row$model_ok, row$model_se_ok, row$model_se, row$model_stat, row$model_p,
             field("model_wald_stat_"), field("p_naive_"))
  check_wald(row$robust_ok, row$robust_se_ok, row$robust_se, row$robust_stat, row$robust_p,
             field("wald_stat_"), field("p_robust_"))
  row$source <- ca$source
  row$route <- ca$route
  row$status <- ca$status
  row$model_reason <- ca$model_failure_reason
  row$robust_reason <- ca$failure_reason
  if (!row$point_ok) {
    reasons <- c(a$failure_reason, a$recovery_reason, a$native_failure_reason, ca$failure_reason)
    nonempty <- reasons[!is.na(reasons) & nzchar(reasons)]
    row$point_reason <- if (length(nonempty)) nonempty[1] else "point unavailable"
  }
  row$native_convergence <- a$native_convergence
  row$recovery_attempted <- a$recovery_attempted
  row$recovery_outcome <- a$recovery_outcome
  row$recovery_reason <- a$recovery_reason
  public <- c(events, list(summary = sm, availability = a, coefficient_availability = cc,
    test_status = tt, recovery_routes = fit$recovery$routes, convergence = fit$convergence,
    overdispersion = fit$overdispersion, algorithm = fit$algorithm,
    provenance = p[c("estimator", "route", "requested_model", "effective_model",
                     "model_covariance", "robust_covariance", "per_gene")]))
  list(summary = row, public = public)
}
