v3fx_scalar <- function(x) is.numeric(x) && !is.complex(x) && length(x) == 1L
v3fx_finite <- function(x) v3fx_scalar(x) && is.finite(x)
v3fx_prob <- function(x) v3fx_finite(x) && x >= 0 && x <= 1
v3fx_text <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
v3fx_assert <- function(ok, message) if (!isTRUE(ok)) stop(message, call. = FALSE)
v3fx_get <- function(x, key, default = NULL) {
  if (is.list(x) && key %in% names(x)) x[[key]] else default
}
v3fx_close <- function(x, y, tolerance = 1e-8) {
  v3fx_finite(x) && v3fx_finite(y) &&
    abs(x - y) <= tolerance * max(1, abs(x), abs(y))
}
v3fx_vector_close <- function(x, y, tolerance = 1e-7) {
  is.numeric(x) && is.numeric(y) && length(x) > 0L && length(x) == length(y) &&
    all(is.finite(x)) && all(is.finite(y)) &&
    all(abs(x - y) <= tolerance * pmax(1, abs(x), abs(y)))
}
v3fx_row <- function(frame, gene) {
  v3fx_assert(is.data.frame(frame) && !anyDuplicated(names(frame)) &&
    "gene" %in% names(frame), "native_gene_table_schema")
  i <- which(as.character(frame$gene) == gene)
  v3fx_assert(length(i) == 1L, "native_focal_gene_not_unique")
  list(index = i, row = as.list(frame[i, , drop = FALSE]))
}
v3fx_num <- function(row, field, required = TRUE) {
  if (!field %in% names(row)) {
    if (required) stop(paste0("missing_native_field:", field), call. = FALSE)
    return(NULL)
  }
  x <- row[[field]]
  v3fx_assert(v3fx_scalar(x), paste0("native_numeric_type:", field))
  x
}
v3fx_first <- function(reason, fallback) {
  if (v3fx_text(reason)) reason else fallback
}
v3fx_token <- function(value, computed) {
  if (!isTRUE(computed)) return("NOT_COMPUTED")
  if (is.null(value)) return("COMPUTED_NOT_RETAINED")
  if (!v3fx_scalar(value)) return("INVALID_TYPE")
  if (is.nan(value)) return("R_NaN")
  if (is.na(value)) return("R_NA")
  if (is.infinite(value)) return(if (value > 0) "POS_INF" else "NEG_INF")
  "FINITE"
}
v3fx_endpoint <- function(value = NULL, computed = FALSE, available = FALSE,
                          reason = "NOT_COMPUTED", source_root = NULL) {
  finite <- v3fx_finite(value)
  # list(value=NULL) preserves the key, unlike assigning a NULL using $<-.
  list(value = if (isTRUE(available) && finite) as.double(value) else NULL,
       state = list(computed = isTRUE(computed), finite = finite,
         available = isTRUE(available) && finite,
         reason = if (isTRUE(available) && finite) "NONE" else reason,
         source_root = source_root, raw_value = if (finite && isTRUE(computed)) as.double(value) else NULL,
         raw_token = v3fx_token(value, computed)))
}
v3fx_templates <- function() list(
  WALD_NUMERIC_6 = c("estimate", "se", "statistic", "native_tail", "interval_lower_95", "interval_upper_95"),
  ANCHOR_ESTIMATE_2 = c("estimate", "se_diagnostic"),
  SCORE_2 = c("statistic", "candidate_tail"),
  PACE_6 = c("wP", "wU", "qP", "multiplier", "adjusted_statistic", "candidate_tail"),
  EDGER_NATIVE_5 = c("estimate_log", "F", "native_tail", "df1", "df2_total"),
  DEVIL_NATIVE_4 = c("estimate_log", "component_tail_1", "component_tail_2", "native_max_tail"))
v3fx_new <- function(spec) {
  template <- v3fx_get(spec, "template_id", v3fx_get(spec, "endpoint_template"))
  fields <- v3fx_templates()[[template]]
  v3fx_assert(length(fields) > 0L, "unknown_endpoint_template")
  out <- spec
  out$template_id <- template
  out$numeric_payload <- setNames(rep(list(NULL), length(fields)), fields)
  out$endpoint_states <- setNames(lapply(fields, function(x) v3fx_endpoint()$state), fields)
  out$source_root_by_endpoint <- setNames(rep(list(NULL), length(fields)), fields)
  for (name in c("attempted", "optimizer_accepted", "root_certified", "estimate_eligible",
                 "model_covariance_eligible", "robust_covariance_eligible", "statistic_available",
                 "reference_eligible", "tail_available", "interval_available", "public_available",
                 "same_root_pair_eligible")) out[[name]] <- FALSE
  out$requested <- TRUE
  out$diagnostic_only <- grepl("DIAGNOSTIC|FULL_CHI_SCORE", spec$method_route)
  out$target_identity_supported <- isTRUE(spec$target_identity_supported)
  out$terminal_state <- "NOT_COMPUTED"
  out$first_failure <- "NOT_COMPUTED"
  out$first_failure_stage <- "before_extraction"
  out["reference_native_parameters"] <- list(NULL)
  out["constraint_map"] <- list(NULL)
  out
}
v3fx_put <- function(out, field, value = NULL, computed = FALSE, available = FALSE,
                     reason = "NOT_COMPUTED", root = NULL) {
  if (!field %in% names(out$numeric_payload)) return(out)
  ep <- v3fx_endpoint(value, computed, available, reason, root)
  out$numeric_payload[field] <- list(ep$value)
  out$endpoint_states[field] <- list(ep$state)
  out$source_root_by_endpoint[field] <- list(root)
  out
}
v3fx_fail <- function(out, state, stage, reason) {
  out$terminal_state <- state
  out$first_failure_stage <- stage
  out$first_failure <- reason
  out
}
v3fx_fatal_action_failure <- function(failure) {
  if (!is.list(failure)) return(FALSE)
  state <- v3fx_first(failure$state, "NONE")
  stage <- v3fx_first(failure$stage, "NONE")
  state %in% c("SCHEMA_INVALID", "GENERATION_FAILED", "ROOT_UNAVAILABLE", "NATIVE_RECOVERY_BLOCKED",
    "ROUTE_MISMATCH", "NEVER_STARTED", "OPTIMIZER_REJECTED") ||
    stage %in% c("native_fit_identity", "native_convergence", "primary", "fit_optimizer",
      "source_identity", "input_identity", "data_validation", "execution_guard")
}
v3fx_mask <- function(out, state, stage, reason) {
  for (flag in c("optimizer_accepted", "root_certified", "estimate_eligible",
    "model_covariance_eligible", "robust_covariance_eligible", "statistic_available",
    "reference_eligible", "tail_available", "interval_available", "public_available", "same_root_pair_eligible")) out[[flag]] <- FALSE
  for (field in names(out$endpoint_states)) {
    out$endpoint_states[[field]]$available <- FALSE
    out$endpoint_states[[field]]$reason <- reason
    out$numeric_payload[field] <- list(NULL)
  }
  v3fx_fail(out, state, stage, reason)
}
v3fx_root <- function(context, target = "primary") v3fx_get(context$root_ids, target)
v3fx_wald <- function(out, spec, beta, se, statistic, tail, point_ok, covariance_ok,
                      success, root, reason, tolerance = 1e-8) {
  robust <- grepl("ROBUST", spec$method_route)
  point <- isTRUE(point_ok) && v3fx_finite(beta)
  covariance <- isTRUE(covariance_ok) && v3fx_finite(se) && se > 0
  # Statistic availability precedes reference availability.
  stat_ok <- point && covariance && isTRUE(success) &&
    v3fx_finite(statistic) && statistic >= 0 &&
    v3fx_close(statistic, (beta / se)^2, tolerance)
  tail_ok <- stat_ok && isTRUE(spec$reference_eligible) && v3fx_prob(tail) &&
    v3fx_close(tail, stats::pchisq(statistic, 1L, lower.tail = FALSE), tolerance)
  anchor <- identical(out$template_id, "ANCHOR_ESTIMATE_2")
  out$estimate_eligible <- point
  out$model_covariance_eligible <- !robust && covariance
  out$robust_covariance_eligible <- robust && covariance
  out <- v3fx_put(out, "estimate", beta, !is.null(beta), point, reason, root)
  out <- v3fx_put(out, if (anchor) "se_diagnostic" else "se", se, !is.null(se),
                   covariance, reason, root)
  if (anchor) {
    out$diagnostic_only <- TRUE
    return(if (point) v3fx_fail(out, "AVAILABLE", "NONE", "NONE") else
      v3fx_fail(out, "ROOT_UNAVAILABLE", "point", reason))
  }
  out$statistic_available <- stat_ok
  out$reference_eligible <- stat_ok && isTRUE(spec$reference_eligible)
  out$tail_available <- tail_ok
  out$public_available <- tail_ok
  out$interval_available <- point && covariance && isTRUE(spec$reference_eligible)
  out <- v3fx_put(out, "statistic", statistic, !is.null(statistic), stat_ok, reason, root)
  out <- v3fx_put(out, "native_tail", tail, !is.null(tail), tail_ok,
    if (stat_ok && !isTRUE(spec$reference_eligible)) "REFERENCE_UNAVAILABLE" else reason, root)
  if (out$interval_available) {
    out <- v3fx_put(out, "interval_lower_95", beta - 1.959963984540054 * se, TRUE, TRUE, root = root)
    out <- v3fx_put(out, "interval_upper_95", beta + 1.959963984540054 * se, TRUE, TRUE, root = root)
  }
  if (!point) return(v3fx_fail(out, "ROOT_UNAVAILABLE", "point", reason))
  if (!covariance) return(v3fx_fail(out, "COVARIANCE_UNAVAILABLE", "covariance", reason))
  if (!stat_ok) return(v3fx_fail(out, "STATISTIC_UNAVAILABLE", "statistic", reason))
  if (!tail_ok) return(v3fx_fail(out, "REFERENCE_UNAVAILABLE", "reference_tail", reason))
  v3fx_fail(out, "AVAILABLE", "NONE", "NONE")
}
v3fx_objective_provenance <- function() list(
  id = "joint_ln_ptmg_working_objective_v1", estimator = "joint_ln",
  criterion = "ptmg_ll", derivative_criterion = "ptmg_ll_der_hes4",
  objective_convention = "minimized_q_equals_negative_working_log_objective",
  score_convention = "maximizing_U_equals_negative_gradient_of_q",
  objective_coordinates = "beta, sigma2, gamma_nb_size",
  derivative_coordinates = "beta, log(sigma2), log(gamma_nb_size)",
  donor_unit = "independent_subject", subject_additive = TRUE,
  corrected_zero_based_positive_cell_index = TRUE)
v3fx_objective_token <- function(x) {
  is.list(x) && identical(names(x), c("scheme", "id", "gene_index")) &&
    identical(x$scheme, "process_local_exact_joint_ln_objective_context_v1") &&
    v3fx_text(x$id) && grepl("^[0-9]+[|][0-9]+$", x$id) &&
    is.integer(x$gene_index) && length(x$gene_index) == 1L && !is.na(x$gene_index)
}
v3fx_scaled <- function(x, fields, threshold) {
  is.list(x) && all(fields %in% names(x)) && length(fields) > 0L &&
    all(vapply(x[fields], function(v) v3fx_finite(v) && v <= threshold, logical(1L)))
}
v3fx_matrix_gate <- function(x) is.list(x) && isTRUE(x$usable) &&
  v3fx_finite(x$scaled_condition_number) && x$scaled_condition_number <= 1e10
v3fx_score_gate <- function(x) {
  d <- x$diagnostics
  isTRUE(x$diagnostic_available) && isTRUE(x$no_numerical_repair) &&
    v3fx_scaled(d, "constraint_residual_scaled", 1e-10) &&
    v3fx_scaled(d, c("nuisance_root_scaled", "efficient_vs_tested_score_scaled"), 1e-6) &&
    v3fx_scaled(d, c("full_donor_additivity_scaled", "coordinate_donor_additivity_scaled",
      "efficient_donor_additivity_scaled", "score_sign_aggregate_scaled", "score_sign_donor_scaled"), 1e-10) &&
    v3fx_scaled(d, "J_eff_projection_identity_scaled", 1e-8) &&
    v3fx_matrix_gate(d$H_chi_chi) && v3fx_matrix_gate(d$J_eff)
}
v3fx_endpoint_gate <- function(x) {
  d <- x$diagnostics
  is.list(x) && isTRUE(x$success) && identical(x$route, "R0") &&
    isTRUE(x$inference_available) && identical(x$objective_provenance, v3fx_objective_provenance()) &&
    v3fx_objective_token(x$objective_instance) &&
    v3fx_scaled(d, c("root_residual", "newton_displacement"), 1e-6) &&
    v3fx_scaled(d, c("candidate_objective_state_scaled", "loglik_objective_scaled",
      "loglik_ln_objective_scaled", "objective_recheck_scaled"), 1e-8) &&
    v3fx_scaled(d, "donor_additivity_scaled", 1e-10) &&
    v3fx_finite(d$curvature$scaled_min_eigenvalue) && d$curvature$scaled_min_eigenvalue >= 1e-8 &&
    v3fx_finite(d$curvature$scaled_condition_number) && d$curvature$scaled_condition_number <= 1e10
}
v3fx_gate_state <- function(computed, pass) {
  if (!isTRUE(computed)) "NOT_COMPUTED" else if (isTRUE(pass)) "PASS" else "FAIL"
}
v3fx_diagnostic <- function(score, pace, spec, context) {
  sf <- v3fx_first(v3fx_get(score, "failure_reason"), "NONE")
  pf <- v3fx_first(v3fx_get(pace, "failure_reason"), "NONE")
  # Initial NA fields are not computed values. These source branches assign qP/wU
  # before returning, including when an earlier numerical identity then fails.
  assigned <- isTRUE(pace$diagnostic_available) || pf %in% c("wU_score_identity_failed",
    "qP_nonpositive_or_numerically_zero", "wU_nonpositive_or_numerically_zero",
    "nonpositive_pace_multiplier", "invalid_adjusted_working_objective_ratio",
    "pace_decomposition_identity_failed") ||
    (!is.null(pace$qP) && !is.na(pace$qP)) || (!is.null(pace$wU) && !is.na(pace$wU))
  vals <- list(wP = pace$wP, wU_score = score$statistic, wU_pace = pace$wU,
    qP = pace$qP, multiplier = pace$multiplier, adjusted_statistic = pace$statistic)
  computed <- list(wP = v3fx_finite(pace$wP) || pf %in% c("working_objective_ratio_identity_failed", "negative_working_objective_ratio") || assigned,
    wU_score = isTRUE(score$diagnostic_available) || identical(sf, "nonfinite_or_negative_score_statistic"),
    wU_pace = assigned, qP = assigned,
    multiplier = isTRUE(pace$diagnostic_available) || pf %in% c("nonpositive_pace_multiplier", "invalid_adjusted_working_objective_ratio", "pace_decomposition_identity_failed"),
    adjusted_statistic = isTRUE(pace$diagnostic_available) || pf %in% c("nonpositive_pace_multiplier", "invalid_adjusted_working_objective_ratio", "pace_decomposition_identity_failed"))
  # Some native failure branches compute a local value but return the initialized
  # NA placeholder. Its hidden value cannot be recovered from the returned object.
  not_retained <- c(wU_score = identical(sf, "nonfinite_or_negative_score_statistic"),
    multiplier = isTRUE(computed$multiplier) && !isTRUE(pace$diagnostic_available),
    adjusted_statistic = isTRUE(computed$adjusted_statistic) && !isTRUE(pace$diagnostic_available))
  for (name in names(not_retained)) if (isTRUE(not_retained[[name]])) vals[name] <- list(NULL)
  raw <- Map(function(v, c) v3fx_endpoint(v, c, FALSE, "RAW_DIAGNOSTIC"), vals, computed)
  u <- pace$endpoints$unrestricted
  c <- pace$endpoints$constrained
  equal_gate <- function(field) {
    a <- v3fx_get(u, field); b <- v3fx_get(c, field)
    valid <- switch(field,
      gene_index = v3fx_finite(a) && v3fx_finite(b),
      n_beta = v3fx_finite(a) && a > 0 && v3fx_finite(b) && b > 0,
      n_donors = v3fx_finite(a) && a > 0 && v3fx_finite(b) && b > 0,
      objective_provenance = identical(a, v3fx_objective_provenance()) && identical(b, v3fx_objective_provenance()),
      objective_instance = v3fx_objective_token(a) && v3fx_objective_token(b), FALSE)
    v3fx_gate_state(!is.null(a) && !is.null(b), valid && identical(a, b))
  }
  gates <- list(
    qP_positive_gate = v3fx_gate_state(assigned, v3fx_finite(pace$qP) && pace$qP > .Machine$double.eps),
    wU_positive_gate = v3fx_gate_state(assigned, v3fx_finite(pace$wU) && pace$wU > .Machine$double.eps),
    score_nonnegative_gate = v3fx_gate_state(computed$wU_score, v3fx_finite(score$statistic) && score$statistic >= 0),
    same_gene_gate = equal_gate("gene_index"), same_criterion_gate = equal_gate("objective_provenance"),
    same_objective_gate = equal_gate("objective_instance"), same_dimension_gate = equal_gate("n_beta"),
    same_donors_gate = equal_gate("n_donors"),
    objective_ratio_identity_gate = v3fx_gate_state(computed$wP,
      v3fx_finite(pace$diagnostics$wP_loglik_identity_scaled) && pace$diagnostics$wP_loglik_identity_scaled <= 1e-8),
    score_projection_gate = v3fx_gate_state(
      (!is.null(score$diagnostics$J_eff_projection_identity_scaled) && !is.na(score$diagnostics$J_eff_projection_identity_scaled)) || identical(sf, "J_eff_projection_identity_failed"),
      v3fx_finite(score$diagnostics$J_eff_projection_identity_scaled) && score$diagnostics$J_eff_projection_identity_scaled <= 1e-8))
  list(request_id = spec$request_id, stage_id = v3fx_get(context$stage_ids, spec$target),
    source_first_failure_score = sf, source_first_failure_pace = pf,
    raw = raw, native_computed_value_not_retained = as.list(not_retained), independent_gates = gates,
    native_gate_records = list(score = score$diagnostics, pace = pace$diagnostics),
    no_source_first_cause_override = TRUE)
}
v3fx_jln <- function(fit, spec, context) {
  out <- v3fx_new(spec); out$attempted <- TRUE
  item <- v3fx_row(fit$summary, context$focal_gene); row <- item$row; i <- item$index
  a <- v3fx_row(fit$availability, context$focal_gene)$row
  p <- fit$provenance; g <- v3fx_row(p$per_gene, context$focal_gene)$row
  v3fx_assert(identical(p$route, "LN") && identical(p$requested_model, "LN") &&
    identical(p$effective_model, "LN") && identical(p$estimator, "ln_joint_root") &&
    is.null(fit$operational_fallback), "jln_route_identity")
  for (key in c("certified_root", "inference_status", "strict_inference_status",
      "enabled_inference_status", "inference_source", "newly_enabled",
      "availability_transition", "resolution_policy_version")) {
    v3fx_assert(key %in% names(a) && key %in% names(g) && identical(a[[key]], g[[key]]),
      paste0("jln_availability_provenance:", key))
  }
  selected <- identical(a$availability, "inference") && isTRUE(a$inference_supported) &&
    isTRUE(a$certified_root) && identical(a$inference_source, "certified_selected_root") &&
    identical(a$estimate_source, "joint_ln")
  out$root_certified <- selected
  out$native_availability <- a
  primary <- fit$diagnostics$raw[[i]]
  cap <- p$test_capabilities
  v3fx_assert(is.data.frame(cap) && all(c("test", "public_available", "status") %in% names(cap)), "jln_capability_schema")
  cs <- cap[cap$test == "score", , drop = FALSE]
  v3fx_assert(nrow(cs) == 1L && identical(cs$public_available[[1L]], FALSE) &&
    identical(cs$status[[1L]], "joint_ln_calibration_pending"), "jln_public_boundary")
  if (!grepl("DIAGNOSTIC", spec$method_route)) {
    robust <- identical(spec$method_route, "JLN_WALD_ROBUST")
    beta <- v3fx_num(row, paste0("logFC_", spec$target))
    se <- v3fx_num(row, paste0(if (robust) "se_robust_" else "se_", spec$target))
    tail <- v3fx_num(row, paste0(if (robust) "p_robust_" else "p_naive_", spec$target))
    statistic <- if (robust) v3fx_num(row, paste0("wald_stat_", spec$target)) else
      if (v3fx_finite(beta) && v3fx_finite(se) && se > 0) (beta / se)^2 else NULL
    return(list(request = v3fx_wald(out, spec, beta, se, statistic, tail, selected,
      selected, !robust || isTRUE(row[[paste0("wald_success_", spec$target)]]),
      v3fx_root(context), v3fx_first(row[[paste0("wald_failure_", spec$target)]],
        v3fx_first(primary$failure_reason, "jln_root_or_covariance_unavailable"))), diagnostic = NULL))
  }
  v3fx_assert(is.list(primary), "jln_raw_missing_for_diagnostic_request")
  v3fx_assert(is.null(fit$lrt_details), "jln_public_lrt_details_forbidden")
  for (target in c("x", "z")) {
    for (prefix in c("score_adj_", "p_score_adj_", "score_ridge_"))
      v3fx_assert(is.na(v3fx_num(row, paste0(prefix, target))), "jln_public_score_not_withheld")
    v3fx_assert(!isTRUE(row[[paste0("score_success_", target)]]), "jln_public_score_success")
    if (selected) v3fx_assert(identical(row[[paste0("score_failure_", target)]],
      "joint_ln_calibration_pending"), "jln_public_status_changed")
  }
  if (!selected) return(list(request = v3fx_fail(out, "ROOT_UNAVAILABLE", "selected_root",
    v3fx_first(primary$failure_reason, "selected_root_unavailable")), diagnostic = NULL))
  v3fx_assert(identical(primary$route, "R0") && isTRUE(primary$inference_available) &&
    identical(primary$ln_joint$objective_provenance, v3fx_objective_provenance()) &&
    v3fx_objective_token(primary$ln_joint$objective_instance), "jln_primary_identity")
  v3fx_assert(identical(names(primary$lrt), c("x", "z")), "jln_constrained_order")
  root <- primary$lrt[[spec$target]]$constrained
  score <- v3fx_get(v3fx_get(root, "ln_joint"), "score_diagnostic", list())
  pace <- v3fx_get(v3fx_get(root, "ln_joint"), "pace_ratio_diagnostic", list())
  diagnostic <- v3fx_diagnostic(score, pace, spec, context)
  if (!is.list(root) || !isTRUE(root$inference_available)) return(list(request =
    v3fx_fail(out, "ROOT_UNAVAILABLE", "constrained_null_state", v3fx_first(root$failure_reason, "constrained_root_unavailable")), diagnostic = diagnostic))
  map <- p$coefficient_map_internal_to_public
  cols <- context$design_columns
  v3fx_assert(is.matrix(map) && identical(dim(map), c(length(cols), length(cols))) &&
    all(is.finite(map)) && spec$target %in% cols, "jln_coefficient_map")
  L <- matrix(0, 1L, length(cols)); L[1L, match(spec$target, cols)] <- 1; L <- L %*% map
  v3fx_assert(identical(root$route, "R0") && isTRUE(root$lrt_gate$converged) &&
    isTRUE(root$lrt_gate$interior) && isTRUE(root$lrt_gate$nuisance_interior) &&
    isTRUE(root$lrt_gate$constraint_satisfied) &&
    identical(as.numeric(root$constraint$L), as.numeric(L)) &&
    identical(as.numeric(root$constraint$b), 0) &&
    identical(root$ln_joint$objective_instance, primary$ln_joint$objective_instance) &&
    identical(root$ln_joint$objective_provenance, v3fx_objective_provenance()), "jln_null_identity")
  pace_request <- identical(spec$method_route, "JLN_PACE_DIAGNOSTIC")
  value <- if (pace_request) pace else score
  if (length(value)) v3fx_assert(identical(value$public_available, FALSE) &&
    identical(value$public_status, "joint_ln_calibration_pending"), "jln_raw_public_boundary")
  native_ok <- isTRUE(value$diagnostic_available)
  score_ok <- v3fx_score_gate(score) && identical(score$score_sign, "maximizing_U_equals_negative_gradient_of_q") &&
    identical(as.numeric(score$hypothesis$L), as.numeric(L)) &&
    identical(as.numeric(score$hypothesis$b), 0) && identical(score$hypothesis$rank, 1L) &&
    v3fx_finite(score$statistic) && score$statistic >= 0
  pass <- native_ok && score_ok
  if (pace_request) {
    d <- pace$diagnostics
    pass <- pass && identical(pace$method, "pace_invariant_joint_ln_working_objective_ratio_audit") &&
      isTRUE(pace$no_numerical_repair) && identical(pace$score_diagnostic, score) &&
      identical(pace$wU, score$statistic) && identical(pace$scale, pace$multiplier) &&
      identical(pace$statistic, pace$adjusted_ratio) &&
      all(vapply(d[c("same_criterion", "same_objective_instance", "same_objective", "same_gene", "same_dimension", "same_donor_count")], isTRUE, logical(1L))) &&
      v3fx_scaled(d, "wP_loglik_identity_scaled", 1e-8) &&
      v3fx_scaled(d, c("H_eff_projection_identity_scaled", "wU_score_identity_scaled", "pace_decomposition_identity_scaled"), 1e-8) &&
      v3fx_matrix_gate(d$H_eff) && v3fx_matrix_gate(d$J_eff) &&
      v3fx_endpoint_gate(pace$endpoints$unrestricted) && v3fx_endpoint_gate(pace$endpoints$constrained) &&
      identical(pace$objective_instance, primary$ln_joint$objective_instance) &&
      identical(pace$endpoints$unrestricted$objective_instance, pace$objective_instance) &&
      identical(pace$endpoints$constrained$objective_instance, pace$objective_instance) &&
      v3fx_finite(pace$wP) && pace$wP >= 0 && v3fx_finite(pace$qP) && pace$qP > .Machine$double.eps &&
      v3fx_finite(pace$wU) && pace$wU > .Machine$double.eps &&
      v3fx_close(pace$multiplier, pace$wU / pace$qP) &&
      v3fx_close(pace$statistic, pace$multiplier * pace$wP)
  }
  failure <- v3fx_first(value$failure_reason, "diagnostic_identity_or_numerics_unavailable")
  sid <- v3fx_root(context, spec$target)
  if (pace_request) {
    mapping <- c(wP = "wP", wU = "wU_pace", qP = "qP", multiplier = "multiplier", adjusted_statistic = "adjusted_statistic")
    for (field in names(mapping)) {
      raw <- diagnostic$raw[[mapping[[field]]]]
      out <- v3fx_put(out, field, raw$state$raw_value, raw$state$computed,
        pass, failure, sid)
      out$endpoint_states[[field]]$raw_token <- raw$state$raw_token
    }
  } else {
    out <- v3fx_put(out, "statistic", diagnostic$raw$wU_score$state$raw_value,
      diagnostic$raw$wU_score$state$computed, pass, failure, sid)
    out$endpoint_states$statistic$raw_token <- diagnostic$raw$wU_score$state$raw_token
  }
  out$statistic_available <- pass
  ref <- pass && isTRUE(spec$reference_eligible) && identical(value$df, 1L) &&
    identical(value$theoretical_df, 1L) && identical(value$theoretical_reference,
      "chi-square first-order reference only under smooth interior independent-donor fixed-dimension regularity")
  out$reference_eligible <- ref
  out$tail_available <- ref
  if (ref) out <- v3fx_put(out, "candidate_tail", stats::pchisq(value$statistic, 1L, lower.tail = FALSE), TRUE, TRUE, root = sid)
  out <- if (ref) v3fx_fail(out, "AVAILABLE", "NONE", "NONE") else if (pass)
    v3fx_fail(out, "REFERENCE_UNAVAILABLE", "reference_tail", "candidate_reference_ineligible") else
    v3fx_fail(out, "STATISTIC_UNAVAILABLE", "statistic_construction", failure)
  list(request = out, diagnostic = diagnostic)
}
v3fx_pgmm <- function(fit, spec, context) {
  out <- v3fx_new(spec); out$attempted <- TRUE
  item <- v3fx_row(fit$summary, context$focal_gene); row <- item$row; i <- item$index
  p <- fit$provenance
  v3fx_assert(identical(p$route, "PGMM") && identical(p$requested_model, "PGMM") &&
    identical(p$effective_model, "PGMM") && identical(p$estimator, "pgmm_exact_marginal") &&
    identical(p$model_covariance, "pgmm_observed_information") &&
    identical(p$robust_covariance, "pgmm_donor_sandwich") &&
    identical(as.character(fit$algorithm[[i]]), "PGMM") && is.null(fit$operational_fallback), "pgmm_route_identity")
  v3fx_assert(identical(p$optimizer$primary_backend, "nlminb") &&
    identical(p$optimizer$scope, "main_unconstrained_fit") && identical(p$optimizer$retry_requested, FALSE) &&
    identical(p$optimizer$main_control, list(iter.max = 500L, eval.max = 500L)), "pgmm_control_provenance")
  v3fx_assert(!any(grepl("^(score_|p_score_|lrt_|p_lrt_)", names(row))) &&
    is.null(fit$lrt_details) && is.null(fit$diagnostics$lrt), "pgmm_unplanned_test")
  raw <- fit$diagnostics$raw[[i]]
  v3fx_assert(is.list(raw) && is.list(raw$diagnostics) && is.list(raw$raw_fit), "pgmm_raw_schema")
  code <- raw$raw_fit$convergence
  v3fx_assert(v3fx_scalar(code), "pgmm_native_code_type")
  native <- v3fx_finite(code) && code == trunc(code) &&
    ((identical(raw$optimizer, "nlminb") && code == 0) ||
     (identical(raw$optimizer, "bobyqa") && code %in% 1:4))
  v3fx_assert(identical(isTRUE(row$optimizer_success), native) &&
    identical(isTRUE(raw$diagnostics$optimizer_success), native), "pgmm_native_acceptance_disagrees")
  if (identical(raw$optimizer, "nlminb")) v3fx_assert(
    identical(raw$diagnostics$optimizer_control, list(iter.max = 500L, eval.max = 500L)), "pgmm_effective_control")
  out$optimizer_accepted <- native
  out$native_optimizer <- list(backend = raw$optimizer, code = code,
    aggregate_code = fit$convergence[[i]], diagnostics = raw$diagnostics)
  robust <- identical(spec$method_route, "PGMM_WALD_ROBUST")
  beta <- v3fx_num(row, paste0("logFC_", spec$target))
  se <- v3fx_num(row, paste0(if (robust) "se_robust_" else "se_", spec$target))
  statistic <- v3fx_num(row, paste0(if (robust) "wald_stat_" else "model_wald_stat_", spec$target))
  tail <- v3fx_num(row, paste0(if (robust) "p_robust_" else "p_naive_", spec$target))
  success <- row[[paste0(if (robust) "wald_success_" else "model_wald_success_", spec$target)]]
  failure <- row[[paste0(if (robust) "wald_failure_" else "model_wald_failure_", spec$target)]]
  if (!native) v3fx_assert(is.na(se) && is.na(statistic) && is.na(tail) && !isTRUE(success), "pgmm_rejected_public_inference_unmasked")
  out <- v3fx_wald(out, spec, beta, se, statistic, tail, native, native, isTRUE(success),
    v3fx_root(context), v3fx_first(failure, "pgmm_covariance_or_native_acceptance_unavailable"))
  if (!native) out <- v3fx_fail(out, "OPTIMIZER_REJECTED", "fit_optimizer", "optimizer_not_converged")
  list(request = out, diagnostic = NULL)
}
v3fx_hl <- function(fit, spec, context) {
  out <- v3fx_new(spec); out$attempted <- TRUE
  item <- v3fx_row(fit$summary, context$focal_gene); row <- item$row; i <- item$index
  p <- fit$provenance; g <- v3fx_row(p$per_gene, context$focal_gene)$row
  v3fx_assert(identical(p$route, "HL") && identical(p$requested_model, "HL") &&
    identical(p$effective_model, "HL") && identical(p$estimator, "first_order_nested_hl") &&
    identical(p$model_covariance, "not_reported") &&
    identical(p$robust_covariance, "hl_first_order_augmented_donor_sandwich") &&
    is.null(fit$operational_fallback) && is.null(fit$hl_adj_details) &&
    !any(grepl("^(hl_lrt_|p_hl_lrt_|hl_lrt_scale_|pace_|wP$|wU$|qP$)", names(row))), "hl_route_or_ratio_boundary")
  v3fx_assert(identical(row$fit_success, g$fit_success) && identical(row$covariance_success, g$covariance_success), "hl_provenance_disagrees")
  v3fx_assert(is.na(v3fx_num(row, paste0("se_", spec$target))) &&
    is.na(v3fx_num(row, paste0("p_naive_", spec$target))), "hl_model_covariance_unexpected")
  point <- isTRUE(g$fit_success)
  out$native_availability <- g
  if (identical(spec$method_route, "HL_WALD_ROBUST")) {
    out$root_certified <- point
    success <- isTRUE(row[[paste0("wald_success_", spec$target)]])
    if (success) v3fx_assert(identical(as.integer(row[[paste0("wald_df_", spec$target)]]), 1L) &&
      identical(as.integer(row[[paste0("wald_contrast_rank_", spec$target)]]), 1L) &&
      identical(as.integer(row[[paste0("wald_covariance_rank_", spec$target)]]), 1L), "hl_wald_rank_reference")
    out$reference_native_parameters <- list(df = row[[paste0("wald_df_", spec$target)]],
      donor_count = row[[paste0("wald_m_", spec$target)]],
      contrast_rank = row[[paste0("wald_contrast_rank_", spec$target)]],
      covariance_rank = row[[paste0("wald_covariance_rank_", spec$target)]])
    return(list(request = v3fx_wald(out, spec, v3fx_num(row, paste0("logFC_", spec$target)),
      v3fx_num(row, paste0("se_robust_", spec$target)), v3fx_num(row, paste0("wald_stat_", spec$target)),
      v3fx_num(row, paste0("p_robust_", spec$target)), point,
      point && isTRUE(g$covariance_success), success, v3fx_root(context),
      v3fx_first(row[[paste0("wald_failure_", spec$target)]], "hl_point_or_covariance_unavailable")), diagnostic = NULL))
  }
  if (!point) return(list(request = v3fx_fail(out, "ROOT_UNAVAILABLE", "point_fit",
    v3fx_first(row$fit_failure, "hl_primary_fit_unavailable")), diagnostic = NULL))
  objects <- fit$diagnostics$hl_adj[[i]]
  v3fx_assert(identical(names(objects), c("x", "z")), "hl_score_order")
  obj <- objects[[spec$target]]; test <- obj$score
  statistic <- v3fx_num(row, paste0("hl_score_adj_", spec$target))
  tail <- v3fx_num(row, paste0("p_hl_score_", spec$target))
  success <- isTRUE(row[[paste0("hl_score_success_", spec$target)]]) && isTRUE(test$success)
  if (success) {
    v3fx_assert(identical(test$null_fit$root_type, "full_chi_score_null") &&
      identical(test$null_fit$object_type, "full_chi_score_null") &&
      identical(as.integer(test$df), 1L), "hl_score_null_type_or_df")
    cols <- context$design_columns
    L <- matrix(0, 1L, length(cols)); L[1L, match(spec$target, cols)] <- 1
    map <- fit$diagnostics$design_transform$M_X
    v3fx_assert(is.matrix(map) && identical(dim(map), c(length(cols), length(cols))) &&
      all(is.finite(map)), "hl_design_transform_missing")
    v3fx_assert(is.list(obj$contrast_report) && identical(as.numeric(obj$contrast_report$R), as.numeric(L)) &&
      identical(as.numeric(obj$contrast_report$rhs), 0), "hl_report_contrast")
    v3fx_assert(is.list(obj$contrast_internal) && is.matrix(obj$contrast_internal$R) &&
      all(is.finite(obj$contrast_internal$R)) && identical(as.numeric(obj$contrast_internal$rhs), 0), "hl_internal_contrast")
    v3fx_assert(v3fx_vector_close(as.numeric(obj$contrast_internal$R), as.numeric(L %*% map)), "hl_contrast_map")
    out$constraint_map <- list(report = obj$contrast_report, internal = obj$contrast_internal,
      map_verified = TRUE, native_transform = fit$diagnostics$design_transform[c("means", "sds", "intcol", "c_int", "M_X", "M_X_inv")])
  }
  stat_ok <- success && v3fx_finite(statistic) && statistic >= 0
  out$root_certified <- success
  ref <- stat_ok && isTRUE(spec$reference_eligible)
  tail_ok <- ref && v3fx_prob(tail) && v3fx_close(tail, stats::pchisq(statistic, 1L, lower.tail = FALSE))
  failure <- v3fx_first(row[[paste0("hl_score_failure_", spec$target)]], "hl_score_unavailable")
  out$statistic_available <- stat_ok; out$reference_eligible <- ref; out$tail_available <- tail_ok
  # Native full-chi Score exists publicly, but this packet retains it only as a
  # study-side test endpoint; its native capability is kept separately below.
  out$public_available <- FALSE
  out$native_score_public_available <- tail_ok
  out <- v3fx_put(out, "statistic", statistic, TRUE, stat_ok, failure, v3fx_root(context, spec$target))
  out <- v3fx_put(out, "candidate_tail", tail, TRUE, tail_ok, failure, v3fx_root(context, spec$target))
  out <- if (tail_ok) v3fx_fail(out, "AVAILABLE", "NONE", "NONE") else
    v3fx_fail(out, if (stat_ok) "REFERENCE_UNAVAILABLE" else "ROOT_UNAVAILABLE", "full_chi_score", failure)
  list(request = out, diagnostic = list(request_id = spec$request_id,
    native_failure = test$reason, native_status = test$status,
    root_type = test$null_fit$root_type, object_type = test$null_fit$object_type))
}
v3fx_nebula <- function(fit, spec, context) {
  out <- v3fx_new(spec); out$attempted <- TRUE
  item <- v3fx_row(fit$summary, context$focal_gene); row <- item$row; i <- item$index
  expected <- if (identical(spec$method_route, "NEBULA_LN_MODEL_WALD")) "NBGMM (LN)" else "NBGMM (HL)"
  out$returned_algorithm <- as.character(fit$algorithm[[i]])
  if (!identical(out$returned_algorithm, expected)) return(list(request =
    v3fx_fail(out, "ROUTE_MISMATCH", "route", "nebula_returned_algorithm_mismatch"), diagnostic = NULL))
  code <- fit$convergence[[i]]
  point <- v3fx_finite(code) && code == trunc(code) && code %in% c(-10, 0, 1)
  out$optimizer_accepted <- point
  beta <- v3fx_num(row, paste0("logFC_", spec$target)); se <- v3fx_num(row, paste0("se_", spec$target))
  tail <- v3fx_num(row, paste0("p_", spec$target))
  cols <- context$design_columns; p <- length(cols)
  names_cov <- paste0("cov_", seq_len(p * (p + 1L) / 2L))
  v3fx_assert(is.data.frame(fit$covariance) && all(names_cov %in% names(fit$covariance)) &&
    nrow(fit$covariance) == nrow(fit$summary), "nebula_covariance_schema")
  values <- as.numeric(unlist(fit$covariance[i, names_cov, drop = FALSE], use.names = FALSE))
  v3fx_assert(is.data.frame(fit$overdispersion) && all(c("Subject", "Cell") %in% names(fit$overdispersion)) &&
    nrow(fit$overdispersion) == nrow(fit$summary), "nebula_dispersion_schema")
  dispersion_ok <- v3fx_finite(fit$overdispersion$Subject[[i]]) && v3fx_finite(fit$overdispersion$Cell[[i]])
  covariance <- matrix(0, p, p); covariance[lower.tri(covariance, diag = TRUE)] <- values
  covariance <- covariance + t(covariance) - diag(diag(covariance))
  eig <- if (all(is.finite(covariance))) eigen(covariance, symmetric = TRUE, only.values = TRUE)$values else NA_real_
  j <- match(spec$target, cols); variance <- covariance[j, j]
  covariance_ok <- dispersion_ok && all(is.finite(values)) && all(is.finite(eig)) &&
    min(eig) >= -sqrt(.Machine$double.eps) * max(1, max(abs(diag(covariance)))) &&
    v3fx_finite(variance) && variance > 0 && v3fx_close(se^2, variance, 1e-7)
  statistic <- if (v3fx_finite(beta) && v3fx_finite(variance) && variance > 0) beta^2 / variance else NULL
  list(request = v3fx_wald(out, spec, beta, se, statistic, tail, point, point && covariance_ok,
    TRUE, v3fx_root(context), "nebula_point_covariance_or_tail_unavailable", 1e-7), diagnostic = NULL)
}
v3fx_gene_value <- function(value, gene, index, genes) {
  if (!is.numeric(value)) return(NULL)
  if (length(value) == 1L) return(value)
  if (!is.null(names(value))) {
    if (sum(names(value) == gene) != 1L) return(NULL)
    return(value[[gene]])
  }
  if (length(value) == length(genes)) value[[index]] else NULL
}
v3fx_edger <- function(envelope, spec, context) {
  out <- v3fx_new(spec); out$attempted <- TRUE; gene <- context$focal_gene
  keep <- envelope$keep
  v3fx_assert(is.logical(keep) && !anyNA(keep) && !is.null(names(keep)) &&
    !anyDuplicated(names(keep)) && gene %in% names(keep), "edger_keep_mask")
  if (!keep[[gene]]) return(list(request = v3fx_fail(out, "TARGET_FILTERED", "filter", "filterByExpr_false"), diagnostic = NULL))
  fit <- envelope$fit; test <- envelope$test; top <- envelope$table; genes <- names(keep)[keep]
  v3fx_assert(is.matrix(fit$coefficients) && is.matrix(fit$unshrunk.coefficients) &&
    identical(dimnames(fit$coefficients), dimnames(fit$unshrunk.coefficients)) &&
    identical(rownames(fit$coefficients), genes) && spec$target %in% colnames(fit$coefficients), "edger_coefficient_schema")
  beta <- fit$unshrunk.coefficients[gene, spec$target]
  shrunken <- fit$coefficients[gene, spec$target]
  point <- v3fx_finite(beta)
  out$estimate_eligible <- point
  out <- v3fx_put(out, "estimate_log", beta, TRUE, point, "edger_coefficient_unavailable", v3fx_root(context))
  if (is.null(test) || is.null(top)) return(list(request = v3fx_fail(out, "STATISTIC_UNAVAILABLE", "native_ql_test", "native_ql_test_not_computed"), diagnostic = NULL))
  v3fx_assert(is.data.frame(test$table) && identical(rownames(test$table), genes) &&
    all(c("F", "PValue") %in% names(test$table)) && is.data.frame(top) &&
    identical(rownames(top), genes) && "logFC" %in% names(top), "edger_test_schema")
  statistic <- test$table[gene, "F"]; tail <- test$table[gene, "PValue"]
  i <- match(gene, genes)
  df1 <- v3fx_gene_value(test$df.test, gene, i, genes)
  df2 <- v3fx_gene_value(test$df.total, gene, i, genes)
  scale_ok <- v3fx_close(top[gene, "logFC"] * log(2), shrunken, 1e-7)
  stat_ok <- v3fx_finite(statistic) && statistic >= 0 && scale_ok
  ref <- stat_ok && isTRUE(spec$reference_eligible) && v3fx_finite(df1) && df1 > 0 && v3fx_finite(df2) && df2 > 0
  tail_ok <- ref && v3fx_prob(tail)
  # Do not recompute an F tail: the native result may apply the Poisson bound.
  out$statistic_available <- stat_ok; out$reference_eligible <- ref; out$tail_available <- tail_ok
  out$public_available <- tail_ok
  for (field in c("F", "native_tail", "df1", "df2_total")) {
    value <- switch(field, F = statistic, native_tail = tail, df1 = df1, df2_total = df2)
    ok <- switch(field, F = stat_ok, native_tail = tail_ok, df1 = ref, df2_total = ref)
    out <- v3fx_put(out, field, value, !is.null(value), ok, "native_ql_reference_or_scale_unavailable", v3fx_root(context))
  }
  out$reference_native_parameters <- list(df1 = df1, df2_total = df2,
    residual_df = v3fx_gene_value(fit$df.residual, gene, i, genes),
    residual_df_zeros = v3fx_gene_value(fit$df.residual.zeros, gene, i, genes),
    residual_df_adjusted = v3fx_gene_value(fit$df.residual.adj, gene, i, genes),
    poisson_bound_details = v3fx_get(envelope$panel, "native_tail_adjustments"))
  out$coefficient_diagnostics <- list(unshrunk_natural_log = beta, shrunken_natural_log = shrunken,
    topTags_log2 = top[gene, "logFC"], topTags_to_shrunken_identity = scale_ok)
  list(request = if (tail_ok) v3fx_fail(out, "AVAILABLE", "NONE", "NONE") else
    v3fx_fail(out, if (stat_ok) "REFERENCE_UNAVAILABLE" else "STATISTIC_UNAVAILABLE", "native_ql_test", "native_ql_reference_or_scale_unavailable"), diagnostic = NULL)
}
v3fx_devil <- function(envelope, spec, context) {
  out <- v3fx_new(spec); out$attempted <- TRUE; fit <- envelope$fit; gene <- context$focal_gene
  cols <- context$design_columns; contrast <- envelope$contrast
  v3fx_assert(is.matrix(fit$beta) && gene %in% rownames(fit$beta) && ncol(fit$beta) == length(cols) &&
    is.numeric(contrast) && length(contrast) == length(cols) && all(is.finite(contrast)), "devil_beta_contrast_schema")
  expected <- rep(0, length(cols)); expected[match(spec$target, cols)] <- 1
  v3fx_assert(identical(as.numeric(contrast), expected), "devil_contrast_identity")
  i <- match(gene, rownames(fit$beta)); beta <- as.numeric(fit$beta[i, ])
  estimate <- sum(beta * contrast); alpha <- fit$overdispersion[[i]]; iters <- fit$iterations$beta_iters[[i]]
  identity_verified <- isTRUE(envelope$panel$native_fit_identity_verified)
  convergence_verified <- isTRUE(envelope$panel$native_convergence_verified)
  point <- identity_verified && convergence_verified && all(is.finite(beta)) && v3fx_finite(alpha) && alpha >= 0 &&
    v3fx_finite(iters) && iters == trunc(iters) && iters >= 0 && iters < 200
  out$native_fit_identity_verified <- identity_verified
  out$native_convergence_verified <- convergence_verified
  out$optimizer_accepted <- point; out$estimate_eligible <- point
  out <- v3fx_put(out, "estimate_log", estimate, TRUE, point, "devil_point_unavailable", v3fx_root(context))
  if (!identity_verified) return(list(request = v3fx_mask(out, "SCHEMA_INVALID", "native_fit_identity",
    "devil_native_fit_identity_not_verified"), diagnostic = NULL))
  if (!convergence_verified) return(list(request = v3fx_mask(out, "ROOT_UNAVAILABLE", "native_convergence",
    "devil_native_convergence_not_verified"), diagnostic = NULL))
  covariance <- envelope$covariance; df <- envelope$df
  v3fx_assert(is.matrix(fit$input_matrix), "devil_input_dimensions_missing")
  v3fx_assert(v3fx_finite(df) && df == ncol(fit$input_matrix) - 2, "devil_native_df_identity")
  component <- function(name) {
    V <- v3fx_get(covariance, name)
    valid <- point && is.matrix(V) && identical(dim(V), c(length(cols), length(cols))) &&
      all(is.finite(V)) && v3fx_vector_close(as.numeric(V), as.numeric(t(V)), 1e-6) && all(diag(V) > 0)
    variance <- if (valid) as.numeric(t(contrast) %*% V %*% contrast) else NULL
    valid <- valid && v3fx_finite(variance) && variance > 0 && df > 0
    value <- if (valid) 2 * stats::pt(abs(estimate / sqrt(variance)), df = df, lower.tail = FALSE) else NULL
    list(value = value, valid = valid && v3fx_prob(value), computed = valid)
  }
  a <- component("clustered"); b <- component("unclustered")
  out <- v3fx_put(out, "component_tail_1", a$value, a$computed, a$valid, "clustered_component_unavailable", v3fx_root(context))
  out <- v3fx_put(out, "component_tail_2", b$value, b$computed, b$valid, "unclustered_component_unavailable", v3fx_root(context))
  test <- envelope$test
  test_row <- NULL
  if (!is.null(test)) {
    v3fx_assert(is.data.frame(test) && all(c("name", "lfc", "pval", "adj_pval") %in% names(test)), "devil_test_schema")
    j <- which(as.character(test$name) == gene); v3fx_assert(length(j) == 1L, "devil_test_focal_identity")
    test_row <- as.list(test[j, , drop = FALSE])
  }
  native <- v3fx_get(test_row, "pval")
  max_ok <- a$valid && b$valid && v3fx_prob(native) &&
    v3fx_close(native, max(a$value, b$value), 1e-7) &&
    v3fx_close(test_row$adj_pval, native, 1e-7) &&
    v3fx_close(test_row$lfc, max(-10, min(10, estimate / log(2))), 1e-7)
  out$reference_eligible <- a$valid && b$valid && isTRUE(spec$reference_eligible)
  out$tail_available <- max_ok && out$reference_eligible; out$public_available <- out$tail_available
  out$reference_native_parameters <- list(df = df, native_reference = "maximum_of_clustered_and_unclustered_two_sided_t_tails")
  out$component_status <- list(clustered = a$valid, unclustered = b$valid,
    native_max_identity = max_ok, beta_iterations = iters, alpha = alpha)
  out <- v3fx_put(out, "native_max_tail", native, !is.null(native), out$tail_available, "native_max_requires_both_components", v3fx_root(context))
  list(request = if (out$tail_available) v3fx_fail(out, "AVAILABLE", "NONE", "NONE") else
    v3fx_fail(out, if (!point) "OPTIMIZER_REJECTED" else "NATIVE_COMPONENT_UNAVAILABLE", "native_component", "native_max_requires_both_components"), diagnostic = NULL)
}
v3f_extract_result <- function(fit, case, fit_group, targets, context) {
  v3fx_assert(is.list(context) && identical(context$schema_id, "v3f_native_objects_v1"), "extractor_context_schema")
  specs <- context$requests
  if (is.data.frame(specs)) specs <- lapply(seq_len(nrow(specs)), function(i) as.list(specs[i, , drop = FALSE]))
  v3fx_assert(is.list(specs) && length(specs) > 0L && v3fx_text(context$focal_gene) &&
    is.character(context$design_columns) && !anyDuplicated(context$design_columns), "extractor_planned_context")
  keys <- vapply(specs, function(s) {
    v3fx_assert(all(vapply(s[c("request_id", "dataset_id", "fit_id", "method_route", "target",
      "reference_id", "label_policy", "target_state", "coefficient_scale_id", "inferential_unit")], v3fx_text, logical(1L))), "planned_request_identity_missing")
    v3fx_assert(s$target %in% targets && s$target %in% context$design_columns, "planned_target_mismatch")
    v3fx_assert(is.logical(s$reference_eligible) && length(s$reference_eligible) == 1L && !is.na(s$reference_eligible) &&
      is.logical(s$target_identity_supported) && length(s$target_identity_supported) == 1L && !is.na(s$target_identity_supported),
      "explicit_reference_and_target_gate_required")
    if (s$method_route %in% c("JLN_SCORE_DIAGNOSTIC", "JLN_PACE_DIAGNOSTIC")) {
      v3fx_assert(v3fx_text(v3fx_get(context$stage_ids, s$target)),
        "planned_jln_diagnostic_stage_id_required")
    }
    s$request_id
  }, character(1L))
  v3fx_assert(!anyDuplicated(keys), "duplicate_planned_request_id")
  requests <- setNames(vector("list", length(specs)), keys); diagnostics <- list()
  for (j in seq_along(specs)) {
    spec <- specs[[j]]
    result <- tryCatch({
      initial <- v3fx_new(spec)
      v3fx_assert(spec$method_route %in% c("JLN_WALD_MODEL", "JLN_WALD_ROBUST", "JLN_SCORE_DIAGNOSTIC",
        "JLN_PACE_DIAGNOSTIC", "PGMM_WALD_MODEL", "PGMM_WALD_ROBUST", "HL_WALD_ROBUST", "HL_FULL_CHI_SCORE",
        "NEBULA_LN_MODEL_WALD", "NEBULA_HL_MODEL_WALD", "EDGER_NATIVE_ROBUST_QL_F", "DEVIL_NATIVE_MAXP"), "unregistered_method_route")
      block <- v3fx_get(case, "plan_block", v3fx_get(case, "block_id"))
      if (identical(block, "I")) v3fx_assert(identical(initial$template_id, "ANCHOR_ESTIMATE_2") && !spec$reference_eligible &&
        spec$method_route %in% c("JLN_WALD_MODEL", "JLN_WALD_ROBUST", "PGMM_WALD_MODEL", "PGMM_WALD_ROBUST"), "block_I_test_or_interval_forbidden")
      missing_native <- is.null(fit)
      if (!missing_native && grepl("^DEVIL_|^EDGER_", spec$method_route)) {
        filtered_focal <- grepl("^EDGER_", spec$method_route) &&
          is.logical(fit$keep) && context$focal_gene %in% names(fit$keep) &&
          identical(fit$keep[[context$focal_gene]], FALSE)
        missing_native <- is.null(fit$fit) && !filtered_focal
      }
      if (missing_native) {
        failure <- v3fx_get(context, "failure", list())
        initial$attempted <- isTRUE(failure$attempted)
        list(request = v3fx_fail(initial, v3fx_first(failure$state, "NOT_COMPUTED"),
          v3fx_first(failure$stage, "before_fit"), v3fx_first(failure$reason, "fit_not_returned")), diagnostic = NULL)
      } else if (grepl("^JLN_", spec$method_route)) {
        v3fx_jln(fit, spec, context)
      } else if (grepl("^PGMM_", spec$method_route)) {
        v3fx_pgmm(fit, spec, context)
      } else if (grepl("^HL_", spec$method_route)) {
        v3fx_hl(fit, spec, context)
      } else if (grepl("^NEBULA_", spec$method_route)) {
        v3fx_nebula(fit, spec, context)
      } else if (grepl("^EDGER_", spec$method_route)) {
        v3fx_edger(fit, spec, context)
      } else if (grepl("^DEVIL_", spec$method_route)) {
        v3fx_devil(fit, spec, context)
      } else stop("unsupported_planned_route", call. = FALSE)
    }, error = function(e) {
      out <- v3fx_new(spec); out$attempted <- !is.null(fit)
      list(request = v3fx_fail(out, "SCHEMA_INVALID", "adapter_schema", conditionMessage(e)), diagnostic = NULL)
    })
    # A later native test/component failure does not erase an earlier valid
    # fitted estimate. Keep the action's first cause as separate retained evidence.
    result$request$action_first_failure <- v3fx_get(context, "failure")
    if (v3fx_fatal_action_failure(context$failure)) {
      result$request <- v3fx_mask(result$request,
        v3fx_first(context$failure$state, "ROOT_UNAVAILABLE"),
        v3fx_first(context$failure$stage, "native_fit_identity"),
        v3fx_first(context$failure$reason, "fatal_action_failure"))
    } else if (is.list(context$failure) &&
        !result$request$terminal_state %in% c("AVAILABLE", "SCHEMA_INVALID", "TARGET_FILTERED")) {
      result$request$first_failure <- v3fx_first(context$failure$reason, result$request$first_failure)
      result$request$first_failure_stage <- v3fx_first(context$failure$stage, result$request$first_failure_stage)
    }
    # Allocated diagnostic keys survive upstream failure. These rows describe
    # absence of computation; they do not create a root, native result, or failure.
    if (is.null(result$diagnostic) && spec$method_route %in%
        c("JLN_SCORE_DIAGNOSTIC", "JLN_PACE_DIAGNOSTIC")) {
      result$diagnostic <- v3fx_diagnostic(list(), list(), spec, context)
      result$diagnostic["source_first_failure_score"] <- list(NULL)
      result$diagnostic["source_first_failure_pace"] <- list(NULL)
      result$diagnostic$absence_reason <- list(
        state = result$request$terminal_state,
        stage = result$request$first_failure_stage,
        reason = result$request$first_failure)
    }
    requests[[j]] <- result$request
    if (!is.null(result$diagnostic)) diagnostics[[spec$request_id]] <- result$diagnostic
  }
  # Pair eligibility is defined by real root IDs and eligible endpoints, never by
  # two matching numbers or a fabricated ID for an unavailable root.
  for (family in c("JLN", "PGMM")) for (target in targets) {
    routes <- paste0(family, c("_WALD_MODEL", "_WALD_ROBUST"))
    hit <- which(vapply(requests, function(r) r$method_route %in% routes && identical(r$target, target), logical(1L)))
    if (length(hit) == 2L) {
      a <- requests[[hit[1L]]]; b <- requests[[hit[2L]]]
      root_a <- a$source_root_by_endpoint$estimate; root_b <- b$source_root_by_endpoint$estimate
      eligible <- a$estimate_eligible && b$estimate_eligible && !is.null(root_a) && identical(root_a, root_b)
      if (eligible && !identical(a$numeric_payload$estimate, b$numeric_payload$estimate)) {
        for (k in hit) {
          requests[[k]] <- v3fx_mask(requests[[k]], "SCHEMA_INVALID", "same_root_pair", "same_root_estimate_disagrees")
        }
        eligible <- FALSE
      }
      for (k in hit) requests[[k]]$same_root_pair_eligible <- eligible && a$tail_available && b$tail_available
    }
  }
  fit_summary <- v3fx_get(context, "fit_metadata", list())
  fit_summary$fit_group <- fit_group
  fit_summary$native_call_inventory <- v3fx_get(context, "native_call_inventory", list())
  fit_summary$request_count <- length(requests)
  fit_summary$terminal_states <- lapply(requests, `[[`, "terminal_state")
  fit_summary$raw_fit_retained_by_extractor <- FALSE
  fit_summary$invented_identities <- FALSE
  v3fx_normalize(list(requests = requests, diagnostics = diagnostics,
    panels = if (is.list(fit) && is.list(fit$panel)) fit$panel else list(), fit_summary = fit_summary))
}
v3fx_request_fields <- function() c("request_id", "dataset_id", "fit_id", "method_route", "target",
  "coefficient_scale_id", "inferential_unit", "reference_id", "target_state", "label_policy",
  "first_failure", "first_failure_stage", "terminal_state", "requested", "attempted", "optimizer_accepted",
  "root_certified", "estimate_eligible", "model_covariance_eligible", "robust_covariance_eligible",
  "statistic_available", "reference_eligible", "tail_available", "interval_available", "public_available",
  "diagnostic_only", "target_identity_supported", "same_root_pair_eligible", "numeric_payload", "endpoint_states",
  "source_root_by_endpoint", "reference_native_parameters", "constraint_map")
v3fx_normalize <- function(result) {
  fields <- v3fx_request_fields()
  result$fit_summary$request_details <- list()
  for (id in names(result$requests)) {
    r <- result$requests[[id]]
    v3fx_assert(all(fields %in% names(r)), "request_registry_key_missing_after_extraction")
    result$fit_summary$request_details[id] <- list(r[setdiff(names(r), fields)])
    result$requests[id] <- list(r[fields])
  }
  result$fit_summary$diagnostic_details <- result$diagnostics
  flat <- list()
  for (id in names(result$diagnostics)) {
    d <- result$diagnostics[[id]]
    # HL native status remains in diagnostic_details, not a fabricated Pace row.
    if (is.null(d$raw)) next
    r <- list(request_id = d$request_id, stage_id = d$stage_id)
    raw_names <- c("wP", "wU_score", "wU_pace", "qP", "multiplier", "adjusted_statistic")
    for (name in raw_names) {
      r[name] <- list(d$raw[[name]]$state$raw_value)
      state_name <- if (identical(name, "adjusted_statistic")) "adjusted_state" else paste0(name, "_state")
      r[state_name] <- list(d$raw[[name]]$state$raw_token)
    }
    for (name in c("qP", "wU_score", "wU_pace")) r[paste0(name, "_raw_token")] <- list(d$raw[[name]]$state$raw_token)
    for (name in names(d$independent_gates)) r[name] <- list(d$independent_gates[[name]])
    flat[id] <- list(r)
  }
  result$diagnostics <- flat
  result
}

sc_routes <- function(workflow, diagnostics=FALSE) {
  routes <- switch(workflow,
    JLN_PRIMARY=c("JLN_WALD_MODEL","JLN_WALD_ROBUST"),
    PGMM=c("PGMM_WALD_MODEL","PGMM_WALD_ROBUST"),
    CORRECTED_HL="HL_WALD_ROBUST", NEBULA_LN="NEBULA_LN_MODEL_WALD",
    NEBULA_HL="NEBULA_HL_MODEL_WALD", EDGER_QL="EDGER_NATIVE_ROBUST_QL_F",
    DEVIL="DEVIL_NATIVE_MAXP", stop("Unregistered workflow"))
  if (diagnostics) routes <- c(routes,switch(workflow,
    JLN_PRIMARY=c("JLN_SCORE_DIAGNOSTIC","JLN_PACE_DIAGNOSTIC"),
    CORRECTED_HL="HL_FULL_CHI_SCORE",stop("Unallocated diagnostic route")))
  routes
}
sc_requests <- function(input_id, workflow, targets, diagnostics=FALSE) {
  routes <- sc_routes(workflow,diagnostics)
  out <- list()
  for (target in targets) for (route in routes) {
    template <- if (grepl("WALD",route)) "WALD_NUMERIC_6" else if (grepl("PACE",route)) "PACE_6" else
      if (grepl("SCORE",route)) "SCORE_2" else if (grepl("EDGER",route)) "EDGER_NATIVE_5" else "DEVIL_NATIVE_4"
    fit_id <- paste(input_id,workflow,sep="::")
    reference <- if (grepl("WALD|SCORE",route)) "NATIVE_CHISQ_1" else if (grepl("PACE",route))
      "DIAGNOSTIC_CHISQ_1_UNCALIBRATED" else if (grepl("EDGER",route)) "NATIVE_EDGE_R_QL_F" else "NATIVE_MAX_TWO_T_TAILS"
    out[[length(out)+1L]] <- list(request_id=paste(fit_id,target,route,sep="::"),dataset_id=input_id,
      fit_id=fit_id,method_route=route,target=target,reference_id=reference,
      label_policy="NAMED_GENERATIVE_COORDINATE_NOT_PROVEN_PSEUDO_TARGET",
      target_state="GENERATIVE_COORDINATE_PSEUDOTARGET_UNRESOLVED",
      coefficient_scale_id="NATURAL_LOG_PER_RAW_PREDICTOR_UNIT",inferential_unit="DONOR",
      reference_eligible=TRUE,target_identity_supported=FALSE,template_id=template)
  }
  out
}
sc_extract <- function(envelope,data,workflow,targets,diagnostics=FALSE,focal_gene="G001_TARGET") {
  input_id <- data$provenance$input_id
  stopifnot(is.character(input_id),length(input_id)==1L,nzchar(input_id))
  requests <- sc_requests(input_id,workflow,targets,diagnostics)
  native <- envelope[["native",exact=TRUE]]
  context <- list(schema_id="v3f_native_objects_v1",requests=requests,
    focal_gene=focal_gene,design_columns=colnames(data$pred),failure=envelope$failure,
    root_ids=list(primary=if (!is.null(native)) paste(input_id,workflow,"native_primary",sep="::") else NULL),
    stage_ids=setNames(lapply(targets,function(x)paste(input_id,workflow,x,"diagnostic",sep="::")),targets),
    fit_metadata=list(call_spec=envelope$call_spec,public_stage_inventory=envelope$public_stage_inventory))
  for (target in targets) context$root_ids[target] <- list(if (diagnostics && !is.null(native))
    paste(input_id,workflow,target,"native_constrained",sep="::") else NULL)
  if (workflow=="DEVIL" && !is.null(native$tests)) {
    pieces <- lapply(targets,function(target) {
      context$requests <- Filter(function(x)identical(x$target,target),requests)
      one <- native; one$test <- native$tests[[target]]$test; one$contrast <- native$tests[[target]]$contrast
      v3f_extract_result(one,data$call_case,workflow,target,context)
    })
    result <- pieces[[1L]]
    result$requests <- do.call(c,lapply(pieces,`[[`,"requests"))
    result$fit_summary$request_details <- do.call(c,lapply(pieces,function(x)x$fit_summary$request_details))
    result$fit_summary$request_count <- length(result$requests)
    result$fit_summary$terminal_states <- lapply(result$requests,`[[`,"terminal_state")
  } else result <- v3f_extract_result(native,data$call_case,workflow,targets,context)
  # Mandatory route and per-test certificates survive; optional full native fit does not.
  result$binding <- list(schema="scrope.canonical.compact_result.v1",input_id=input_id,
    workflow=workflow,targets=targets,diagnostics=diagnostics,call_spec=envelope$call_spec,
    package_binding=sc_package_bindings()[[envelope$call_spec$package]],
    input_provenance=data$provenance[setdiff(names(data$provenance),
      c("role_states","rng_verification","roles_used","roles_reserved_not_used"))],truth=data$truth)
  result$mandatory_public <- if (envelope$call_spec$package=="scRoPE" && !is.null(native))
    native[intersect(c("summary","overdispersion","convergence","algorithm","availability","provenance","hl_adj_details"),names(native))] else NULL
  result
}
