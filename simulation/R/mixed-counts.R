scrope_panel <- function(beta_x = 0, beta_z = 0, include_support = TRUE) {
  means <- c(1, rep(c(.25, .5, 1, 2, 4), each = 14L),
    rep(c(.02, .05, .1, .2, 8), each = 5L), rep(0, 4L))
  ans <- data.frame(gene_order = seq_len(100L),
    gene_id = c("G001_TARGET", sprintf("G%03d_SUPPORT", 2:100)),
    gene_role = c("target", rep("support", 95L), rep("structural_zero", 3L),
      "zero_placeholder"), baseline_mean_multiplier = means,
    beta_x = c(beta_x, rep(0, 99L)), beta_z = c(beta_z, rep(0, 99L)),
    stringsAsFactors = FALSE)
  ans[seq_len(if (include_support) 100L else 1L), , drop = FALSE]
}

scrope_moments <- function(x, z, beta_x = 0, beta_z = 0, lambda_log = 0,
    v_match = 1, phi = 1, tau_d2 = 0, tau_c2 = 0, multiplier = 1) {
  mu <- multiplier * exp(lambda_log + v_match / 2 + beta_x * x + beta_z * z)
  donor_cv2 <- expm1(v_match + tau_d2)
  list(mean = mu, variance = mu + mu^2 *
    (exp(v_match + tau_d2) * (1 + phi) * exp(tau_c2) - 1),
    same_donor_covariance_coefficient = donor_cv2,
    donor_mean = exp(v_match / 2), donor_variance = exp(v_match) * expm1(v_match),
    cell_multiplier_variance = (1 + phi) * exp(tau_c2) - 1,
    added_product_cv = sqrt(expm1(tau_d2 + tau_c2)))
}

scrope_validate_case <- function(case) {
  if (is.list(case) && is.character(case$case_id) && grepl("^EXT26_", case$case_id))
    return(sc_extension_validate_case(case))
  required <- c("case_id", "family", "mechanism", "N", "C_mean", "lambda_log", "v_match",
    "phi", "tau_d2", "tau_c2", "beta_x", "beta_z", "gene_panel_rows")
  scrope_assert(is.list(case) && all(required %in% names(case)) &&
    all(vapply(case[required], length, 0L) == 1L), "one complete case record required")
  scrope_assert(case$family %in% c("GAMMA", "LOGNORMAL") &&
    case$mechanism %in% c("REF", "DONOR", "CELL", "BOTH") &&
    (case$family == "GAMMA" || case$mechanism == "REF"), "unsupported scenario")
  numeric_fields <- required[!required %in% c("case_id", "family", "mechanism")]
  scrope_assert(all(is.finite(unlist(case[numeric_fields]))) && case$N >= 2 &&
    case$N == floor(case$N) && case$C_mean > 0 && case$v_match > 0 && case$phi > 0 &&
    case$gene_panel_rows %in% c(1,100), "invalid case dimensions/parameters")
  scrope_assert(isTRUE(all.equal(as.double(case$tau_d2), if (case$mechanism %in%
    c("DONOR", "BOTH")) log(1.25) else 0, tolerance = 1e-14)) &&
    isTRUE(all.equal(as.double(case$tau_c2), if (case$mechanism %in%
    c("CELL", "BOTH")) log(1.25) else 0, tolerance = 1e-14)), "invalid centered mechanism")
  invisible(TRUE)
}

scrope_generate_input <- function(case, role_states, scope = "REGISTERED",
    max_panel_entries = 12000000L,
    keep_trace = FALSE) {
  scrope_validate_case(case)
  scrope_validate_roles(role_states)
  input_id <- attr(role_states, "input_id")
  scrope_assert(length(max_panel_entries) == 1L && is.finite(max_panel_entries) &&
    max_panel_entries >= 1 && max_panel_entries <= 12000000L,
    "invalid panel cap")
  genes <- scrope_panel(case$beta_x, case$beta_z, case$gene_panel_rows == 100L)
  used_roles <- character()
  draw <- function(role, callback) {
    scrope_assert(role %in% names(role_states) && !role %in% used_roles,
      "unregistered or repeated role draw")
    used_roles <<- c(used_roles, role)
    scrope_with_rng(callback, state = role_states[[role]])
  }
  sizes <- as.integer(draw("layout", function() pmax(1, stats::rpois(case$N, case$C_mean))))
  n <- sum(as.double(sizes))
  scrope_assert(all(is.finite(sizes)) && all(sizes >= 1) &&
    n * nrow(genes) <= max_panel_entries && n <= .Machine$integer.max,
    "realized panel exceeds cap; no redraw")
  n <- as.integer(n)
  donor_index <- rep(seq_len(case$N), sizes)
  donor_ids <- paste0(input_id, "::", sprintf("D%03d", seq_len(case$N)))
  cell_ids <- paste0(input_id, "::", sprintf("C%07d", seq_len(n)))
  z <- draw("donor_predictor", function() stats::rbinom(case$N, 1L, .5))
  x <- draw("cell_predictor", function() stats::rnorm(n))
  pred <- cbind("(Intercept)" = 1, x = x, z = z[donor_index])
  storage.mode(pred) <- "double"
  rownames(pred) <- cell_ids
  offset <- setNames(rep(1, n), cell_ids)
  id <- setNames(donor_ids[donor_index], cell_ids)
  scrope_assert(qr(pred)$rank == ncol(pred), "rank-deficient design; no redraw")
  count <- matrix(0, nrow(genes), n, dimnames = list(genes$gene_id, cell_ids))
  trace <- NULL
  for (g in seq_len(min(96L, nrow(genes)))) {
    prefix <- sprintf("G%03d.", g)
    # These baseline parameterizations and draw order intentionally match source.
    donor <- draw(paste0(prefix, "donor"), function() {
      if (case$family == "LOGNORMAL") return(exp(stats::rnorm(case$N, sd = sqrt(case$v_match))))
      stats::rgamma(case$N, shape = 1 / expm1(case$v_match),
        rate = 1 / (exp(case$v_match / 2) * expm1(case$v_match)))
    })
    cell <- draw(paste0(prefix, "cell"), function()
      stats::rgamma(n, shape = 1 / case$phi, rate = 1 / case$phi))
    donor_hidden <- if (case$tau_d2 == 0) rep(1, case$N) else
      draw(paste0(prefix, "hidden_donor"), function()
        exp(stats::rnorm(case$N, sd = sqrt(case$tau_d2)) - if (identical(case$centering, "UNCENTERED")) 0 else case$tau_d2 / 2))
    cell_hidden <- if (case$tau_c2 == 0) rep(1, n) else
      draw(paste0(prefix, "hidden_cell"), function()
        exp(stats::rnorm(n, sd = sqrt(case$tau_c2)) - if (identical(case$centering, "UNCENTERED")) 0 else case$tau_c2 / 2))
    linear_predictor <- genes$beta_x[g] * x + genes$beta_z[g] * z[donor_index]
    pre_latent <- exp(case$lambda_log) * genes$baseline_mean_multiplier[g] * offset * exp(linear_predictor)
    mu <- pre_latent * donor[donor_index] * cell * donor_hidden[donor_index] * cell_hidden
    scrope_assert(all(is.finite(mu)) && all(mu >= 0), "invalid intensity; no redraw")
    y <- draw(paste0(prefix, "outcome"), function() stats::rpois(n, lambda = mu))
    scrope_assert(all(is.finite(y)) && all(y >= 0) && all(y <= 2^53) &&
      all(y == floor(y)), "count overflow; no redraw")
    count[g, ] <- as.double(y)
    if (g == 1L && keep_trace) trace <- list(donor = donor, cell = cell,
      hidden_donor = donor_hidden, hidden_cell = cell_hidden,
      pre_latent = pre_latent, conditional_mean = mu)
  }
  donor_counts <- t(rowsum(t(count), group = factor(id, levels = donor_ids), reorder = FALSE))
  scrope_assert(all(is.finite(donor_counts)) && all(donor_counts <= 2^53) &&
    all(donor_counts == floor(donor_counts)), "donor sum exceeds exact float64 integer bound; no redraw")
  # A true 2^53+1 sum could round to 2^53. Recheck boundary sums by exact
  # nonnegative integer subtraction before accepting the representability bound.
  at_bound <- which(donor_counts == 2^53, arr.ind = TRUE)
  if (nrow(at_bound)) for (j in seq_len(nrow(at_bound))) {
    remaining <- 2^53
    for (value in count[at_bound[j,1L], donor_index == at_bound[j,2L]]) {
      scrope_assert(value <= remaining, "donor sum exceeds exact float64 integer bound; no redraw")
      remaining <- remaining - value
    }
  }
  list(count = count, id = id, pred = pred, offset = offset,
    truth = c(x = case$beta_x, z = case$beta_z), case = case,
    call_case = list(plan_case_id = case$case_id,
      plan_block = if (case$beta_x == 0 && case$beta_z == 0) "B" else "C"),
    layout = list(donors = data.frame(donor_id = donor_ids,
      donor_index = seq_len(case$N), cell_count = sizes, z = z),
      cell_id = cell_ids, donor_index = donor_index, within_donor_index = sequence(sizes)),
    gene_metadata = genes, donor_counts = donor_counts, component_trace = trace,
    provenance = list(input_id = input_id, namespace = attr(role_states, "namespace"),
      formal_contribution = if (scope == "GENERIC_DEMO") 0L else 1L,
      scope = scope, role_states = role_states, roles_used = used_roles,
      roles_reserved_not_used = setdiff(names(role_states), used_roles),
      max_panel_entries = max_panel_entries,
      interpretation = "implementation_output_not_calibration_evidence"))
}
