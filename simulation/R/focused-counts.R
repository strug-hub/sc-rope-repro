# Count generator for the focused simulation designs.
# No scientific function is invoked by sourcing this file.
v3formal_generate_bound <- function(p, genes, role_states, max_panel_entries,
                                  source_record,
                                  include_support) {
  binding <- v3f_gen_validate_states(role_states)
  v3f_gen_assert(length(max_panel_entries) == 1L && is.finite(max_panel_entries) &&
                   max_panel_entries >= 1 && max_panel_entries <= 12000000 &&
                   max_panel_entries == floor(max_panel_entries), "invalid panel cap")
  used_roles <- character(0)
  draw <- function(role, callback) {
    v3f_gen_assert(role %in% binding$registry$role, "unregistered generator role")
    v3f_gen_assert(!role %in% used_roles, paste0("role drawn twice: ", role))
    used_roles <<- c(used_roles, role)
    v3f_gen_with_state(role_states[[role]], callback)
  }
  if (isTRUE(p$fixed_layout)) {
    sizes <- rep(p$C, p$N)
  } else if (p$original) {
    sizes <- draw("layout", function() pmax(1, stats::rpois(p$N, lambda = p$C)))
  } else if (p$family == "COMP_VARIABLE_SIZE") {
    sizes <- rep(c(40L, 160L, 400L, 1000L), c(24L, 24L, 28L, 24L))
  } else {
    sizes <- rep(400L, p$N)
  }
  n <- sum(as.double(sizes))
  v3f_gen_assert(length(sizes) == p$N && all(is.finite(sizes)) &&
                   all(sizes >= 1) && all(sizes == floor(sizes)) &&
                   is.finite(n) && n * nrow(genes) <= max_panel_entries &&
                   n <= .Machine$integer.max,
                 "realized panel exceeds cap or invalid layout; no redraw")
  sizes <- as.integer(sizes)
  n <- as.integer(n)
  donor_index <- rep(seq_len(p$N), sizes)
  donor_ids <- paste0(binding$input_id, "::", sprintf("D%03d", seq_len(p$N)))
  cell_ids <- paste0(binding$input_id, "::", sprintf("C%07d", seq_len(n)))
  x <- z <- raw_rank <- NULL
  c_gamma <- tau_z <- NULL
  if (p$original) {
    z <- draw("donor_predictor", function() stats::rbinom(p$N, size = 1L, prob = .5))
    x <- draw("cell_predictor", function() stats::rnorm(n, mean = 0, sd = 1))
    pred <- cbind("(Intercept)" = 1, x = x, z = z[donor_index])
    offset <- rep(1, n)
  } else if (p$family == "PGMM_MECHANISM") {
    raw_rank <- rep(-1 + 2 * (seq_len(p$C) - 1) / (p$C - 1), p$N)
    scale_population <- sqrt((p$C + 1) / (3 * (p$C - 1)))
    x <- raw_rank / scale_population
    pred <- cbind("(Intercept)" = 1, x = x)
    offset <- exp(1.5 * abs(raw_rank))
  } else if (p$family == "RANDOM_SLOPE") {
    x <- rep(rep(c(-.5, .5), each = p$C / 2L), p$N)
    pred <- cbind("(Intercept)" = 1, x = x)
    offset <- rep(1, n)
  } else {
    if (p$family == "LEVERAGE_HETERO") {
      z <- draw("donor_predictor", function() stats::runif(p$N, min = -1, max = 1))
      c_gamma <- v3f_gen_population_normalizer(p$gamma)
      tau_z <- .35 * exp(p$gamma * (z^2 - 1 / 3)) / c_gamma
    } else if (p$family == "COMP_VARIABLE_SIZE") {
      z <- unlist(lapply(c(24L, 24L, 28L, 24L), function(k)
        rep(c(-.5, .5), each = k / 2L)), use.names = FALSE)
    } else {
      z <- rep(c(-.5, .5), length.out = p$N)
    }
    pred <- cbind("(Intercept)" = 1, z = z[donor_index])
    offset <- rep(1, n)
  }
  storage.mode(pred) <- "double"
  rownames(pred) <- cell_ids
  names(offset) <- cell_ids
  id <- setNames(donor_ids[donor_index], cell_ids)
  v3f_gen_assert(all(is.finite(pred)) && all(is.finite(offset)) && all(offset > 0) &&
                   qr(pred)$rank == ncol(pred), "invalid/rank-deficient design; no redraw")
  counts <- matrix(0L, nrow = nrow(genes), ncol = n,
                   dimnames = list(as.character(genes$gene_id), cell_ids))
  focal_trace <- NULL
  summaries <- vector("list", nrow(genes))
  for (g in seq_len(nrow(genes))) {
    g_role <- sprintf("G%03d", g)
    multiplier <- genes$baseline_mean_multiplier[[g]]
    if (g >= 97L) {
      summaries[[g]] <- data.frame(gene_id = genes$gene_id[[g]],
        mean_pre_latent = 0, mean_conditional = 0, min_conditional = 0,
        max_conditional = 0, total_count = 0, donor_multiplier_mean = NA_real_,
        cell_multiplier_mean = NA_real_, interpretation = "literal_zero_no_draw",
        stringsAsFactors = FALSE)
      next
    }
    donor <- draw(paste0(g_role, ".donor"), function() {
      if (p$family == "LOGNORMAL_DONOR")
        return(exp(stats::rnorm(p$N, mean = 0, sd = sqrt(p$v))))
      if (p$family == "LEVERAGE_HETERO") {
        variance_log <- log1p(tau_z)
        return(exp(-.5 * variance_log + sqrt(variance_log) * stats::rnorm(p$N)))
      }
      if (p$family == "LIMIT_TARGET_CHANGE")
        return(exp(stats::rnorm(p$N, mean = 0,
                                sd = sqrt(ifelse(z < 0, .1, .9)))))
      if (p$original)
        return(stats::rgamma(p$N, shape = 1 / expm1(p$v),
                             rate = 1 / (exp(p$v / 2) * expm1(p$v))))
      stats::rgamma(p$N, shape = 1 / p$donor_variance,
                     rate = 1 / p$donor_variance)
    })
    cell <- draw(paste0(g_role, ".cell"), function()
      stats::rgamma(n, shape = 1 / p$phi, rate = 1 / p$phi))
    linear_predictor <- rep(0, n)
    if (!is.null(x)) linear_predictor <- linear_predictor + genes$beta_x[[g]] * x
    if (!is.null(z)) linear_predictor <- linear_predictor + genes$beta_z[[g]] * z[donor_index]
    pre_latent <- p$baseline * multiplier * offset * exp(linear_predictor)
    mechanism <- list(kind = "none", multiplier = NULL)
    mu <- pre_latent * donor[donor_index] * cell
    if (p$family %in% c("LATENT_STRONG", "LATENT_DOSE")) {
      normals <- draw(paste0(g_role, ".mechanism"), function()
        stats::rnorm(p$N + n, mean = 0, sd = sqrt(p$latent_variance)))
      donor_latent <- normals[seq_len(p$N)]
      cell_latent <- normals[p$N + seq_len(n)]
      added <- exp(donor_latent[donor_index] + cell_latent)
      mu <- mu * added
      mechanism <- list(kind = "uncentered_donor_and_cell_normals",
                         donor_latent = donor_latent, cell_latent = cell_latent,
                         variance_each = p$latent_variance, multiplier = added)
    } else if (p$family == "RANDOM_SLOPE") {
      slope <- draw(paste0(g_role, ".mechanism"), function()
        stats::rnorm(p$N, mean = 0, sd = sqrt(p$tau_b2)))
      added <- exp(slope[donor_index] * x - .5 * p$tau_b2 * x^2)
      mu <- mu * added
      mechanism <- list(kind = "mean_one_random_slope", slope = slope,
                         variance = p$tau_b2, multiplier = added)
    }
    v3f_gen_assert(all(is.finite(mu)) && all(mu >= 0),
                   paste0("invalid conditional mean for ", g_role, "; no redraw"))
    outcome <- draw(paste0(g_role, ".outcome"), function() stats::rpois(n, lambda = mu))
    v3f_gen_assert(all(is.finite(outcome)) && all(outcome >= 0) &&
                     all(outcome <= .Machine$integer.max) &&
                     all(outcome == floor(outcome)),
                   paste0("integer count overflow for ", g_role, "; no redraw"))
    counts[g, ] <- as.integer(outcome)
    summaries[[g]] <- data.frame(gene_id = genes$gene_id[[g]],
      mean_pre_latent = mean(pre_latent), mean_conditional = mean(mu),
      min_conditional = min(mu), max_conditional = max(mu),
      total_count = sum(as.double(outcome)), donor_multiplier_mean = mean(donor),
      cell_multiplier_mean = mean(cell), interpretation = "realized_summary_not_moment_proof",
      stringsAsFactors = FALSE)
    if (g == 1L) {
      focal_trace <- list(donor_multiplier = donor, cell_multiplier = cell,
                           pre_latent_mean = pre_latent, conditional_mean = mu,
                           mechanism = mechanism, raw_rank = raw_rank,
                           population_c_gamma = c_gamma, tau_z = tau_z)
      if (p$family == "PGMM_MECHANISM") {
        q <- 1 / (1 + p$phi * pre_latent)
        focal_trace$q_summary <- c(minimum = min(q), median = stats::median(q),
          maximum = max(q), fraction_kappa_mu_gt_1 = mean(p$phi * pre_latent > 1))
      }
    }
  }
  list(count = counts, id = id, pred = pred, offset = offset,
       call_case = if (is.null(p$resource_probe)) source_record else NULL,
       layout = list(donors = data.frame(donor_id = donor_ids,
                     donor_index = seq_len(p$N), cell_count = sizes,
                     z = if (is.null(z)) rep(NA_real_, p$N) else z,
                     stringsAsFactors = FALSE),
                     cell_id = cell_ids, donor_index = donor_index,
                     within_donor_index = sequence(sizes)),
       gene_metadata = genes, component_trace = focal_trace,
       component_summary = do.call(rbind, summaries),
       provenance = list(input_id = binding$input_id, namespace = binding$namespace,
         plan_case_id = if (is.null(p$resource_probe)) p$id else NA_character_,
         plan_block = if (is.null(p$resource_probe)) p$block else NA_character_,
         resource_probe_id = p$resource_probe,
         scope = "FORMAL_SIMULATION",
         source_record = source_record, rng_kind = binding$rng_kind,
         role_registry = binding$registry, role_states = role_states,
         roles_used = used_roles,
         roles_reserved_not_used = setdiff(binding$registry$role, used_roles),
         role_state_overlap_check = "duplicate_only_external_stream_proof_required",
         component_trace_retention = "focal_only_transient_support_summaries",
         max_panel_entries = max_panel_entries,
         formal_contribution = 1L,
         scientific_interpretation = "implementation_output_not_calibration_evidence"))
}
