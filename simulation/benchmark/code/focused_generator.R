# Function definitions only. Sourcing does not authorize or perform generation.

v3f_gen_assert <- function(ok, message) {
  if (!isTRUE(ok)) stop(paste0("V3F_GENERATOR: ", message), call. = FALSE)
  invisible(TRUE)
}

v3f_gen_scalar <- function(case, field, numeric = FALSE) {
  value <- case[[field]]
  v3f_gen_assert(length(value) == 1L && !is.na(value),
                 paste0("missing scalar field ", field))
  if (numeric) {
    value <- suppressWarnings(as.double(as.character(value)))
    v3f_gen_assert(is.finite(value), paste0("nonfinite field ", field))
  } else {
    value <- as.character(value)
    v3f_gen_assert(nzchar(value), paste0("empty field ", field))
  }
  value
}

v3f_generator_role_registry <- function() {
  roles <- c("layout", "donor_predictor", "cell_predictor")
  for (g in seq_len(96L)) {
    roles <- c(roles, paste0(sprintf("G%03d", g), ".",
                             c("donor", "cell", "mechanism", "outcome")))
  }
  data.frame(role_rank = seq_along(roles), role = roles,
             stringsAsFactors = FALSE)
}

v3f_gen_validate_states <- function(role_states) {
  registry <- v3f_generator_role_registry()
  kind <- c("L'Ecuyer-CMRG", "Inversion", "Rejection")
  v3f_gen_assert(is.list(role_states) && !is.null(names(role_states)) &&
                   !anyDuplicated(names(role_states)),
                 "role_states must be a uniquely named list")
  v3f_gen_assert(identical(attr(role_states, "rng_kind"), kind) &&
                   identical(RNGkind(), kind),
                 "caller must explicitly bind the registered RNG kind")
  v3f_gen_assert(length(role_states) >= nrow(registry) &&
                   identical(names(role_states)[seq_len(nrow(registry))],
                             registry$role),
                 "flat role registry absent or reordered")
  for (label in names(role_states)) {
    state <- role_states[[label]]
    v3f_gen_assert(is.integer(state) && length(state) == 7L &&
                     !anyNA(state) && state[[1L]] == 10407L,
                   paste0("invalid seven-integer RNG state: ", label))
    unsigned <- as.double(state[-1L])
    unsigned[unsigned < 0] <- unsigned[unsigned < 0] + 4294967296
    v3f_gen_assert(all(unsigned[1:3] < 4294967087) &&
                     all(unsigned[4:6] < 4294944443) &&
                     any(unsigned[1:3] != 0) && any(unsigned[4:6] != 0),
                   paste0("invalid CMRG component state: ", label))
  }
  state_text <- vapply(role_states, paste, collapse = ",", FUN.VALUE = "")
  v3f_gen_assert(!anyDuplicated(state_text), "duplicate role states")
  input_id <- attr(role_states, "input_id")
  namespace <- attr(role_states, "namespace")
  v3f_gen_assert(is.character(input_id) && length(input_id) == 1L &&
                   !is.na(input_id) && nzchar(input_id) &&
                   is.character(namespace) && length(namespace) == 1L &&
                   !is.na(namespace) && nzchar(namespace),
                 "externally bound input_id and namespace are required")
  v3f_gen_assert(!grepl("UNASSIGNED|\\{|\\}", input_id) &&
                   !grepl("UNASSIGNED|\\{|\\}", namespace),
                 "placeholder input identity is forbidden")
  list(registry = registry, rng_kind = kind, input_id = input_id,
       namespace = namespace)
}

v3f_gen_with_state <- function(state, callback) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv,
                                inherits = FALSE)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  installed_state <- integer(7L)
  installed_state[] <- state
  assign(".Random.seed", installed_state, envir = .GlobalEnv)
  callback()
}

v3f_gen_case_parameters <- function(case) {
  v3f_gen_assert(is.list(case) || is.data.frame(case), "case must be one named row")
  if (is.data.frame(case)) v3f_gen_assert(nrow(case) == 1L, "case needs one row")
  id <- v3f_gen_scalar(case, "plan_case_id")
  v3f_gen_assert(grepl("^FOCUSED_[0-9]{3}$", id) &&
                   as.integer(sub("FOCUSED_", "", id)) %in% seq_len(108L),
                 "not a focused scientific case identifier")
  p <- list(id = id, block = v3f_gen_scalar(case, "plan_block"),
            family = v3f_gen_scalar(case, "dgp_family"),
            N = v3f_gen_scalar(case, "n_donors", TRUE),
            C = v3f_gen_scalar(case, "cells_per_donor_mean", TRUE),
            beta_z = v3f_gen_scalar(case, "coefficient_beta_z", TRUE),
            beta_x = v3f_gen_scalar(case, "coefficient_beta_x", TRUE),
            fc = v3f_gen_scalar(case, "effect_fc_proposed", TRUE))
  v3f_gen_assert(p$N %in% c(30, 50, 100, 200) && p$C %in% c(40, 400),
                 "unregistered donor/cell dimensions")
  p$N <- as.integer(p$N)
  p$C <- as.integer(p$C)
  original <- c("BASE_GAMMA_GAMMA", "LATENT_STRONG", "LOGNORMAL_DONOR",
                "LATENT_DOSE")
  p$original <- p$family %in% original
  nonzero <- c(p$beta_z, p$beta_x)[c(p$beta_z, p$beta_x) != 0]
  v3f_gen_assert(length(nonzero) <= 1L && p$fc >= 1 &&
                   (length(nonzero) == 0L && p$fc == 1 ||
                    length(nonzero) == 1L && abs(exp(nonzero) - p$fc) <= 1e-12),
                 "coefficient and fold-change fields disagree")
  if (p$original) {
    v3f_gen_assert(p$block %in% c("A", "B", "C") &&
                     v3f_gen_scalar(case, "cell_count_pattern") ==
                       paste0("poisson_mean_", p$C, "_truncated_at_1") &&
                     v3f_gen_scalar(case, "predictor_design") ==
                       "z_bernoulli_0p5_and_x_standard_normal" &&
                     v3f_gen_scalar(case, "offset_pattern") == "unit",
                   "original-family design contract mismatch")
    p$lambda <- v3f_gen_scalar(case, "lambda", TRUE)
    p$v <- v3f_gen_scalar(case, "v_match", TRUE)
    p$phi <- v3f_gen_scalar(case, "phi", TRUE)
    v3f_gen_assert(p$lambda == 0 && p$v %in% c(.01, .1, 1) &&
                     p$phi %in% c(.01, .1, 1, 10),
                   "unregistered original-family parameters")
    p$baseline <- exp(p$lambda)
    p$latent_variance <- if (p$family %in% c("LATENT_STRONG", "LATENT_DOSE"))
      v3f_gen_scalar(case, "latent_variance", TRUE) else 0
    if (p$family == "LATENT_STRONG")
      v3f_gen_assert(p$latent_variance == 2, "strong latent variance must be two")
    if (p$family == "LATENT_DOSE")
      v3f_gen_assert(p$block == "A" && p$v == .1 && p$phi == .1 &&
                       p$latent_variance %in% c(.5, 1), "latent-dose parameters differ")
    if (p$block != "C")
      v3f_gen_assert(p$beta_z == 0 && p$beta_x == 0, "A/B must remain null")
    if (p$block == "C")
      v3f_gen_assert(length(nonzero) == 1L &&
                       (p$beta_z != 0 && p$fc %in% c(1.2, 1.5) ||
                        p$beta_x != 0 && p$fc %in% c(1.02, 1.05)),
                     "unregistered C effect")
  } else {
    v3f_gen_assert(p$C == 400L &&
                     v3f_gen_scalar(case, "baseline_mean", TRUE) == .5,
                   "composed design requires C400 and baseline 0.5")
    p$baseline <- .5
    if (p$family %in% c("COMP_BALANCED", "COMP_VARIABLE_SIZE",
                        "COMP_NEAR_DONOR_BOUNDARY")) {
      v3f_gen_assert(p$block == "D" && p$N == 100L && p$beta_x == 0 &&
                       p$fc %in% c(1, 1.2, 1.5), "D case differs")
      p$donor_variance <- v3f_gen_scalar(case, "donor_dispersion", TRUE)
      p$phi <- v3f_gen_scalar(case, "phi", TRUE)
      expected_d <- if (p$family == "COMP_NEAR_DONOR_BOUNDARY") .05 else 1
      v3f_gen_assert(p$donor_variance == expected_d && p$phi == .25,
                     "D variance contract differs")
      expected_pattern <- if (p$family == "COMP_VARIABLE_SIZE")
        "40x24_160x24_400x28_1000x24" else "constant_400"
      v3f_gen_assert(v3f_gen_scalar(case, "cell_count_pattern") == expected_pattern,
                     "D layout pattern differs")
      if (p$family == "COMP_BALANCED")
        v3f_gen_assert(p$fc == 1, "balanced D is null-only")
    } else if (p$family == "PGMM_MECHANISM") {
      v3f_gen_assert(p$block == "E" && p$N %in% c(100L, 200L) &&
                       p$beta_z == 0 && p$fc %in% c(1, 1.02, 1.05), "E case differs")
      p$donor_variance <- v3f_gen_scalar(case, "donor_dispersion", TRUE)
      p$phi <- v3f_gen_scalar(case, "kappa", TRUE)
      v3f_gen_assert(p$donor_variance == .35 && p$phi %in% c(.05, 1) &&
                       (p$N == 100L || p$phi == 1 && p$fc == 1), "E parameters differ")
    } else if (p$family %in% c("RANDOM_SLOPE", "LEVERAGE_HETERO")) {
      v3f_gen_assert(p$N %in% c(100L, 200L) && p$fc == 1 &&
                       p$beta_x == 0 && p$beta_z == 0, "F/G are null-only")
      p$phi <- v3f_gen_scalar(case, "phi", TRUE)
      v3f_gen_assert(p$phi == .25, "F/G cell gamma variance differs")
      if (p$family == "RANDOM_SLOPE") {
        p$tau_b2 <- v3f_gen_scalar(case, "tau_b2", TRUE)
        p$donor_variance <- v3f_gen_scalar(case, "donor_dispersion", TRUE)
        v3f_gen_assert(p$block == "F" && p$donor_variance == .35 &&
                         p$tau_b2 %in% c(0, 1) &&
                         (p$N == 100L || p$tau_b2 == 1), "F parameters differ")
      } else {
        p$gamma <- v3f_gen_scalar(case, "gamma", TRUE)
        v3f_gen_assert(p$block == "G" && p$gamma %in% c(0, 2) &&
                         (p$N == 100L || p$gamma == 2), "G parameters differ")
      }
    } else if (p$family == "LIMIT_TARGET_CHANGE") {
      p$phi <- v3f_gen_scalar(case, "phi", TRUE)
      v3f_gen_assert(p$block == "I" && p$N == 100L && p$phi == .25 &&
                       p$fc == 1 && p$beta_x == 0 && p$beta_z == 0,
                     "I anchor-only design differs")
    } else {
      v3f_gen_assert(FALSE, paste0("unsupported family ", p$family))
    }
  }
  p
}

v3f_gen_bind_case <- function(case, authenticated_case_registry) {
  registry <- authenticated_case_registry
  v3f_gen_assert(is.data.frame(registry) && nrow(registry) == 108L &&
                   "plan_case_id" %in% names(registry) &&
                   !anyDuplicated(names(registry)) &&
                   all(vapply(registry, is.character, logical(1))) &&
                   !anyNA(registry) &&
                   !anyDuplicated(registry$plan_case_id) &&
                   setequal(registry$plan_case_id, sprintf("FOCUSED_%03d", seq_len(108L))),
                 "complete externally authenticated character case registry is required")
  v3f_gen_assert((is.list(case) || is.data.frame(case)) &&
                   identical(names(case), names(registry)),
                 "case must retain the complete authenticated row schema and order")
  if (is.data.frame(case)) v3f_gen_assert(nrow(case) == 1L, "case needs exactly one row")
  id <- v3f_gen_scalar(case, "plan_case_id")
  index <- match(id, registry$plan_case_id)
  v3f_gen_assert(!is.na(index), "case ID absent from authenticated registry")
  for (field in names(registry)) {
    v3f_gen_assert(identical(case[[field]], registry[[field]][index]),
                   paste0("case differs from authenticated registry field ", field))
  }
  invisible(TRUE)
}

v3f_gen_panel_definition <- function(panel_definition, include_support, p) {
  required <- c("gene_order", "gene_id", "gene_role", "baseline_mean_multiplier")
  v3f_gen_assert(is.data.frame(panel_definition) && nrow(panel_definition) == 100L &&
                   all(required %in% names(panel_definition)),
                 "complete authenticated 100-row panel definition is required")
  v3f_gen_assert(identical(as.integer(panel_definition$gene_order), seq_len(100L)) &&
                   identical(as.character(panel_definition$gene_id),
                             c("G001_TARGET", sprintf("G%03d_SUPPORT", 2:100))),
                 "gene identities/order differ")
  expected_roles <- c("target", rep("support", 95L), rep("structural_zero", 3L),
                      "zero_placeholder")
  expected_means <- c(1, rep(c(.25, .5, 1, 2, 4), each = 14L),
                       rep(c(.02, .05, .1, .2, 8), each = 5L), rep(0, 4L))
  means <- suppressWarnings(as.double(as.character(panel_definition$baseline_mean_multiplier)))
  v3f_gen_assert(identical(as.character(panel_definition$gene_role), expected_roles) &&
                   identical(means, expected_means), "support roles/means differ")
  if (include_support) {
    allowed <- p$block %in% c("D", "G") ||
      p$block == "B" && p$N != 50L || p$block == "C" && p$beta_z != 0 ||
      identical(p$resource_probe, "R02")
    v3f_gen_assert(allowed, "support panel is not allocated to this scientific case")
  }
  answer <- panel_definition[seq_len(if (include_support) 100L else 1L), , drop = FALSE]
  answer$beta_x <- 0
  answer$beta_z <- 0
  answer$beta_x[[1L]] <- p$beta_x
  answer$beta_z[[1L]] <- p$beta_z
  answer$baseline_mean_multiplier <- means[seq_len(nrow(answer))]
  answer
}

v3f_gen_population_normalizer <- function(gamma) {
  if (gamma == 0) return(1)
  answer <- stats::integrate(function(z) exp(gamma * (z^2 - 1 / 3)),
                             lower = -1, upper = 1, rel.tol = 1e-13,
                             subdivisions = 1000L, stop.on.error = TRUE)$value / 2
  v3f_gen_assert(is.finite(answer) && answer > 0, "G population integral failed")
  answer
}

v3f_generate_case <- function(case, panel_definition, role_states,
                              include_support = FALSE,
                              max_panel_entries = 12000000L,
                              execution_gate = NULL,
                              authenticated_case_registry = NULL) {
  v3f_gen_assert(is.logical(include_support) && length(include_support) == 1L &&
                   !is.na(include_support), "include_support must be one logical")
  v3f_gen_bind_case(case, authenticated_case_registry)
  p <- v3f_gen_case_parameters(case)
  genes <- v3f_gen_panel_definition(panel_definition, include_support, p)
  v3f_gen_generate_bound(p, genes, role_states, max_panel_entries,
                         source_record = case, execution_gate = execution_gate,
                         action = "generate_case", include_support = include_support)
}

v3f_generate_resource_probe <- function(probe_id, panel_definition, role_states,
                                       max_panel_entries = 12000000L,
                                       execution_gate = NULL) {
  v3f_gen_assert(is.character(probe_id) && length(probe_id) == 1L &&
                   !is.na(probe_id) && probe_id %in% c("R01", "R02"),
                 "only separately registered R01/R02 resource probes are supported")
  v3f_gen_assert(identical(attr(role_states, "namespace"), "excluded_resource") &&
                   is.character(attr(role_states, "input_id")) &&
                   length(attr(role_states, "input_id")) == 1L &&
                   grepl(paste0("^V3FRESOURCE::.+::", probe_id, "$"),
                         attr(role_states, "input_id")),
                 "resource input needs its separate excluded namespace and probe identity")
  p <- list(id = probe_id, block = "RESOURCE", family = "BASE_GAMMA_GAMMA",
            N = if (probe_id == "R01") 100L else 200L, C = 400L,
            beta_z = 0, beta_x = 0, fc = 1, original = TRUE,
            lambda = 0, v = 1, phi = 1, baseline = 1,
            latent_variance = 0, fixed_layout = TRUE, resource_probe = probe_id)
  include_support <- probe_id == "R02"
  genes <- v3f_gen_panel_definition(panel_definition, include_support, p)
  if (probe_id == "R01") {
    genes <- data.frame(gene_order = seq_len(20L),
      gene_id = sprintf("G%03d_PROBE", seq_len(20L)),
      gene_role = rep("independent_resource_gene", 20L),
      baseline_mean_multiplier = rep(1, 20L), beta_x = rep(0, 20L),
      beta_z = rep(0, 20L), stringsAsFactors = FALSE)
  }
  source_record <- list(probe_id = probe_id, N = p$N, C_fixed = p$C,
    panel_genes = nrow(genes), panel_kind = if (include_support)
      "focal95supports4zeros" else "independent_base_genes",
    pipelines = if (include_support) "EDGER_QL" else "JLN_PRIMARY|CORRECTED_HL",
    formal_contribution = 0L, scope = "EXCLUDED_RESOURCE")
  answer <- v3f_gen_generate_bound(p, genes, role_states, max_panel_entries,
    source_record = source_record, execution_gate = execution_gate,
    action = "generate_resource_probe", include_support = include_support)
  answer$call_case <- list(plan_block = "B", plan_case_id = NA_character_,
    resource_probe_id = probe_id, scope = "EXCLUDED_RESOURCE", diagnostics = FALSE)
  answer
}

v3f_gen_generate_bound <- function(p, genes, role_states, max_panel_entries,
                                  source_record, execution_gate, action,
                                  include_support) {
  v3f_gen_assert(is.function(execution_gate), "explicit execution gate is required")
  v3f_gen_assert(isTRUE(execution_gate(list(
    action = action, plan_case_id = if (is.null(p$resource_probe)) p$id else NULL,
    resource_probe_id = p$resource_probe,
    source_record = source_record,
    input_id = attr(role_states, "input_id"), namespace = attr(role_states, "namespace"),
    include_support = include_support))), "execution gate denied generation")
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
         scope = if (is.null(p$resource_probe)) "EXCLUDED_VALIDATION" else "EXCLUDED_RESOURCE",
         source_record = source_record, rng_kind = binding$rng_kind,
         role_registry = binding$registry, role_states = role_states,
         roles_used = used_roles,
         roles_reserved_not_used = setdiff(binding$registry$role, used_roles),
         role_state_overlap_check = "duplicate_only_external_stream_proof_required",
         component_trace_retention = "focal_only_transient_support_summaries",
         max_panel_entries = max_panel_entries,
         formal_contribution = 0L,
         scientific_interpretation = "implementation_output_not_calibration_evidence"))
}
