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
