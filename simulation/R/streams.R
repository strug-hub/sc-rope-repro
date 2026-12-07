scrope_assert <- function(ok, message) {
  if (!isTRUE(ok)) stop(paste0("SCROPE: ", message), call. = FALSE)
  invisible(TRUE)
}

scrope_rng_roles <- function() {
  roles <- c("layout", "donor_predictor", "cell_predictor")
  for (g in seq_len(96L)) roles <- c(roles, paste0(sprintf("G%03d", g), ".",
    c("donor", "cell", "mechanism", "outcome")))
  roles <- c(roles, "method_order", "method.JLN_PRIMARY", "method.NEBULA_LN",
    "method.PGMM", "method.DEVIL", "method.EDGER_QL", "method.CORRECTED_HL",
    "method.NEBULA_HL", "stage.JLN_CONSTRAINED.x", "stage.JLN_CONSTRAINED.z",
    "stage.HL_FULL_CHI_CONSTRAINED.x", "stage.HL_FULL_CHI_CONSTRAINED.z")
  for (g in seq_len(96L)) roles <- c(roles, paste0(sprintf("G%03d", g), ".",
    c("hidden_donor", "hidden_cell")))
  data.frame(role_rank = seq_along(roles), role = roles,
    new_v1_role = seq_along(roles) > 399L, reserved_even_if_unused = TRUE,
    stringsAsFactors = FALSE)
}

scrope_state_key <- function(state) {
  scrope_assert(is.integer(state) && length(state) == 7L && !anyNA(state) &&
    state[1L] == 10407L, "complete seven-integer L'Ecuyer-CMRG state required")
  unsigned <- as.double(state[-1L])
  unsigned[unsigned < 0] <- unsigned[unsigned < 0] + 4294967296
  scrope_assert(all(unsigned[1:3] < 4294967087) &&
    all(unsigned[4:6] < 4294944443) && any(unsigned[1:3] != 0) &&
    any(unsigned[4:6] != 0), "invalid CMRG component state")
  paste(state, collapse = ",")
}

scrope_with_rng <- function(callback, state = NULL, seed = NULL) {
  scrope_assert(is.function(callback) && (is.null(state) || is.null(seed)),
    "supply callback and at most one of state and seed")
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  if (!is.null(state)) {
    scrope_state_key(state)
    assign(".Random.seed", state, envir = .GlobalEnv)
  }
  if (!is.null(seed)) set.seed(seed)
  callback()
}

scrope_expand_roles <- function(input_state, input_id, namespace) {
  scrope_state_key(input_state)
  roles <- scrope_rng_roles()$role
  ans <- setNames(vector("list", length(roles)), roles)
  state <- input_state
  for (i in seq_along(roles)) {
    state <- parallel::nextRNGSubStream(state)
    ans[[i]] <- state
  }
  attr(ans, "input_state") <- input_state
  attr(ans, "input_id") <- input_id
  attr(ans, "namespace") <- namespace
  attr(ans, "rng_kind") <- c("L'Ecuyer-CMRG", "Inversion", "Rejection")
  ans
}

scrope_validate_roles <- function(role_states) {
  scrope_assert(is.list(role_states) && identical(names(role_states),
    scrope_rng_roles()$role), "all 591 role names/order required")
  scrope_assert(identical(attr(role_states, "rng_kind"),
    c("L'Ecuyer-CMRG", "Inversion", "Rejection")), "RNG kind binding differs")
  keys <- vapply(role_states, scrope_state_key, "")
  scrope_assert(!anyDuplicated(keys), "duplicate role starting states")
  input_state <- attr(role_states, "input_state")
  scrope_state_key(input_state)
  expected <- scrope_expand_roles(input_state, attr(role_states, "input_id"),
    attr(role_states, "namespace"))
  scrope_assert(identical(role_states, expected),
    "roles must be exact successive substreams from bound input start")
  invisible(keys)
}
