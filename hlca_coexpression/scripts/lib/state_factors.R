# Prespecified, outcome-blind continuous expression-state construction.
# No association fitting is performed by this helper.
build_state_factors <- function(counts, feature_map, block, excluded_symbols,
                                out_prefix = NULL) {
  stopifnot(inherits(counts, "dgCMatrix"),
            all(c("count_row_index", "count_row_id", "gene") %in% names(feature_map)),
            nrow(feature_map) == nrow(counts),
            identical(as.integer(feature_map$count_row_index), seq_len(nrow(counts))),
            !anyDuplicated(feature_map$count_row_id))
  if (!requireNamespace("irlba", quietly = TRUE)) stop("Existing irlba installation is required.")
  idx <- as.integer(block$cell_indices)
  donor <- as.character(block$donor_id)
  stopifnot(length(idx) == length(donor), length(idx) > 3L,
            !anyNA(donor), !anyDuplicated(idx),
            identical(as.character(colnames(counts)[idx]), as.character(block$cell_ids)))
  excluded_symbols <- unique(c("CFTR", excluded_symbols, "NHERF1", "NHERF2",
                               "SLC9A3R1", "SLC9A3R2"))
  excluded <- which(feature_map$gene %in% excluded_symbols)
  eligible <- setdiff(seq_len(nrow(counts)), excluded)
  # Remove all excluded features from the normalization denominator as well.
  # The original complete-matrix regression offset remains untouched.
  library_total <- as.numeric(block$offset)
  stopifnot(length(library_total) == length(idx), all(is.finite(library_total)))
  state_total <- library_total - as.numeric(Matrix::colSums(counts[excluded, idx, drop = FALSE]))
  if (any(!is.finite(state_total) | state_total <= 0)) {
    stop("State-normalization denominator is nonpositive/nonfinite; do not drop cells silently.")
  }
  donor_levels <- sort(unique(donor), method = "radix")
  donor_index <- match(donor, donor_levels)
  donor_size <- tabulate(donor_index, length(donor_levels))
  donor_indicator <- Matrix::sparseMatrix(i = seq_along(idx), j = donor_index,
                                         x = 1, dims = c(length(idx), length(donor_levels)))
  norm_chunk <- function(rows) {
    z <- counts[rows, idx, drop = FALSE] %*% Matrix::Diagonal(x = 1e4 / state_total)
    z@x <- log1p(z@x)
    z
  }
  chunks <- split(seq_along(eligible), ceiling(seq_along(eligible) / 256L))
  residual_ss <- numeric(length(eligible))
  detection_cells <- integer(length(eligible))
  for (ii in chunks) {
    z <- norm_chunk(eligible[ii])
    sums <- as.matrix(z %*% donor_indicator)
    z2 <- z
    z2@x <- z2@x^2
    total_ss <- as.numeric(Matrix::rowSums(z2))
    between_ss <- rowSums(sweep(sums^2, 2L, donor_size, "/"))
    ss <- total_ss - between_ss
    if (any(ss < -1e-10 * pmax(1, total_ss))) stop("Unstable donor-centered variance calculation.")
    residual_ss[ii] <- pmax(ss, 0)
    detection_cells[ii] <- as.integer(Matrix::rowSums(z != 0))
  }
  variance <- residual_ss / (length(idx) - 1L)
  feature_table <- feature_map[eligible, , drop = FALSE]
  feature_table$detected_cells <- detection_cells
  feature_table$donor_centered_variance <- variance
  feature_table$selected <- FALSE
  # No target values, model coefficients, p-values, or outcome-based tuning enter
  # selection. Ties have a deterministic stable-feature-ID ordering.
  order_idx <- order(-variance, as.character(feature_table$count_row_id), method = "radix")
  order_idx <- order_idx[is.finite(variance[order_idx]) & variance[order_idx] > 0]
  chosen <- head(order_idx, 2000L)
  if (!length(chosen)) stop("No positive-variance non-target expression features.")
  feature_table$selected[chosen] <- TRUE
  feature_table$selection_rank <- match(seq_len(nrow(feature_table)), chosen)
  selected <- feature_table[chosen, , drop = FALSE]
  nfeat <- nrow(selected)
  # At most one n_cells x 2,000 dense matrix; never densify all 27,614 genes.
  x <- matrix(0, nrow = length(idx), ncol = nfeat)
  chosen_chunks <- split(seq_len(nfeat), ceiling(seq_len(nfeat) / 128L))
  for (jj in chosen_chunks) {
    z <- norm_chunk(selected$count_row_index[jj])
    means <- sweep(as.matrix(z %*% donor_indicator), 2L, donor_size, "/")
    dense <- as.matrix(t(z))
    dense <- dense - t(means[, donor_index, drop = FALSE])
    x[, jj] <- dense
  }
  colnames(x) <- selected$count_row_id
  total_selected_ss <- sum(residual_ss[chosen])
  total_candidate_ss <- sum(residual_ss)
  k <- min(3L, nrow(x), ncol(x))
  rng_existed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (rng_existed) rng_old <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (rng_existed) assign(".Random.seed", rng_old, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(20261026L)
  warnings_seen <- character()
  if (min(dim(x)) <= k + 1L) {
    decomp <- svd(x, nu = k, nv = k)
    algorithm <- "base::svd small-matrix exact branch"
  } else {
    decomp <- withCallingHandlers(
      irlba::irlba(x, nv = k, nu = k, work = min(20L, min(dim(x))),
                   maxit = 2000L, tol = 1e-8, svtol = 1e-8),
      warning = function(w) { warnings_seen <<- c(warnings_seen, conditionMessage(w)); invokeRestart("muffleWarning") }
    )
    algorithm <- "irlba::irlba"
  }
  if (any(grepl("converg", warnings_seen, ignore.case = TRUE)))
    stop(paste("State-factor SVD convergence warning:", paste(warnings_seen, collapse = "; ")))
  all_d <- head(decomp$d, k)
  if (!is.finite(all_d[1L]) || all_d[1L] <= 0) stop("No positive state singular value.")
  keep <- which(is.finite(all_d) & all_d / all_d[1L] > 1e-8)
  if (!length(keep)) stop("State singular-value rank is zero.")
  loadings <- decomp$v[, keep, drop = FALSE]
  raw_scores <- sweep(decomp$u[, keep, drop = FALSE], 2L, all_d[keep], "*")
  for (j in seq_along(keep)) {
    orient <- which.max(abs(loadings[, j]))
    if (loadings[orient, j] < 0) {
      loadings[, j] <- -loadings[, j]
      raw_scores[, j] <- -raw_scores[, j]
    }
  }
  # Explicit numerical check of singular-vector accuracy before interpreting PCs.
  residual <- x %*% loadings - raw_scores
  relative_svd_residual <- sqrt(colSums(residual^2)) / all_d[keep]
  if (any(!is.finite(relative_svd_residual) | relative_svd_residual > 1e-6))
    stop("State-factor singular-vector residual check failed.")
  rm(x, residual, dense, z, means)
  raw_donor_means <- rowsum(raw_scores, donor_index, reorder = FALSE)
  raw_donor_means <- raw_donor_means[match(seq_along(donor_levels), as.integer(rownames(raw_donor_means))), , drop = FALSE]
  raw_donor_means <- sweep(raw_donor_means, 1L, donor_size, "/")
  max_donor_mean_before <- apply(abs(raw_donor_means), 2L, max)
  raw_scores <- raw_scores - raw_donor_means[donor_index, , drop = FALSE]
  score_sd <- apply(raw_scores, 2L, stats::sd)
  if (any(!is.finite(score_sd) | score_sd <= 0)) stop("State scores have zero/nonfinite SD.")
  scores <- sweep(raw_scores, 2L, score_sd, "/")
  colnames(scores) <- paste0("state_PC", seq_along(keep))
  rownames(scores) <- block$cell_ids
  colnames(loadings) <- colnames(scores)
  rownames(loadings) <- selected$count_row_id
  diag <- data.frame(
    pc = seq_along(all_d), singular_value = all_d,
    relative_singular_value = all_d / all_d[1L], retained = seq_along(all_d) %in% keep,
    explained_fraction_selected_features = all_d^2 / total_selected_ss,
    explained_fraction_all_candidate_features = all_d^2 / total_candidate_ss,
    stringsAsFactors = FALSE
  )
  diagnostics <- list(
    cell_type = block$cell_type, n_cells = nrow(scores), n_donors = length(donor_levels),
    n_features_considered = length(eligible), n_features_positive_variance = length(order_idx),
    n_features_selected = nfeat, n_pcs_retained = ncol(scores), max_pcs = 3L,
    scale_factor = 10000, normalization = "log1p(10000*count/target_excluded_library_total)",
    feature_selection = "top 2000 positive donor-centered variance; stable feature ID tie break",
    feature_scaling = "gene-centered within donor; no gene-variance standardization",
    score_scaling = "within-donor centered; cell-type sample SD=1",
    excluded_symbols = excluded_symbols, excluded_feature_ids = feature_map$count_row_id[excluded],
    state_total_min = min(state_total), state_total_max = max(state_total),
    original_regression_offset_unchanged = TRUE, seed = 20261026L, algorithm = algorithm,
    irlba_version = as.character(utils::packageVersion("irlba")),
    maxit = 2000L, tolerance = 1e-8, rank_relative_singular_threshold = 1e-8,
    relative_svd_residual = relative_svd_residual, raw_score_sd = score_sd,
    max_abs_donor_mean_before_numeric_recenter = max_donor_mean_before,
    eigenvalues = diag, warnings = warnings_seen
  )
  if (!is.null(out_prefix)) {
    dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)
    outputs <- paste0(out_prefix, c("_features.csv", "_loadings.csv", "_scores.rds", "_diagnostics.rds", "_eigenvalues.csv"))
    if (any(file.exists(outputs))) stop("Refusing to overwrite existing state-factor outputs.")
    utils::write.csv(feature_table, outputs[1L], row.names = FALSE)
    utils::write.csv(data.frame(count_row_id = rownames(loadings), loadings, check.names = FALSE), outputs[2L], row.names = FALSE)
    saveRDS(scores, outputs[3L], compress = FALSE)
    saveRDS(diagnostics, outputs[4L])
    utils::write.csv(diag, outputs[5L], row.names = FALSE)
  }
  list(scores = scores, feature_ids = selected$count_row_id, loadings = loadings,
       features = feature_table, diagnostics = diagnostics)
}
