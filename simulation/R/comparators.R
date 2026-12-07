v3f_call_assert <- function(ok, message) {
  if (!isTRUE(ok)) stop(message, call. = FALSE)
  invisible(TRUE)
}

v3f_call_spec <- function(fit_group, diagnostics = FALSE) {
  v3f_call_assert(is.character(fit_group) && length(fit_group) == 1L &&
                   !is.na(fit_group), "one registered primary fit group required")
  v3f_call_assert(is.logical(diagnostics) && length(diagnostics) == 1L &&
                   !is.na(diagnostics), "diagnostics must be one logical")
  v3f_call_assert(!diagnostics, "diagnostics not allocated to external routes")
  if (fit_group %in% c("NEBULA_LN", "NEBULA_HL")) {
    ln <- identical(fit_group, "NEBULA_LN")
    return(list(package = "nebula", function_name = "nebula", version = "1.5.3",
      archive_sha256 = "764e6a1f775ccc2192990807a0ea8a75db3ebcf8ff5d807375523fa1096785aa",
      fixed = list(min = c(1e-4, 1e-4), max = c(10, 1000), model = "NBGMM",
        method = if (ln) "LN" else "HL", cutoff_cell = if (ln) 0 else 20,
        kappa = 800, opt = "lbfgs", verbose = FALSE, cpc = 0, mincp = 1,
        covariance = TRUE, output_re = FALSE, reml = 0, ncore = 1, fmaxsize = Inf),
      expected_algorithm = if (ln) "NBGMM (LN)" else "NBGMM (HL)",
      action_class = "NON_HL", unrestricted_public_calls = 1L,
      native_optimizer_calls = NA_integer_))
  }
  if (identical(fit_group, "DEVIL")) {
    return(list(package = "devil", version = "0.99.0", action_class = "NON_HL",
      archive_sha256 = "da25cc7c69c23ce5ddb754d6e218659a3c4a7731503db5c5d5dd0f6faa749efb",
      archive_root = "caravagnalab-devil-a28cc40",
      fit = list(overdispersion = "MOM", init_overdispersion = NULL,
        init_beta_rough = TRUE, offset = 0, size_factors = NULL, verbose = FALSE,
        max_iter = 200L, tolerance = 1e-3, CUDA = FALSE, batch_size = 1024L,
        parallel.cores = 1L),
      test = list(pval_adjust_method = "none", max_lfc = 10, parallel.cores = 1L)))
  }
  if (identical(fit_group, "EDGER_QL")) {
    return(list(package = "edgeR", version = "4.6.1", action_class = "NON_HL",
      archive_sha256 = "7b4788fb37967e5c46579ef2d4167d7a05d10749f2ee759b9976b484be8e140c",
      dge = list(lib.size = NULL, norm.factors = NULL, remove.zeros = FALSE),
      filter = list(group = NULL, lib.size = NULL, min.count = 10,
                    min.total.count = 15, large.n = 10, min.prop = 0.7),
      norm = list(method = "TMM", refColumn = NULL, logratioTrim = 0.3,
        sumTrim = 0.05, doWeighting = TRUE, Acutoff = -1e10, p = 0.75),
      dispersion = list(robust = TRUE, prior.df = NULL, trend.method = "locfit",
        tagwise = TRUE, span = NULL, min.row.sum = 5, grid.length = 21,
        grid.range = c(-10, 10), winsor.tail.p = c(0.05, 0.1), tol = 1e-6),
      fit = list(dispersion = NULL, abundance.trend = TRUE, robust = TRUE,
        winsor.tail.p = c(0.05, 0.1), legacy = FALSE, top.proportion = NULL,
        keep.unit.mat = FALSE, prior.count = 0.125, start = NULL),
      test = list(contrast = NULL, poisson.bound = TRUE),
      top = list(n = Inf, adjust.method = "none", sort.by = "none", p.value = 1)))
  }
  stop("unregistered primary fit group; diagnostic owners are not extra primary fits",
       call. = FALSE)
}


sc_package_bindings <- function() list(
  nebula = list(version="1.5.3", sha256="764e6a1f775ccc2192990807a0ea8a75db3ebcf8ff5d807375523fa1096785aa"),
  devil = list(version="0.99.0", sha256="da25cc7c69c23ce5ddb754d6e218659a3c4a7731503db5c5d5dd0f6faa749efb"),
  edgeR = list(version="4.6.1", sha256="7b4788fb37967e5c46579ef2d4167d7a05d10749f2ee759b9976b484be8e140c"))
sc_method_spec <- function(workflow, diagnostics=FALSE) {
  spec <- v3f_call_spec(workflow, diagnostics)
  binding <- sc_package_bindings()[[spec$package]]
  spec$version <- binding$version; spec$archive_sha256 <- binding$sha256
  spec$commit <- NULL
  # Detailed objects are mandatory for historical Score/Pace and PGMM native
  # optimizer certificates. Primary JLN and HL Wald use the compact policy.
  spec$planned_method_limit_seconds <- 3600L
  spec
}
sc_library <- function() {
  lib <- Sys.getenv("SCROPE_LIBRARY", unset="")
  if (nzchar(lib)) {
    stopifnot(dir.exists(lib)); .libPaths(c(normalizePath(lib), .libPaths()))
  }
  invisible(.libPaths())
}
sc_require_method <- function(workflow) {
  spec <- sc_method_spec(workflow)
  sc_library()
  if (!requireNamespace(spec$package, quietly=TRUE)) stop("Missing package: ",spec$package)
  if (!identical(as.character(utils::packageVersion(spec$package)),spec$version))
    stop("Package version mismatch: ",spec$package," requires ",spec$version)
  invisible(spec)
}
sc_validate_input <- function(data, targets, workflow) {
  stopifnot(is.matrix(data$count),is.numeric(data$count),all(is.finite(data$count)),
    all(data$count>=0),all(data$count==floor(data$count)),is.matrix(data$pred),
    nrow(data$pred)==ncol(data$count),length(data$id)==ncol(data$count),
    length(data$offset)==ncol(data$count),all(is.finite(data$pred)),
    all(is.finite(data$offset)),all(data$offset>0),!anyNA(data$id),
    !anyDuplicated(rownames(data$count)),!anyDuplicated(colnames(data$count)),
    identical(rownames(data$pred),colnames(data$count)),
    identical(names(data$id),colnames(data$count)),identical(names(data$offset),colnames(data$count)),
    all(data$pred[,"(Intercept)"]==1),all(targets %in% c("x","z")),
    all(targets %in% colnames(data$pred)),!anyDuplicated(targets))
  if (qr(data$pred)$rank != ncol(data$pred)) stop("Rank deficient input; no redraw permitted")
  if (workflow == "EDGER_QL") stopifnot(identical(targets,"z"),
    nrow(data$count)==100L || (is.matrix(data$donor_counts) && nrow(data$donor_counts)==100L),all(data$offset==1))
  if (workflow == "DEVIL") stopifnot(all(data$offset==1),identical(colnames(data$pred),c("(Intercept)","x","z")))
  invisible(TRUE)
}
sc_run_method <- function(data, workflow, targets, diagnostics=FALSE, check_dependency=TRUE, genes="G001_TARGET",retention_override=NULL) {
  if (check_dependency) sc_require_method(workflow)
  sc_validate_input(data,targets,workflow)
  spec <- sc_method_spec(workflow,diagnostics)
  if(!is.null(retention_override)) {
    stopifnot(identical(data$provenance$scope,"GENERIC_DEMO"),is.logical(retention_override),length(retention_override)==1L)
    if(spec$package=="scRoPE")spec$fixed$keep_diagnostics<-retention_override
  }
  fit_group <- workflow
  stopifnot(all(genes %in% rownames(data$count)))
  args <- list(count=data$count[genes,,drop=FALSE],id=as.character(data$id),
    pred=data$pred,offset=as.double(data$offset))
  calls <- list()
  first_failure <- NULL
  call <- function(package, function_name, arguments, stage, internal = FALSE) {
    # The callback owns one continuing action timer; this function never renews it.
    ans <- tryCatch(list(ok = TRUE, value = do.call(
      if (internal) getFromNamespace(function_name, package) else getExportedValue(package, function_name), arguments)),
      error = function(e) list(ok = FALSE, value = NULL, condition = e))
    calls[[length(calls) + 1L]] <<- list(package = package, function_name = function_name,
      stage = stage, completed = isTRUE(ans$ok))
    if (!isTRUE(ans$ok) && is.null(first_failure)) {
      state <- if (inherits(ans$condition, "v3f_native_recovery_blocked")) {
        "NATIVE_RECOVERY_BLOCKED"
      } else if (inherits(ans$condition, "v3f_timeout")) {
        "TIMEOUT_CENSORED"
      } else if (identical(stage, "primary")) {
        "ROOT_UNAVAILABLE"
      } else if (stage %in% c("dispersion", "native_component_hessian",
                             "native_component_clustered", "native_component_unclustered")) {
        "COVARIANCE_UNAVAILABLE"
      } else "STATISTIC_UNAVAILABLE"
      first_failure <<- list(state = state, stage = stage, attempted = TRUE,
        reason = conditionMessage(ans$condition))
    }
    ans
  }
  result <- function(native) list(native = native, call_spec = spec,
    public_stage_inventory = calls, failure = first_failure,
    native_optimizer_inventory_source = "public call inventory only; native optimizer calls not inferred")
  if (spec$package %in% c("scRoPE", "nebula")) {
    ans <- call(spec$package, spec$function_name, c(args, spec$fixed), "primary")
    return(result(ans$value))
  }
  if (identical(fit_group, "EDGER_QL")) {
    donors <- unique(as.character(data$id))
    donor_factor <- factor(as.character(data$id), levels = donors)
    if (is.matrix(data$donor_counts)) {
      pb <- data$donor_counts
      stopifnot(nrow(pb)==100L,identical(colnames(pb),donors),all(is.finite(pb)),
        all(pb>=0),all(pb==floor(pb)),all(pb<=2^53),!anyDuplicated(rownames(pb)))
      focal <- as.numeric(rowsum(as.numeric(data$count["G001_TARGET",]), donor_factor,reorder=FALSE))
      stopifnot(identical(as.numeric(pb["G001_TARGET",]),focal))
    } else {
      pb <- t(rowsum(t(data$count), group = donor_factor, reorder = FALSE))
      dimnames(pb) <- list(rownames(data$count), donors)
      independent <- vapply(donors, function(d) rowSums(data$count[, data$id == d,
                                                  drop = FALSE]), numeric(nrow(data$count)))
      dimnames(independent) <- dimnames(pb)
      v3f_call_assert(identical(dimnames(pb), dimnames(independent)) &&
        all(pb == independent) && all(rowSums(pb) == rowSums(data$count)),
        "independent donor aggregation mismatch")
    }
    donor_design <- data$pred[match(donors, as.character(data$id)),
                              c("(Intercept)", "z"), drop = FALSE]
    rownames(donor_design) <- donors
    for (i in seq_along(donors)) v3f_call_assert(
      all(data$pred[as.character(data$id) == donors[[i]], "z"] == donor_design[i, "z"]),
      "donor predictor varies within donor")
    native <- list(fit = NULL, test = NULL, table = NULL, keep = NULL,
      panel = list(gene_ids = rownames(pb), donor_ids = donors,
        library_sizes_prefilter = colSums(pb), library_sizes_postfilter = NULL,
        normalization_factors = NULL, retained_gene_ids = NULL,
        target_filter_state = "NOT_COMPUTED", poisson_bound_requested = TRUE,
        native_tail_adjustments = NULL))
    z <- call("edgeR", "DGEList", c(list(counts = pb,
      samples = data.frame(donor_id = donors, row.names = donors),
      group = rep("all", length(donors)),
      genes = data.frame(gene_id = rownames(pb))), spec$dge), "dge")
    if (!z$ok) return(result(native))
    y_full <- z$value
    z <- call("edgeR", "filterByExpr", c(list(y = y_full, design = donor_design),
                                        spec$filter), "filter")
    if (!z$ok) return(result(native))
    v3f_call_assert(is.logical(z$value) && length(z$value) == nrow(pb) &&
      !anyNA(z$value), "invalid edgeR filter mask")
    keep <- setNames(z$value, rownames(pb)); native$keep <- keep
    native$panel$retained_gene_ids <- names(keep)[keep]
    native$panel$target_filter_state <- if (all(keep[genes])) "AVAILABLE" else "TARGET_FILTERED"
    if (!any(keep)) return(result(native))
    # Native DGEList subsetting, preserving the registered library recomputation.
    y <- y_full[keep, , keep.lib.sizes = FALSE]
    native$panel$library_sizes_postfilter <- y$samples$lib.size
    z <- call("edgeR", "calcNormFactors", c(list(object = y), spec$norm), "normalization")
    if (!z$ok) return(result(native))
    y <- z$value; native$panel$normalization_factors <- y$samples$norm.factors
    z <- call("edgeR", "estimateDisp", c(list(y = y, design = donor_design),
                                         spec$dispersion), "dispersion")
    if (!z$ok) return(result(native))
    y <- z$value
    z <- call("edgeR", "glmQLFit", c(list(y = y, design = donor_design), spec$fit), "primary")
    if (!z$ok) return(result(native))
    native$fit <- z$value
    native$panel$native_tail_adjustments <- list(requested = TRUE,
      effective = if (is.null(native$fit$df.residual.zeros)) FALSE else TRUE,
      source = "edgeR4.6.1 glmQLFTest source branch",
      interpretation = "effective_argument_rule; actual_test_completion_reported_separately")
    z <- call("edgeR", "glmQLFTest", c(list(glmfit = native$fit,
      coef = match("z", colnames(donor_design))), spec$test), "native_test")
    if (!z$ok) return(result(native))
    native$test <- z$value
    z <- call("edgeR", "topTags", c(list(object = native$test), spec$top), "native_table")
    if (z$ok) native$table <- z$value$table
    return(result(native))
  }
  # DEVIL is focal-only in the focused study. No detectCores shim is installed.
  v3f_call_assert(length(genes) == 1L && ncol(args$count) > 2L, "DEVIL focal contract")
  v3f_call_assert(is.finite(parallel::detectCores()), "DEVIL detectCores prerequisite absent")
  contrast <- setNames(rep(0, ncol(args$pred)), colnames(args$pred)); contrast[["z"]] <- 1
  clusters <- match(args$id, unique(args$id))
  native <- list(fit = NULL, test = NULL, covariance = list(clustered = NULL,
    unclustered = NULL), contrast = contrast, df = ncol(args$count) - 2,
    panel = list(donor_count = length(unique(args$id)), donor_ids = unique(args$id),
      cluster_sizes = tabulate(clusters, nbins = length(unique(args$id))),
      native_fit_identity_verified = FALSE, native_convergence_verified = FALSE))
  z <- call("devil", "fit_devil", c(list(input_matrix = args$count,
    design_matrix = args$pred), spec$fit), "primary")
  if (!z$ok) return(result(native))
  native$fit <- z$value
  fit <- native$fit
  identity_ok <- is.list(fit) && is.matrix(fit$beta) && is.double(fit$beta) &&
    identical(dim(fit$beta), c(length(genes), ncol(args$pred))) &&
    identical(rownames(fit$beta), genes) && is.numeric(fit$overdispersion) &&
    length(fit$overdispersion) == length(genes) && is.list(fit$iterations) &&
    is.numeric(fit$iterations$beta_iters) && length(fit$iterations$beta_iters) == length(genes) &&
    is.matrix(fit$input_matrix) && identical(dimnames(fit$input_matrix), dimnames(args$count)) &&
    all(fit$input_matrix == args$count) && is.matrix(fit$design_matrix) &&
    identical(fit$design_matrix, args$pred) && is.numeric(fit$size_factors) &&
    length(fit$size_factors) == ncol(args$count) && all(is.finite(fit$size_factors)) &&
    all(fit$size_factors == 1) && is.numeric(fit$offset_vector) &&
    length(fit$offset_vector) == ncol(args$count) && all(is.finite(fit$offset_vector)) &&
    all(fit$offset_vector == 0) && is.list(fit$input_parameters) &&
    identical(as.integer(fit$input_parameters$parallel.cores), 1L)
  if (!isTRUE(identity_ok)) {
    if (is.null(first_failure)) first_failure <- list(state = "ROOT_UNAVAILABLE", attempted = TRUE,
      stage = "native_fit_identity", reason = "DEVIL native fit/input identity or schema differs")
    return(result(native))
  }
  native$panel$native_fit_identity_verified <- TRUE
  beta <- as.double(fit$beta[1L, ])
  alpha <- as.double(fit$overdispersion[[1L]])
  beta_iters <- as.double(fit$iterations$beta_iters[[1L]])
  converged <- all(is.finite(beta)) && is.finite(alpha) && alpha >= 0 &&
    is.finite(beta_iters) && beta_iters == floor(beta_iters) && beta_iters >= 0 && beta_iters < 200
  if (!isTRUE(converged)) {
    if (is.null(first_failure)) first_failure <- list(state = "ROOT_UNAVAILABLE", attempted = TRUE,
      stage = "native_convergence", reason = "DEVIL beta/dispersion/native iteration gate failed")
    return(result(native))
  }
  native$panel$native_convergence_verified <- TRUE
  native$tests <- setNames(lapply(targets, function(target) {
    named_contrast <- setNames(rep(0, ncol(args$pred)), colnames(args$pred))
    named_contrast[[target]] <- 1
    z <- call("devil", "test_de", c(list(devil.fit = native$fit, contrast = named_contrast,
      clusters = clusters), spec$test), paste0("native_test_", target))
    list(test = z$value, contrast = named_contrast)
  }), targets)
  # Independent component reconstructions reuse the same native fit; no refit.
  response <- as.double(fit$input_matrix[1L, ]); size <- as.double(fit$size_factors)
  h <- call("devil", "compute_hessian", list(beta, 1 / alpha, response, args$pred, size),
            "native_component_hessian", TRUE)
  cm <- call("devil", "compute_clustered_meat",
    list(args$pred, response, beta, alpha, size, clusters), "native_component_clustered", TRUE)
  um <- call("devil", "compute_meat", list(args$pred, response, beta, alpha, size),
             "native_component_unclustered", TRUE)
  if (h$ok && cm$ok) native$covariance$clustered <-
    (as.matrix(h$value) %*% as.matrix(cm$value) %*% as.matrix(h$value)) * ncol(args$count)
  if (h$ok && um$ok) native$covariance$unclustered <-
    (as.matrix(h$value) %*% as.matrix(um$value) %*% as.matrix(h$value)) * ncol(args$count)
  result(native)
}
