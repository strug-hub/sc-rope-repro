# The native NEBULA 1.5.3 pipeline and the original panel's Wald endpoint checks.
draft_nebula_arguments <- function(arguments, method) {
    method <- match.arg(method, c("NEBULA_LN", "NEBULA_HL"))
    inputs <- c("count", "id", "pred", "offset")
    stopifnot(all(inputs %in% names(arguments)))
    ln <- identical(method, "NEBULA_LN")
    c(arguments[inputs], list(
        min = c(1e-4, 1e-4), max = c(10, 1000), model = "NBGMM",
        method = if (ln) "LN" else "HL", cutoff_cell = if (ln) 0 else 20,
        kappa = 800, opt = "lbfgs", verbose = FALSE, cpc = 0, mincp = 1,
        covariance = TRUE, output_re = FALSE, reml = 0, ncore = 1, fmaxsize = Inf
    ))
}

draft_nebula_call <- function(arguments, method) {
    do.call(nebula::nebula, draft_nebula_arguments(arguments, method))
}

# Call after capturing time and RSS. method identifies the requested workflow,
# including the LN pipeline's built-in per-gene LN+HL refinement.
draft_nebula_results <- function(fit, genes, targets = c("x", "z"), method = NULL) {
    packet <- here
    checks <- new.env(parent = baseenv())
    checks$setNames <- stats::setNames
    sys.source(file.path(packet, "focused_extractors.R"), envir = checks)
    sys.source(file.path(packet, "nebula_adapter.R"), envir = checks)
    if (is.null(method)) {
        method <- if (length(fit$algorithm) && all(fit$algorithm %in% "NBGMM (HL)"))
            "NEBULA_HL" else "NEBULA_LN"
    }
    stopifnot(method %in% c("NEBULA_LN", "NEBULA_HL"), !anyDuplicated(fit$summary$gene))
    result <- expand.grid(gene = genes, coefficient = targets,
                          KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    ix <- match(result$gene, fit$summary$gene)
    result$algorithm <- as.character(fit$algorithm)[ix]
    result$convergence <- as.numeric(fit$convergence)[ix]
    result$model_p_value <- NA_real_
    result$available <- FALSE
    result$status <- "GENE_NOT_RETURNED"
    design <- sub("^logFC_", "", grep("^logFC_", names(fit$summary), value = TRUE))
    for (i in which(!is.na(ix))) {
        spec <- list(method_route = paste0(method, "_MODEL_WALD"),
                     target = result$coefficient[i], template_id = "WALD_NUMERIC_6",
                     reference_eligible = TRUE)
        context <- list(focal_gene = result$gene[i], design_columns = design,
                        root_ids = list(primary = method))
        check <- checks$combined_extract_nebula(fit, spec, context)$request
        result$status[i] <- check$terminal_state
        result$available[i] <- isTRUE(check$public_available)
        if (result$available[i]) result$model_p_value[i] <- check$numeric_payload$native_tail
    }
    result
}
