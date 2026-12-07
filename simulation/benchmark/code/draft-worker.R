# One fresh R process measures one invocation. The launcher supplies the staged
# input, the verified release library, single-thread settings and the RSS helper.
draft_scrope_endpoints <- function(fit, genes) {
    keys <- c("gene", "coefficient")
    requested <- expand.grid(gene = genes, coefficient = c("x", "z"),
                             KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    fields <- c(keys, "route", "model_available", "model_p_value", "available", "p_value")
    actual <- fit$coefficient_availability
    if (!is.null(actual) && NROW(actual) > 0L) {
        stopifnot(all(fields %in% names(actual)), !anyDuplicated(actual[keys]))
        requested <- merge(requested, actual[fields], by = keys, all.x = TRUE)
    } else {
        requested$route <- NA_character_
        requested$model_available <- requested$available <- FALSE
        requested$model_p_value <- requested$p_value <- NA_real_
    }
    model <- data.frame(requested[keys], family = "model_Wald", route = requested$route,
                        available = requested$model_available, p_value = requested$model_p_value)
    robust <- data.frame(requested[keys], family = "donor_robust_Wald", route = requested$route,
                         available = requested$available, p_value = requested$p_value)
    rbind(model, robust)
}

draft_endpoints <- function(fit, genes, method) {
    if (method == "EDGER_QL") {
        result <- draft_edger_results(fit, genes)
        result$family <- "QL"
        result$retained <- result$gene %in% fit$retained
    } else if (method %in% c("NEBULA_LN", "NEBULA_HL")) {
        result <- draft_nebula_results(fit, genes, method = method)
        result$family <- "model_Wald"
        names(result)[names(result) == "model_p_value"] <- "p_value"
    } else {
        result <- draft_scrope_endpoints(fit, genes)
    }
    p <- result$p_value
    result$available <- result$available %in% TRUE & is.finite(p) & p >= 0 & p <= 1
    result
}

draft_measure <- function(row, input_dir) {
    method <- row$method
    is_scrope <- method %in% c("JLN_PRIMARY", "CORRECTED_HL")
    is_edger <- method == "EDGER_QL"
    root <- here
    sys.source(file.path(root, "memory.R"), envir = environment())
    pkg <- if (is_scrope) "scRoPE" else if (is_edger) "edgeR" else "nebula"
    versions <- c(scRoPE = "0.4.1", edgeR = "4.6.1", nebula = "1.5.3")
    row$package <- pkg
    row$version <- as.character(utils::packageVersion(pkg))
    row$thread_limits <- as.list(Sys.getenv(c("OMP_NUM_THREADS", "OMP_THREAD_LIMIT",
        "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
        "BLIS_NUM_THREADS", "RCPP_PARALLEL_NUM_THREADS")))
    stopifnot(row$version == versions[[pkg]],
              all(unlist(row$thread_limits) == "1"))
    if (is_scrope) {
        row$commit <- "c87c9069b5d8ebb2e43fd802c6c9827cba5f789e"
    }
    invisible(loadNamespace(pkg))
    name <- if (is_edger) paste0(row$workload, "-edger") else row$workload
    input <- readRDS(file.path(input_dir, paste0(name, ".rds")))
    genes <- rownames(input$count)
    stopifnot(is.character(genes), length(genes) == nrow(input$count), !anyDuplicated(genes),
              length(genes) == row$input_genes, ncol(input$count) == row$cells,
              length(unique(input$id)) == row$donors)
    if (is_scrope) {
        sys.source(file.path(root, "adapter.R"), envir = environment())
        call_args <- c(input, pilot_fixed(method))
        run <- function() do.call(scRoPE::scrope, call_args)
    } else if (is_edger) {
        run <- function() draft_edger_call(input)
    } else {
        call_args <- draft_nebula_arguments(input, method)
        run <- function() do.call(nebula::nebula, call_args)
    }
    options(mc.cores = 1L)
    row$rng_state <- readRDS(file.path(input_dir, "rng.rds"))[[method]]
    stopifnot(is.integer(row$rng_state), length(row$rng_state) == 7L)
    RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
    assign(".Random.seed", row$rng_state, envir = .GlobalEnv)
    invisible(sc_memory_backend_ready(required = TRUE))
    invisible(gc())
    entry <- sc_memory_snapshot("before_call")
    stopifnot(identical(entry$status, "MEASURED_KERNEL_HIGH_WATER"))

    seen <- character()
    method_error <- NULL
    start <- proc.time()
    fit <- tryCatch(withCallingHandlers(run(), warning = function(w) {
        seen <<- c(seen, conditionMessage(w))
        invokeRestart("muffleWarning")
    }), error = function(e) { method_error <<- conditionMessage(e); NULL })
    duration <- proc.time() - start
    peak <- sc_memory_snapshot("after_call")
    row$attempted <- TRUE
    row$returned <- !is.null(fit)
    row$warnings <- I(seen)
    row$elapsed_seconds <- unname(duration["elapsed"])
    row$cpu_seconds <- unname(duration["user.self"] + duration["sys.self"])
    row$entry_peak_bytes <- entry$peak_rss_bytes
    row$rss_backend <- entry$backend
    row$measurement_ok <- identical(peak$status, entry$status) &&
        identical(peak$pid, entry$pid) && peak$peak_rss_bytes >= entry$peak_rss_bytes
    if (row$measurement_ok) row$return_peak_bytes <- peak$peak_rss_bytes
    if (!row$returned) {
        row$status <- "fit_error"
        row$error <- if (is.null(method_error)) "Method returned NULL" else method_error
        return(row)
    }
    extraction_error <- NULL
    endpoints <- tryCatch({
        e <- draft_endpoints(fit, genes, method)
        stopifnot(nrow(e) == row$expected_tests,
                  !anyDuplicated(e[c("gene", "coefficient", "family")]))
        e
    }, error = function(e) { extraction_error <<- conditionMessage(e); NULL })
    if (is.null(endpoints)) {
        row$status <- "extraction_error"
        row$error <- extraction_error
        return(row)
    }
    row$extraction_ok <- TRUE
    row$available_tests <- sum(endpoints$available)
    target <- endpoints$gene %in% head(genes, row$target_genes)
    row$target_available_tests <- sum(endpoints$available[target])
    row$endpoints <- endpoints
    if (is_scrope) {
        row$recovery <- fit$recovery$routes
        row$convergence <- fit$convergence
        row$algorithm <- fit$algorithm
    }
    if (is_edger) row$genes_passing_filter <- fit$n_retained
    row$status <- if (row$available_tests == row$expected_tests) "complete" else "partial"
    if (!row$measurement_ok) {
        row$status <- "measurement_error"
        row$error <- peak$reason
    }
    row
}

draft_worker <- function(args) {
    stopifnot(length(args) == 5L)
    rep_id <- as.integer(args[1])
    workload <- match.arg(args[2], c("reference", "donors30", "cells40", "genes20"))
    method <- match.arg(args[3], c("JLN_PRIMARY", "CORRECTED_HL", "NEBULA_LN", "NEBULA_HL", "EDGER_QL"))
    out <- args[5]
    stopifnot(rep_id >= 1, !file.exists(out), !(workload == "genes20" && method == "EDGER_QL"))
    donors <- if (workload == "donors30") 30L else 100L
    depth <- if (workload == "cells40") 40L else 400L
    targets <- if (workload == "genes20") 20L else 5L
    genes <- if (method == "EDGER_QL") 96L else targets
    tests_per_gene <- switch(method, EDGER_QL = 1L, NEBULA_LN = 2L, NEBULA_HL = 2L, 4L)
    row <- list(replicate = rep_id, workload = workload, method = method,
                R = R.version.string, system = Sys.info()[["sysname"]], architecture = R.version$arch,
                blas = basename(unname(extSoftVersion()["BLAS"])), pid = Sys.getpid(),
                donors = donors, cells_per_donor = depth, cells = donors * depth,
                target_genes = targets, input_genes = genes, expected_tests = genes * tests_per_gene,
                target_expected_tests = targets * tests_per_gene, available_tests = 0L,
                target_available_tests = 0L, returned = FALSE, attempted = FALSE,
                extraction_ok = FALSE, measurement_ok = FALSE, elapsed_seconds = NA_real_,
                return_peak_bytes = NA_real_, status = "setup_error", error = NA_character_)
    result <- tryCatch(draft_measure(row, args[4]), error = function(e) {
        row$error <- conditionMessage(e)
        row
    })
    tmp <- tempfile(".call-", tmpdir = dirname(out))
    on.exit(unlink(tmp), add = TRUE)
    jsonlite::write_json(result, tmp, pretty = TRUE, auto_unbox = TRUE, digits = NA,
                         null = "null", na = "null")
    stopifnot(file.link(tmp, out))
    invisible(result)
}

if (sys.nframe() == 0L) {
    script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
    here <- dirname(normalizePath(script, mustWork = TRUE))
    source(file.path(here, "edger.R"))
    source(file.path(here, "nebula.R"))
    argv <- commandArgs(TRUE)
    if (length(argv) == 2L && identical(argv[[1L]], "--check-input")) {
        panel <- readRDS(file.path(argv[[2L]], "reference.rds"))
        rng <- readRDS(file.path(argv[[2L]], "rng.rds"))
        stopifnot(identical(dim(panel$count), c(5L, 40000L)),
                  all(c("JLN_PRIMARY", "CORRECTED_HL", "NEBULA_LN", "NEBULA_HL", "EDGER_QL") %in% names(rng)))
    } else {
        draft_worker(argv)
    }
}
