# One public PGMM fit and its native Wald tests per fresh R process.
pgmm_row <- function(rep_id, workload) {
    stopifnot(rep_id %in% 1:3, workload %in% c("reference", "donors30", "cells40", "genes20"))
    donors <- if (workload == "donors30") 30L else 100L
    depth <- if (workload == "cells40") 40L else 400L
    genes <- if (workload == "genes20") 20L else 5L
    list(replicate = rep_id, workload = workload, method = "PGMM", R = R.version.string,
         system = Sys.info()[["sysname"]], architecture = R.version$arch,
         blas = basename(unname(extSoftVersion()["BLAS"])), pid = Sys.getpid(), donors = donors,
         cells_per_donor = depth, cells = donors * depth, target_genes = genes,
         input_genes = genes, expected_tests = 4L * genes, target_expected_tests = 4L * genes,
         available_tests = 0L, target_available_tests = 0L, returned = FALSE, attempted = FALSE,
         extraction_ok = FALSE, measurement_ok = FALSE, elapsed_seconds = NA_real_,
         return_peak_bytes = NA_real_, status = "setup_error", error = NA_character_)
}

pgmm_setup <- function(row, input_dir, config_path, check) {
    threads <- c("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "VECLIB_MAXIMUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS",
                 "RCPP_PARALLEL_NUM_THREADS")
    row$package <- "scRoPE"
    row$version <- as.character(utils::packageVersion("scRoPE"))
    row$commit <- "c87c9069b5d8ebb2e43fd802c6c9827cba5f789e"
    row$thread_limits <- as.list(Sys.getenv(threads))
    stopifnot(row$version == "0.4.1",
              all(unlist(row$thread_limits) == "1"))
    invisible(loadNamespace("scRoPE"))
    config <- readRDS(config_path)
    input <- readRDS(file.path(input_dir, paste0(row$workload, ".rds")))
    panel <- sprintf("COMBINED_BENCHMARK_20260921::GENES_20_P%d", row$replicate)
    fixed <- config$spec$fixed
    row$rng_state <- config$call$method_rng_state
    row$historical_config_call <- config$call$call
    row$keep_diagnostics <- fixed$keep_diagnostics
    stopifnot(identical(config$call$physical_input_id, panel),
              identical(config$call$method_role, "method.PGMM"),
              identical(config$call$workflow, "PGMM"), identical(config$spec$scope, "FULL_PANEL"),
              identical(config$spec$contract_kind, "WALD"), identical(config$spec$targets, c("x", "z")),
              identical(fixed, pilot_fixed("PGMM")),
              is.integer(row$rng_state), length(row$rng_state) == 7L,
              identical(names(input), c("count", "id", "pred", "offset")),
              identical(dim(input$count), c(row$input_genes, row$cells)),
              identical(rownames(input$count), head(config$spec$genes, row$input_genes)),
              identical(unique(input$id), sprintf("%s::D%03d", panel, seq_len(row$donors))),
              all(table(input$id) == row$cells_per_donor),
              identical(colnames(input$pred), c("(Intercept)", "x", "z")),
              identical(rownames(input$pred), colnames(input$count)),
              length(input$offset) == row$cells)
    if (check) {
        # Verify the archived PGMM role state against the original panel receipt.
        # All extra hash and receipt reads occur in a separate no-fit process.
        audit <- jsonlite::read_json(file.path(input_dir, "audit.json"), simplifyVector = TRUE)
        hash <- function(path) digest::digest(file = path, algo = "sha256")
        panel_file <- file.path(here, "../panels", paste0("P", row$replicate, ".rds"))
        stopifnot(identical(audit$prepared[[row$workload]]$sha256,
                            hash(file.path(input_dir, paste0(row$workload, ".rds")))),
                  identical(row$rng_state, readRDS(panel_file)$bound$role_states[["method.PGMM"]]))
    }
    options(mc.cores = 1L)
    RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
    assign(".Random.seed", row$rng_state, envir = .GlobalEnv)
    invisible(sc_memory_backend_ready(required = TRUE))
    list(row = row, args = c(input, fixed))
}

pgmm_measure <- function(setup, run) {
    row <- setup$row
    genes <- rownames(setup$args$count)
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
    row$recovery <- fit$recovery$routes
    row$convergence <- fit$convergence
    row$algorithm <- fit$algorithm
    tryCatch({
        e <- draft_endpoints(fit, genes, "PGMM")
        stopifnot(nrow(e) == row$expected_tests, !anyDuplicated(e[c("gene", "coefficient", "family")]))
        row$extraction_ok <- TRUE
        row$endpoints <- e
        row$available_tests <- sum(e$available)
        row$target_available_tests <- row$available_tests
        row$status <- if (row$available_tests == row$expected_tests) "complete" else "partial"
        if (!row$measurement_ok) {
            row$status <- "measurement_error"
            row$error <- peak$reason
        }
        row
    }, error = function(e) {
        row$status <- "extraction_error"
        row$error <- conditionMessage(e)
        row
    })
}

pgmm_worker <- function(args) {
    check <- identical(args[1L], "--check")
    if (check) args <- args[-1L]
    stopifnot(length(args) == if (check) 4L else 5L, args[1L] %in% as.character(1:3))
    row <- pgmm_row(as.integer(args[1L]), args[2L])
    if (check) {
        setup <- pgmm_setup(row, args[3L], args[4L], TRUE)
        cat(sprintf("Verified PGMM P%d %s, %d planned Wald tests, archived call %d.\n",
                    row$replicate, row$workload, row$expected_tests, setup$row$historical_config_call))
        return(invisible(NULL))
    }
    out <- args[5L]
    stopifnot(!file.exists(out), dir.exists(dirname(out)))
    result <- tryCatch({
        setup <- pgmm_setup(row, args[3L], args[4L], FALSE)
        run <- function() do.call(scRoPE::scrope, setup$args)
        pgmm_measure(setup, run)
    }, error = function(e) {
        row$error <- conditionMessage(e)
        row
    })
    tmp <- tempfile(".pgmm-", tmpdir = dirname(out))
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
    source(file.path(here, "draft-worker.R"))
    scientific <- here
    source(file.path(scientific, "adapter.R"))
    source(file.path(scientific, "memory.R"))
    pgmm_worker(commandArgs(TRUE))
}
