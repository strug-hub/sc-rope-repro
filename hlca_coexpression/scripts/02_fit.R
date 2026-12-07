#!/usr/bin/env Rscript
script <- gsub("~+~", " ", sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())][1]), fixed = TRUE)
source(file.path(dirname(script), "lib/common.R"))
source(file.path(ROOT, "scripts/lib/fit_input_hash.R"))
verify_versions()
suppressPackageStartupMessages(library(scRoPE, lib.loc = LIB))
release <- read_json(file.path(ROOT, "config/release.json"), simplifyVector = TRUE)
software <- read_json(file.path(WORK, "SOFTWARE.json"), simplifyVector = TRUE)
stopifnot(as.character(packageVersion("scRoPE")) == release$version, software$commit == release$commit,
  software$archive_sha256 == release$source_sha256, normalizePath(find.package("scRoPE")) == normalizePath(file.path(LIB,
    "scRoPE")))
installed <- read.csv(file.path(WORK, "installed_scrope_files.csv"))
stopifnot(all(vapply(file.path(LIB, installed$file), sha, "") == installed$sha256))
protocol <- file.path(WORK, "protocol")
stopifnot(file.exists(file.path(protocol, "DESIGNS_COMPLETE.json")))
seal <- read.csv(file.path(protocol, "prepared_files.csv"))
stopifnot(all(vapply(file.path(WORK, seal$file), sha, "") == seal$sha256))
reg <- read.csv(file.path(protocol, "block_registry.csv"))
stopifnot(nrow(reg) == n_blocks, sum(reg$n_requests) == n_requests, setequal(reg$specification_id, specs))
dir.create(file.path(WORK, "checkpoints"), showWarnings = FALSE)
dir.create(file.path(WORK, "logs"), showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(WORK, "logs/sessionInfo_fit.txt"))
call_args <- list(model = "LN", ln_estimator = "joint_ln", ln_operational_fallback = "none", additional_tests = character(),
  opt = "lbfgs", cpc = 0, mincp = 1, ncore = 1L, keep_diagnostics = TRUE, verbose = FALSE, recovery = "auto")
release_id <- "c87c9069b5d8ebb2e43fd802c6c9827cba5f789e"
stopifnot(software$commit == release_id, software$version == "0.4.1",
  sha(file.path(WORK, "package/release.tar")) == release$source_sha256,
  normalizePath(getNamespaceInfo(asNamespace("scRoPE"), "path")) == normalizePath(file.path(LIB,"scRoPE")))
req <- read.csv(file.path(ROOT, "config/requests_49.csv"))
ledger <- read_json(file.path(ROOT,"expected/fit_input_contracts.json"),simplifyVector=FALSE)
names(ledger) <- vapply(ledger, function(x) x$block_id,"")
stopifnot(length(ledger)==42, all(reg$block_id %in% names(ledger)), nrow(req)==49, !anyDuplicated(req$request_id))
expected_args <- fromJSON(toJSON(call_args,auto_unbox=TRUE),simplifyVector=FALSE)
audit <- list()
for (i in seq_len(nrow(reg))) {
  b <- readRDS(file.path(protocol,"design_blocks",paste0(reg$block_id[i],".rds")))
  r <- readRDS(file.path(protocol,"responses",paste0(slug(b$cell_type),".rds")))
  y <- r$count[match(b$requests$gene,rownames(r$count)),match(b$cell_ids,r$cell_ids),drop=FALSE]
  q <- req[match(b$requests$request_id,req$request_id),]
  s <- ledger[[b$block_id]]
  observed_hash <- digest(list(y,b$donor_id,b$design,b$offset),algo="sha256")
  exact_input <- identical(observed_hash, s$input_sha256)
  if (!exact_input && !identical(design_rounded_input_sha256(y,b$donor_id,b$design,b$offset),
                                 s$design_rounded_input_sha256)) {
    stop("Rebuilt fit inputs differ from the published inputs for ", b$block_id)
  }
  stopifnot(identical(b$requests$gene,q$gene), all(q$cell_type==b$cell_type),
    identical(colnames(y), b$cell_ids), identical(rownames(y), b$requests$gene),
    identical(toJSON(s$call_args,auto_unbox=TRUE),toJSON(expected_args,auto_unbox=TRUE)),
    b$design_valid, b$block_id==reg$block_id[i], b$specification_id==reg$specification_id[i])
  audit[[i]] <- data.frame(block_id=b$block_id, specification_id=b$specification_id, request_id=q$request_id,
    input_sha256=observed_hash, published_input_sha256=s$input_sha256,
    exact_published_input=exact_input, call_matches_v040=TRUE)
}
audit <- do.call(rbind,audit)
stopifnot(nrow(audit)==n_requests, all(vapply(split(audit$request_id,audit$specification_id),function(x) length(x)==49 && setequal(x,req$request_id),TRUE)))
write_csv(audit,file.path(WORK,"fit_input_audit.csv"))
write_json(list(version=as.character(packageVersion("scRoPE")), library=normalizePath(find.package("scRoPE")),
  release_commit=release$commit, source_tree=release$tree, package_dll=getLoadedDLLs()[["scRoPE"]][["path"]],
  installed_files_verified=nrow(installed), sealed_files_verified=nrow(seal), blocks=n_blocks, requests=n_requests,
  frozen_call=call_args, checked_utc=utc()),file.path(WORK,"FITTING_ENTRY.json"), auto_unbox=TRUE,pretty=TRUE)
fresh <- 0L
for (i in seq_len(nrow(reg))) {
  b <- readRDS(file.path(protocol, "design_blocks", paste0(reg$block_id[i], ".rds")))
  r <- readRDS(file.path(protocol, "responses", paste0(slug(b$cell_type), ".rds")))
  ii <- match(b$requests$gene, rownames(r$count))
  jj <- match(b$cell_ids, r$cell_ids)
  stopifnot(!anyNA(ii), !anyNA(jj), b$design_valid)
  y <- r$count[ii, jj, drop = FALSE]
  stopifnot(identical(colnames(y), b$cell_ids), identical(rownames(y), b$requests$gene))
  input_hash <- digest(list(y, b$donor_id, b$design, b$offset), algo = "sha256")
  p <- file.path(WORK, "checkpoints", paste0(b$block_id, "__auto.rds"))
  if (file.exists(p)) {
    verify_cp(p)
    saved <- readRDS(p)
    stopifnot(saved$input_sha256 == input_hash, identical(saved$call_args, call_args), saved$release_commit ==
      release$commit, is.na(saved$error), !is.null(saved$fit))
    message("VERIFIED SKIP ", b$block_id)
    next
  }
  started <- paste0(p, ".started.json")
  stopifnot(!file.exists(started))
  write_json(list(block_id = b$block_id, input_sha256 = input_hash, call_args = call_args, started_utc = utc()),
    started, auto_unbox = TRUE, pretty = TRUE)
  message("FIT ", i, "/", n_blocks, " ", b$block_id, " ", utc())
  warnings <- character()
  error <- NA_character_
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(withCallingHandlers(do.call(scrope, c(list(count = y, id = b$donor_id, pred = b$design,
    offset = b$offset), call_args)), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    error <<- conditionMessage(e)
    NULL
  })
  elapsed <- proc.time()[["elapsed"]] - t0
  write_new(list(block_id = b$block_id, specification_id = b$specification_id, input_sha256 = input_hash,
    fit = fit, warnings = warnings, error = error, call_args = call_args, elapsed = elapsed, completed_utc = utc(),
    release_commit = release$commit), p)
  message("SAVED ", b$block_id, " elapsed=", round(elapsed, 2), " error=", error)
  if (!is.na(error) || is.null(fit)) stop(paste("Block failed:",b$block_id,error))
  fresh <- fresh + 1L
  rm(fit, r, y)
  gc()
}
write_json(list(completed_utc = utc(), fit_calls = n_blocks, requests = n_requests,
  newly_fitted_blocks = fresh, verified_cached_blocks = nrow(reg) - fresh), file.path(WORK,
  "FITS_COMPLETE.json"), auto_unbox = TRUE, pretty = TRUE)
