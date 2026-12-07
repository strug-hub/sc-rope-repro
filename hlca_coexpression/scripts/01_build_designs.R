#!/usr/bin/env Rscript
script <- gsub("~+~", " ", sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())][1]), fixed = TRUE)
source(file.path(dirname(script), "lib/common.R"))
suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(rhdf5)
})
source(file.path(ROOT, "scripts/lib/design_helpers.R"))
source(file.path(ROOT, "scripts/lib/state_factors.R"))
verify_versions()
out <- file.path(WORK, "protocol")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (file.exists(file.path(out, "DESIGNS_COMPLETE.json"))) {
  existing <- read_json(file.path(out, "DESIGNS_COMPLETE.json"), simplifyVector = TRUE)
  if (existing$blocks != n_blocks) stop("Use a separate work directory for primary-only and full runs.")
  seal <- read.csv(file.path(out, "prepared_files.csv"))
  stopifnot(all(vapply(file.path(WORK, seal$file), sha, "") == seal$sha256))
  message("Verified existing prepared designs.")
  quit(status = 0)
}
stopifnot(length(list.files(out, all.files = FALSE)) == 0)
prep <- file.path(WORK, "prepared")
receipt <- read_json(file.path(prep, "PREPARED.json"), simplifyVector = TRUE)
stopifnot(all(vapply(file.path(prep, names(receipt$output_sha256)), sha, "") == receipt$output_sha256))
meta <- read.csv(gzfile(file.path(prep, "cells.csv.gz")), stringsAsFactors = FALSE, check.names = FALSE,
  na.strings = "")
fm <- read.csv(gzfile(file.path(prep, "features.csv.gz")), stringsAsFactors = FALSE, check.names = FALSE)
p <- file.path(prep, "counts.h5")
counts <- new("dgCMatrix", Dim = as.integer(h5read(p, "dim")), p = as.integer(h5read(p, "p")), i = as.integer(h5read(p,
  "i")), x = as.numeric(h5read(p, "x")), Dimnames = list(fm$count_row_id, meta$cell_id))
validObject(counts)
stopifnot(nrow(counts) == 27614, ncol(counts) == 250149, length(unique(meta$donor_id)) == 102)
rownames(meta) <- meta$cell_id
meta$sex <- factor(meta$sex, levels = c("female", "male", "unknown"))
sce <- SingleCellExperiment(assays = list(), rowData = S4Vectors::DataFrame(feature_name = fm$feature_name,
  row.names = fm$count_row_id), colData = S4Vectors::DataFrame(meta, row.names = meta$cell_id))
canonical <- list(dim = dim(counts), i = counts@i, p = counts@p, x = counts@x, rows = rownames(counts),
  cells = colnames(counts))
expected <- read_json(file.path(ROOT, "expected/input_semantics.json"), simplifyVector = TRUE)
observed <- digest(canonical, algo = "sha256")
stopifnot(observed == expected$count_content_sha256)
write_json(list(count_content_sha256 = observed, cell_count = ncol(counts), gene_count = nrow(counts),
  donors = 102), file.path(out, "input_semantics.json"), auto_unbox = TRUE, pretty = TRUE)
rm(canonical)
gc()
cfg_analysis <- read_json(file.path(ROOT, "config/analysis.json"), simplifyVector = FALSE)
# yaml-compatible scalar/vector conversion preserves the original helper contract.
cfg_analysis$columns <- lapply(cfg_analysis$columns, as.character)
cfg_analysis$transformations$scale_factor <- as.numeric(cfg_analysis$transformations$scale_factor)
req <- read.csv(file.path(ROOT, "config/requests_49.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(req) == 49, !anyDuplicated(req$request_id))
fmap <- hs_feature_map(sce)
stopifnot(identical(fmap$count_row_id[req$count_row_index], req$count_row_id), identical(fmap$gene[req$count_row_index],
  req$gene))
# Independently verify the historical expression screen without changing the frozen 49 requests or
# their multiplicity family. No excluded pair is fitted.
reference_screen <- read.csv(file.path(ROOT, "expected/eligibility_130.csv"), stringsAsFactors = FALSE)
elig <- reference_screen[, c("cell_type", "gene", "feature_id")]
donors_per_type <- vapply(split(meta$donor_id, meta$cell_type), function(x) length(unique(x)), 0L)
top_types <- names(sort(donors_per_type, decreasing = TRUE))[seq_len(10)]
stopifnot(setequal(top_types, unique(elig$cell_type)), sum(meta$cell_type %in% top_types) == 240643L)
cftr_row <- which(fmap$gene == "CFTR")
stopifnot(length(cftr_row) == 1)
for (k in seq_len(nrow(elig))) {
  ix <- which(meta$cell_type == elig$cell_type[k])
  g <- match(elig$feature_id[k], fmap$count_row_id)
  nn <- sum(counts[g, ix] > 0)
  cc <- sum(counts[cftr_row, ix] > 0)
  nc <- length(ix)
  gene_pass <- nn / nc > 0.05
  cftr_pass <- cc / nc > 0.05
  elig$n_cells[k] <- nc
  elig$n_donors[k] <- length(unique(meta$donor_id[ix]))
  elig$modifier_nonzero_cells[k] <- nn
  elig$cftr_nonzero_cells[k] <- cc
  elig$modifier_pct_raw[k] <- 100 * nn / nc
  elig$cftr_pct_raw[k] <- 100 * cc / nc
  elig$in_fixed49[k] <- gene_pass && cftr_pass
  elig$primary_exclusion_reason[k] <- if (gene_pass && cftr_pass) "expression_passing_fixed_family" else
    if (!gene_pass && !cftr_pass) "CFTR_and_modifier_at_or_below_5pct" else
      if (!gene_pass) "modifier_at_or_below_5pct" else "CFTR_at_or_below_5pct"
}
stopifnot(sum(elig$in_fixed49) == 49, nrow(elig) == 130,
  isTRUE(all.equal(elig, reference_screen, tolerance = 1e-12)),
  setequal(paste(req$cell_type, req$gene), paste(elig$cell_type[elig$in_fixed49], elig$gene[elig$in_fixed49])))
write_csv(elig, file.path(out, "eligibility_130.csv"))
libs <- as.numeric(Matrix::colSums(counts))
registry <- list()
checks <- list()
blocks <- list()
dir.create(file.path(out, "design_blocks"))
dir.create(file.path(out, "responses"))
dir.create(file.path(out, "state"))
audit <- function(b) {
  z <- hs_check_design(b$design)
  stopifnot(z$valid, b$informative)
  b$design_valid <- TRUE
  b$design_ncol <- z$n_columns
  b$design_rank <- z$rank
  b$design_full_rank <- z$full_rank
  b$condition_number <- z$condition_number
  b$condition_valid <- z$condition_valid
  b$n_cells <- length(b$cell_ids)
  b$n_donors <- length(unique(b$donor_id))
  b$predictor_iqr <- IQR(b$predictor)
  b$design_matrix_sha256 <- digest(b$design, algo = "sha256")
  b
}
register <- function(b) {
  b <- audit(b)
  write_new(b, file.path(out, "design_blocks", paste0(b$block_id, ".rds")))
  blocks[[b$block_id]] <<- b
  registry[[length(registry) + 1L]] <<- data.frame(block_id = b$block_id, specification_id = b$specification_id,
    cell_type = b$cell_type, n_requests = nrow(b$requests), n_cells = b$n_cells, n_donors = b$n_donors,
    n_columns = ncol(b$design), design_sha256 = b$design_matrix_sha256)
  b
}
cts <- unique(req$cell_type)
for (k in seq_along(cts)) {
  ct <- cts[k]
  message("DESIGNS ", ct)
  for (s in intersect(specs, c("R0_reference", "R1_dataset", "R2_quality", "R4_log_cftr"))) {
    j <- match(s, c("R0_reference", "R1_dataset", "R2_quality", "R3_fine_state", "R4_log_cftr"))
    id <- sprintf("B%02d_%s_%s", (j - 1) * 6 + k, slug(s), slug(ct))
    b <- hs_build_block(cfg_analysis, sce, counts, libs, req, id, s, ct)
    b$design_repaired <- FALSE
    if (s == "R1_dataset" && !b$design_valid) {
      stopifnot(ct == "epithelial cell of alveolus of lung")
      x <- b$design
      reg <- match("anatomical_region_ccf_score", colnames(x))
      z <- x[, -reg, drop = FALSE]
      nuis <- z[, colnames(z) != b$predictor_term, drop = FALSE]
      stopifnot(max(abs(qr.resid(qr(nuis), x[, reg]))) < 1e-08, qr(z)$rank == ncol(z), qr(cbind(z,
        x))$rank == ncol(z))
      b$design <- z
      b$design_repaired <- TRUE
      b$local_failure_reason <- NA_character_
    }
    b <- register(b)
    if (s == "R0_reference") {
      base <- b
      y <- counts[b$requests$count_row_index, b$cell_indices, drop = FALSE]
      rownames(y) <- b$requests$gene
      write_new(list(count = y, cell_ids = b$cell_ids), file.path(out, "responses", paste0(slug(ct),
        ".rds")))
    }
  }
  if (!full_run) next
  b <- base
  pc <- build_state_factors(counts, fmap, b, unlist(cfg_analysis$state$exclude_symbols), file.path(out,
    "state", slug(ct)))
  v <- b
  v$block_id <- paste0("R5_state_", slug(ct))
  v$specification_id <- "R5_state"
  v$specification_role <- "expression-PC sensitivity"
  v$design <- cbind(b$design, pc$scores)
  register(v)
  smoke <- as.character(meta$smoking_status[b$cell_indices])
  bydon <- split(smoke, b$donor_id)
  lev <- unlist(cfg_analysis$smoking$levels)
  okdon <- names(bydon)[vapply(bydon, function(v) all(!is.na(v)) && length(unique(v)) == 1 && all(v %in%
    lev), TRUE)]
  take <- b$donor_id %in% okdon
  sm <- b
  for (n in c("cell_indices", "cell_ids", "donor_id", "offset", "predictor")) sm[[n]] <- b[[n]][take]
  sm$predictor <- hs_donor_center(sm$predictor, sm$donor_id)
  sm$design <- b$design[take, , drop = FALSE]
  sm$design[, sm$predictor_term] <- sm$predictor
  sm$block_id <- paste0("S0_smoking_reference_", slug(ct))
  sm$specification_id <- "S0_smoking_reference"
  sm$specification_role <- "smoking-known matched reference"
  register(sm)
  f <- factor(smoke[take], levels = lev)
  stopifnot(all(vapply(lev, function(v) length(unique(sm$donor_id[f == v])), 0L) >= 3))
  zz <- model.matrix(~f)[, -1, drop = FALSE]
  colnames(zz) <- paste0("smoking_", lev[-1])
  sm$design <- cbind(sm$design, zz)
  sm$block_id <- paste0("S1_smoking_adjusted_", slug(ct))
  sm$specification_id <- "S1_smoking_adjusted"
  sm$specification_role <- "matched measured-smoking adjustment"
  register(sm)
  rm(pc)
  gc()
}
reg <- do.call(rbind, registry)
stopifnot(nrow(reg) == n_blocks, sum(reg$n_requests) == n_requests)
write_csv(reg, file.path(out, "block_registry.csv"))
support <- list()
for (s in intersect(specs, c("R0_reference", "S0_smoking_reference"))) {
  b <- blocks[[reg$block_id[reg$cell_type == "ionocyte" & reg$specification_id == s]]]
  nc <- table(b$donor_id)
  vary <- vapply(split(b$predictor, b$donor_id), function(v) diff(range(v)) > 0, TRUE)
  for (g in c("CFTR", "MUC5B", "NHERF2")) {
    y <- as.numeric(counts[which(fmap$gene == g), b$cell_indices])
    nz <- tapply(y > 0, b$donor_id, sum)
    support[[paste(s, g)]] <- data.frame(specification_id = s, gene = g, cells = length(y), donors = length(nc),
      positive_cells = sum(y > 0), donors_with_positive_counts = sum(nz > 0), total_counts = sum(y),
      zero_fraction = mean(y == 0), median_cells_per_donor = median(nc), min_cells_per_donor = min(nc),
      max_cells_per_donor = max(nc), donors_with_at_most_5_cells = sum(nc <= 5), median_positive_cells_per_donor = median(nz),
      donors_with_1_to_5_positive_cells = sum(nz >= 1 & nz <= 5), donors_with_predictor_variation = sum(vary))
  }
}
write_csv(do.call(rbind, support), file.path(out, "ionocyte_support.csv"))
expected_design <- read.csv(file.path(ROOT, "expected/design_semantics.csv"))
for (i in seq_len(nrow(reg))) {
  b <- blocks[[reg$block_id[i]]]
  e <- expected_design[match(b$block_id, expected_design$block_id), ]
  # All inputs other than tiny serialization/roundoff differences must match.
  checks[[i]] <- data.frame(block_id = b$block_id, cell_ids_equal = digest(b$cell_ids, algo = "sha256") ==
    e$cell_ids_sha256, donors_equal = digest(b$donor_id, algo = "sha256") == e$donors_sha256, offset_equal = digest(b$offset,
    algo = "sha256") == e$offset_sha256, design_equal = b$design_matrix_sha256 == e$design_sha256)
}
ch <- do.call(rbind, checks)
write_csv(ch, file.path(out, "design_reference_checks.csv"))
stopifnot(all(ch$cell_ids_equal), all(ch$donors_equal), all(ch$offset_equal))
# Exact design hashes are reported; scientific parity is also checked against aggregate fitted
# outputs. Never replace rebuilt matrices with archived matrices.
paths <- list.files(out, recursive = TRUE, full.names = TRUE)
paths <- paths[file.info(paths)$isdir %in% FALSE]
seal <- data.frame(file = substring(paths, nchar(WORK) + 2), sha256 = vapply(paths, sha, ""))
write_csv(seal, file.path(out, "prepared_files.csv"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
write_json(list(completed_utc = utc(), blocks = n_blocks, requests = n_requests, exact_design_hashes = sum(ch$design_equal),
  all_cell_donor_offset_hashes_equal = TRUE), file.path(out, "DESIGNS_COMPLETE.json"), pretty = TRUE,
  auto_unbox = TRUE)
