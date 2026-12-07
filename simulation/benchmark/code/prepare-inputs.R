# Prepare the benchmark inputs without fitting any models.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
# Rscript on macOS can encode spaces in --file=, even when argv was quoted.
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
root <- dirname(normalizePath(script, mustWork = TRUE))
argv <- commandArgs(trailingOnly = TRUE)
if (length(argv) != 2L || !(argv[[1L]] %in% as.character(1:3)) || !nzchar(argv[[2L]]))
    stop("Usage: Rscript --vanilla prepare-inputs.R <1|2|3> <output-directory>")
replicate_id <- as.integer(argv[[1L]])
destination <- path.expand(argv[[2L]])
file_hash <- function(path) digest::digest(file = path, algo = "sha256")
content_hash <- function(object) {
    bytes <- serialize(object, NULL, version = 2, xdr = TRUE)
    digest::digest(bytes, algo = "sha256", serialize = FALSE)
}
panel_name <- sprintf("P%d", replicate_id)
reference <- jsonlite::read_json(file.path(root, "../panels/manifest.json"), simplifyVector = FALSE)[[panel_name]]
prepare <- function(out) {
    panel <- file.path(root, "../panels", paste0(panel_name, ".rds"))
    stopifnot(file_hash(panel) == reference$projection_sha256)
    input <- readRDS(panel)
    original <- input$original
    bound <- input$bound
    source_path <- file.path(root, "focused_generator.R")
    stopifnot(file_hash(source_path) == reference$source$generator)
    generator <- new.env(parent = globalenv())
    sys.source(source_path, generator)
    source_case <- original$provenance$source_record
    stopifnot(identical(source_case$panel_id, sprintf("GENES_20_P%d", replicate_id)), source_case$replicate == replicate_id,
              source_case$genes == 20L,
              source_case$donors == 100L, source_case$cells_per_donor == 400L)
    params <- list(id = source_case$panel_id, block = "RESOURCE", family = "BASE_GAMMA_GAMMA",
                   N = source_case$donors, C = source_case$cells_per_donor,
                   beta_z = 0, beta_x = 0, fc = 1, original = TRUE, lambda = 0,
                   v = 1, phi = 1, baseline = 1, latent_variance = 0, fixed_layout = TRUE,
                   resource_probe = source_case$panel_id)
    genes <- data.frame(gene_order = 1:96, gene_id = sprintf("G%03d_BENCH", 1:96),
                        gene_role = "independent_resource_gene", baseline_mean_multiplier = 1,
                        beta_x = 0, beta_z = 0, stringsAsFactors = FALSE)
    do.call(RNGkind, as.list(original$provenance$rng_kind))
    parent <- generator$v3f_gen_generate_bound(params, genes, bound$role_states, 12000000L,
        source_record = list(parent = source_case, generated_genes = 96L),
        execution_gate = function(q) identical(q$action, "draft_resource_extension") &&
            identical(q$input_id, bound$input_id) && identical(q$resource_probe_id, source_case$panel_id),
        action = "draft_resource_extension", include_support = FALSE)
    # R's normal variates can differ at machine precision across platforms.
    # All count-generating coefficients are zero. Every fit uses the saved predictors.
    max_x_delta <- max(abs(parent$pred[, "x"] - original$pred[, "x"]))
    replay <- list(count_first_20 = identical(parent$count[1:20, , drop = FALSE], original$count),
                   id = identical(parent$id, original$id),
                   design_names = identical(dimnames(parent$pred), dimnames(original$pred)),
                   intercept_and_z = identical(parent$pred[, c("(Intercept)", "z")],
                                               original$pred[, c("(Intercept)", "z")]),
                   x_within_roundoff = is.finite(max_x_delta) && max_x_delta <= 1e-12,
                   offset = identical(parent$offset, original$offset),
                   gene_metadata_first_20 = identical(parent$gene_metadata[1:20, ], original$gene_metadata))
    stopifnot(all(unlist(replay)), identical(dim(parent$count), c(96L, 40000L)),
              is.integer(parent$count), all(rowSums(parent$count) > 0))
    donors <- unique(parent$id)
    donor_number <- match(parent$id, donors)
    within_donor <- sequence(as.integer(table(factor(donor_number, levels = seq_along(donors)))))
    stopifnot(length(donors) == 100L, identical(donor_number, rep(1:100, each = 400L)))
    design <- data.frame(key = c("reference", "donors30", "cells40", "genes20"),
                         donors = c(100L, 30L, 100L, 100L), depth = c(400L, 400L, 40L, 400L),
                         targets = c(5L, 5L, 5L, 20L))
    save_input <- function(object, stem) {
        path <- file.path(out, paste0(stem, ".rds"))
        saveRDS(object, path, compress = TRUE, version = 3)
        saved <- readRDS(path)
        stopifnot(identical(saved, object),
                  identical(content_hash(saved), reference$xdr_v2_sha256[[stem]]))
        list(file = basename(path), sha256 = file_hash(path), rows = nrow(object$count),
             cells = ncol(object$count), donors = length(unique(object$id)),
             gene_ids = rownames(object$count))
    }
    artifacts <- list()
    methods <- c("JLN_PRIMARY", "CORRECTED_HL", "NEBULA_LN", "NEBULA_HL", "EDGER_QL")
    roles <- paste0("method.", methods)
    stopifnot(all(roles %in% names(bound$role_states)))
    method_rng <- setNames(bound$role_states[roles], methods)
    saveRDS(method_rng, file.path(out, "rng.rds"), version = 3)
    for (i in seq_len(nrow(design))) {
        s <- design[i, ]
        cells <- donor_number <= s$donors & within_donor <= s$depth
        selected <- seq_len(s$targets)
        args <- list(count = original$count[selected, cells, drop = FALSE],
                     id = as.character(original$id[cells]),
                     pred = original$pred[cells, , drop = FALSE],
                     offset = as.double(original$offset[cells]))
        stopifnot(all(table(args$id) == s$depth), length(unique(args$id)) == s$donors,
                  identical(rownames(args$pred), colnames(args$count)),
                  qr(args$pred)$rank == ncol(args$pred))
        key <- as.character(s$key)
        artifacts[[key]] <- save_input(args, key)
        edge_key <- if (key == "genes20") "reference-edger" else paste0(key, "-edger")
        pb <- list(count = parent$count[, cells, drop = FALSE], id = args$id,
                   z = as.numeric(args$pred[, "z"]))
        stopifnot(identical(pb$count[selected, , drop = FALSE], args$count),
                  identical(pb$id, args$id), identical(pb$z, as.numeric(args$pred[, "z"])))
        if (is.null(artifacts[[edge_key]])) artifacts[[edge_key]] <- save_input(pb, edge_key)
    }
    stopifnot(identical(content_hash(readRDS(file.path(out, "rng.rds"))), reference$xdr_v2_sha256$rng))
    audit <- list(replicate = replicate_id, parent = source_case, replay = replay,
                  generated_x_max_abs_delta = max_x_delta, prepared = artifacts)
    jsonlite::write_json(audit, file.path(out, "audit.json"), pretty = TRUE, auto_unbox = TRUE, digits = NA)
}

publish <- function(destination) {
    dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
    staged <- tempfile("prepare-benchmark-", tmpdir = dirname(destination))
    stopifnot(dir.create(staged))
    on.exit(unlink(staged, recursive = TRUE))
    prepare(staged)
    if (dir.exists(destination) && length(list.files(destination, all.files = TRUE, no.. = TRUE))) {
        files <- list.files(staged)
        for (file in files) {
            old <- file.path(destination, file)
            if (!file.exists(old) || file_hash(old) != file_hash(file.path(staged, file)))
                stop("Previously staged file missing or different: ", old)
        }
    } else {
        stopifnot(file.rename(staged, destination))
    }
    message("Verified ", panel_name, " and its nested workloads in ", destination)
}

publish(destination)
