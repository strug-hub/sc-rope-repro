# Adapted from the frozen HLCA sensitivity implementation; GPL-2.0.
hs_abort <- function(...) {
  stop(paste0(...), call. = FALSE)
}

hs_assert <- function(ok, ...) {
  if (!isTRUE(ok)) hs_abort(...)
  invisible(TRUE)
}

hs_sha256_file <- function(path) {
  hs_assert(file.exists(path), "Missing file for SHA-256: ", path)
  unname(digest::digest(path, algo = "sha256", file = TRUE, serialize = FALSE))
}

hs_atomic_write_csv <- function(x, path, na = "") {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = paste0(".", basename(path), "."), tmpdir = dirname(path))
  utils::write.csv(x, tmp, row.names = FALSE, na = na, quote = TRUE)
  hs_assert(file.rename(tmp, path), "Atomic CSV rename failed for: ", path)
  invisible(path)
}

hs_atomic_write_lines <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = paste0(".", basename(path), "."), tmpdir = dirname(path))
  writeLines(x, tmp, useBytes = TRUE)
  hs_assert(file.rename(tmp, path), "Atomic text rename failed for: ", path)
  invisible(path)
}

hs_atomic_save_rds <- function(x, path, compress = TRUE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = paste0(".", basename(path), "."), tmpdir = dirname(path))
  saveRDS(x, tmp, compress = compress, version = 3)
  hs_assert(file.rename(tmp, path), "Atomic RDS rename failed for: ", path)
  invisible(path)
}

hs_write_immutable_rds <- function(x, path, compress = TRUE) {
  hs_assert(!file.exists(path), "Refusing to overwrite immutable RDS: ", path)
  hs_atomic_save_rds(x, path, compress = compress)
  sha <- hs_sha256_file(path)
  sha_path <- paste0(path, ".sha256")
  hs_assert(!file.exists(sha_path), "Refusing to overwrite checkpoint checksum: ", sha_path)
  hs_atomic_write_lines(paste(sha, basename(path)), sha_path)
  invisible(sha)
}

hs_verify_sidecar <- function(path) {
  sidecar <- paste0(path, ".sha256")
  hs_assert(file.exists(path), "Missing immutable artifact: ", path)
  hs_assert(file.exists(sidecar), "Missing checksum sidecar: ", sidecar)
  fields <- strsplit(trimws(readLines(sidecar, warn = FALSE)[[1L]]), "[[:space:]]+")[[1L]]
  hs_assert(length(fields) >= 2L, "Malformed checksum sidecar: ", sidecar)
  hs_assert(identical(fields[[1L]], hs_sha256_file(path)), "Checksum mismatch: ", path)
  invisible(TRUE)
}

hs_c_sort <- function(x) {
  old <- Sys.getlocale("LC_COLLATE")
  on.exit(suppressWarnings(Sys.setlocale("LC_COLLATE", old)), add = TRUE)
  suppressWarnings(Sys.setlocale("LC_COLLATE", "C"))
  sort(unique(enc2utf8(as.character(x))), method = "radix", na.last = NA)
}

hs_donor_center <- function(x, donor_id) {
  hs_assert(length(x) == length(donor_id), "Centering inputs are not aligned.")
  hs_assert(!anyNA(x) && all(is.finite(x)), "Centering variable is not complete and finite.")
  hs_assert(!anyNA(donor_id), "Donor IDs contain missing values.")
  x - ave(x, as.character(donor_id), FUN = mean)
}

hs_quality_transform <- function(detected, mito_percent, donor_id) {
  detected_centered <- hs_donor_center(log1p(as.numeric(detected)), donor_id)
  mito_centered <- hs_donor_center(as.numeric(mito_percent), donor_id)
  detected_sd <- stats::sd(detected_centered)
  mito_sd <- stats::sd(mito_centered)
  hs_assert(is.finite(detected_sd) && detected_sd > 0,
            "Centered log1p detected-gene count has nonpositive SD.")
  hs_assert(is.finite(mito_sd) && mito_sd > 0,
            "Centered mitochondrial percentage has nonpositive SD.")
  list(
    detected_scaled = detected_centered / detected_sd,
    mito_scaled = mito_centered / mito_sd,
    detected_centered_sd = detected_sd,
    mito_centered_sd = mito_sd
  )
}

hs_check_design <- function(design, max_condition_number = 1e8) {
  complete <- !is.null(design) && is.matrix(design) &&
    !anyNA(design) && all(is.finite(design))
  rank <- if (complete) qr(design)$rank else NA_integer_
  n_columns <- if (!is.null(design) && length(dim(design)) == 2L) {
    ncol(design)
  } else {
    NA_integer_
  }
  full_rank <- complete && rank == n_columns
  condition_number <- if (complete) {
    tryCatch(as.numeric(kappa(design, exact = TRUE)), error = function(e) Inf)
  } else {
    NA_real_
  }
  condition_valid <- is.finite(condition_number) &&
    condition_number <= as.numeric(max_condition_number)
  list(
    complete = complete,
    rank = rank,
    n_columns = n_columns,
    full_rank = full_rank,
    condition_number = condition_number,
    condition_valid = condition_valid,
    valid = complete && full_rank && condition_valid
  )
}

hs_feature_map <- function(sce) {
  feature <- as.character(SummarizedExperiment::rowData(sce)$feature_name)
  data.frame(
    count_row_index = seq_along(feature),
    count_row_id = rownames(sce),
    gene = feature,
    stringsAsFactors = FALSE
  )
}

hs_factor_support <- function(values, donor_id, factor_name, reference_level,
                              block_id, specification_id, cell_type,
                              sparse_min_donors = 3L) {
  lev <- if (is.factor(values)) levels(droplevels(values)) else hs_c_sort(values)
  values <- as.character(values)
  rows <- lapply(lev, function(level) {
    take <- values == level
    donors <- unique(as.character(donor_id[take]))
    data.frame(
      block_id = block_id,
      specification_id = specification_id,
      cell_type = cell_type,
      factor = factor_name,
      level = level,
      reference_level = identical(level, reference_level),
      n_cells = sum(take),
      n_donors = length(donors),
      sparse_support = length(donors) < sparse_min_donors,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

hs_spec_by_id <- function(cfg, specification_id) {
  hit <- which(vapply(cfg$specifications, function(x) identical(x$id, specification_id), logical(1)))
  hs_assert(length(hit) == 1L, "Unknown or duplicated specification: ", specification_id)
  cfg$specifications[[hit]]
}

hs_build_block <- function(cfg, sce, counts, library_size, request_manifest,
                           block_id, specification_id, cell_type) {
  spec <- hs_spec_by_id(cfg, specification_id)
  cd <- as.data.frame(SummarizedExperiment::colData(sce))
  cell_col <- cfg$columns$cell_type
  donor_col <- cfg$columns$donor_id
  idx0 <- which(as.character(cd[[cell_col]]) == cell_type)
  hs_assert(length(idx0) > 0L, "No cells for requested cell type: ", cell_type)
  donor0 <- as.character(cd[[donor_col]][idx0])
  ord <- order(donor0, method = "radix")
  idx <- idx0[ord]
  meta <- cd[idx, , drop = FALSE]
  donor <- as.character(meta[[donor_col]])
  offset <- as.numeric(library_size[idx])
  hs_assert(length(offset) == length(idx) && all(is.finite(offset)) && all(offset > 0),
            "Library-size offset is not aligned, finite, and positive.")

  fmap <- hs_feature_map(sce)
  cftr_idx <- fmap$count_row_index[fmap$gene == cfg$transformations$target_gene]
  hs_assert(length(cftr_idx) == 1L, "CFTR row is not unique.")
  cftr_count <- as.numeric(counts[cftr_idx, idx])
  cftr_rate <- cfg$transformations$scale_factor * cftr_count / offset
  predictor_term <- if (identical(spec$predictor, "log1p_cftr_rate")) {
    "CFTR_log1p_centered"
  } else {
    "CFTR_centered"
  }
  predictor_raw <- if (identical(spec$predictor, "log1p_cftr_rate")) log1p(cftr_rate) else cftr_rate
  predictor <- hs_donor_center(predictor_raw, donor)

  region_col <- cfg$columns$anatomical_region_score
  sex_col <- cfg$columns$sex
  sex_observed <- unique(as.character(meta[[sex_col]]))
  configured_sex <- unlist(cfg$factor_coding$sex_levels)
  hs_assert(all(sex_observed %in% configured_sex),
            "Observed sex level is absent from frozen historical levels in ", cell_type, ".")
  sex_levels <- configured_sex[configured_sex %in% sex_observed]
  sex <- factor(as.character(meta[[sex_col]]), levels = sex_levels)
  sex_estimable <- length(sex_levels) >= 2L &&
    identical(sex_levels[[1L]], cfg$factor_coding$sex_reference)

  design_data <- data.frame(
    anatomical_region_ccf_score = as.numeric(meta[[region_col]]),
    sex = sex,
    stringsAsFactors = FALSE
  )
  design_data[[predictor_term]] <- predictor
  design_data <- design_data[, c(predictor_term, "anatomical_region_ccf_score", "sex"), drop = FALSE]
  formula_terms <- c(predictor_term, "anatomical_region_ccf_score", "sex")
  support <- hs_factor_support(
    sex, donor, "sex", cfg$factor_coding$sex_reference,
    block_id, specification_id, cell_type,
    cfg$factor_coding$sparse_support_min_donors
  )
  quality_sd <- c(detected_centered_sd = NA_real_, mito_centered_sd = NA_real_)
  informative <- TRUE
  numerically_valid <- sex_estimable
  local_reason <- if (sex_estimable) {
    NA_character_
  } else {
    paste0(
      "sex_factor_not_estimable_with_reference_",
      cfg$factor_coding$sex_reference,
      ":observed_levels=",
      paste(sex_levels, collapse = "|")
    )
  }
  factor_levels_record <- list(sex = levels(sex))

  if (identical(specification_id, "R1_dataset")) {
    dataset_col <- cfg$columns$dataset
    dataset_levels <- hs_c_sort(meta[[dataset_col]])
    dataset <- factor(as.character(meta[[dataset_col]]), levels = dataset_levels)
    design_data$dataset <- dataset
    formula_terms <- c(formula_terms, "dataset")
    factor_levels_record$dataset <- dataset_levels
    support <- rbind(
      support,
      hs_factor_support(
        dataset, donor, "dataset", dataset_levels[[1L]],
        block_id, specification_id, cell_type,
        cfg$factor_coding$sparse_support_min_donors
      )
    )
  } else if (identical(specification_id, "R2_quality")) {
    qt <- tryCatch(
      hs_quality_transform(
        meta[[cfg$columns$detected_genes]],
        meta[[cfg$columns$mitochondrial_percent]],
        donor
      ),
      error = function(e) {
        numerically_valid <<- FALSE
        local_reason <<- paste0("quality_transform_invalid:", conditionMessage(e))
        NULL
      }
    )
    if (!is.null(qt)) {
      design_data$quality_log1p_detected_centered_scaled <- qt$detected_scaled
      design_data$quality_mito_percent_centered_scaled <- qt$mito_scaled
      formula_terms <- c(
        formula_terms,
        "quality_log1p_detected_centered_scaled",
        "quality_mito_percent_centered_scaled"
      )
      quality_sd <- c(
        detected_centered_sd = qt$detected_centered_sd,
        mito_centered_sd = qt$mito_centered_sd
      )
    }
  } else if (identical(specification_id, "R3_fine_state")) {
    state_col <- cfg$columns$fine_state
    state_levels <- hs_c_sort(meta[[state_col]])
    fine_state <- factor(as.character(meta[[state_col]]), levels = state_levels)
    design_data$ann_finest_level <- fine_state
    formula_terms <- c(formula_terms, "ann_finest_level")
    factor_levels_record$ann_finest_level <- state_levels
    state_support <- hs_factor_support(
      fine_state, donor, "ann_finest_level", state_levels[[1L]],
      block_id, specification_id, cell_type,
      cfg$factor_coding$sparse_support_min_donors
    )
    support <- rbind(support, state_support)
    supported <- sum(state_support$n_donors >= cfg$factor_coding$sparse_support_min_donors)
    informative <- supported >= cfg$factor_coding$fine_state_min_supported_levels
    if (!informative) {
      local_reason <- paste0(
        "not_informative_fewer_than_",
        cfg$factor_coding$fine_state_min_supported_levels,
        "_fine_state_levels_with_at_least_",
        cfg$factor_coding$sparse_support_min_donors,
        "_donors"
      )
    }
  }

  design <- NULL
  design_error <- NULL
  if (informative && numerically_valid) {
    design <- tryCatch(
      {
        factor_names <- names(design_data)[vapply(design_data, is.factor, logical(1))]
        contrasts_arg <- setNames(lapply(factor_names, function(name) {
          stats::contr.treatment(levels(design_data[[name]]), base = 1L)
        }), factor_names)
        stats::model.matrix(
          stats::reformulate(formula_terms),
          data = design_data,
          contrasts.arg = contrasts_arg
        )
      },
      error = function(e) {
        design_error <<- conditionMessage(e)
        NULL
      }
    )
  }
  design_check <- hs_check_design(
    design,
    max_condition_number = cfg$design_gates$max_condition_number
  )
  design_complete <- design_check$complete
  design_rank <- design_check$rank
  design_ncol <- design_check$n_columns
  full_rank <- design_check$full_rank
  condition_number <- design_check$condition_number
  condition_valid <- design_check$condition_valid
  design_valid <- informative && numerically_valid && design_check$valid
  if (informative && !design_valid && is.na(local_reason)) {
    local_reason <- if (!is.null(design_error)) {
      paste0("design_matrix_error:", design_error)
    } else if (!design_complete) {
      "design_not_complete_or_nonfinite"
    } else if (!full_rank) {
      paste0("design_rank_deficient_rank_", design_rank, "_of_", design_ncol)
    } else {
      paste0("design_condition_number_exceeds_", format(cfg$design_gates$max_condition_number, scientific = TRUE))
    }
  }
  design_matrix_sha256 <- if (!is.null(design)) {
    digest::digest(design, algo = "sha256", serialize = TRUE)
  } else {
    NA_character_
  }
  sparse_levels <- support[support$sparse_support, , drop = FALSE]
  sparse_warning <- if (nrow(sparse_levels)) {
    paste(paste0(sparse_levels$factor, "=", sparse_levels$level,
                 "(", sparse_levels$n_donors, " donors)"), collapse = "; ")
  } else {
    NA_character_
  }

  requests <- request_manifest[request_manifest$cell_type == cell_type, , drop = FALSE]
  hs_assert(nrow(requests) > 0L, "No manifest requests for block cell type.")
  list(
    block_id = block_id,
    specification_id = specification_id,
    specification_role = spec$role,
    cell_type = cell_type,
    requests = requests,
    cell_indices = idx,
    cell_ids = colnames(counts)[idx],
    donor_id = donor,
    offset = offset,
    predictor_term = predictor_term,
    predictor_definition = if (identical(spec$predictor, "log1p_cftr_rate")) {
      cfg$transformations$log_predictor
    } else {
      cfg$transformations$reference_predictor
    },
    predictor = predictor,
    predictor_iqr = as.numeric(stats::IQR(predictor, na.rm = FALSE, type = 7)),
    design = design,
    design_matrix_sha256 = design_matrix_sha256,
    design_ncol = design_ncol,
    design_rank = design_rank,
    design_full_rank = full_rank,
    condition_number = condition_number,
    condition_valid = condition_valid,
    design_valid = design_valid,
    informative = informative,
    local_failure_reason = local_reason,
    factor_support = support,
    factor_support_warning = sparse_warning,
    factor_levels = factor_levels_record,
    quality_sd = quality_sd,
    n_cells = length(idx),
    n_donors = length(unique(donor)),
    cftr_zero_cells = sum(cftr_count == 0),
    cftr_nonzero_cells = sum(cftr_count > 0)
  )
}

