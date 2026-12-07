# Additive native-route view; covariance, convergence and tail checks unchanged.
combined_extract_nebula <- function(fit, spec, context) {
  out <- v3fx_new(spec); out$attempted <- TRUE
  item <- v3fx_row(fit$summary, context$focal_gene); row <- item$row; i <- item$index
  expected <- if (identical(spec$method_route, "NEBULA_LN_MODEL_WALD")) "NBGMM (LN)" else "NBGMM (HL)"
  out$returned_algorithm <- as.character(fit$algorithm[[i]])
  allowed <- if (identical(spec$method_route,"NEBULA_LN_MODEL_WALD")) c("NBGMM (LN)","NBGMM (LN+HL)") else "NBGMM (HL)"
  if (!out$returned_algorithm %in% allowed) return(list(request =
    v3fx_fail(out, "ROUTE_MISMATCH", "route", "nebula_returned_algorithm_mismatch"), diagnostic = NULL))
  code <- fit$convergence[[i]]
  point <- v3fx_finite(code) && code == trunc(code) && code %in% c(-10, 0, 1)
  out$optimizer_accepted <- point
  beta <- v3fx_num(row, paste0("logFC_", spec$target)); se <- v3fx_num(row, paste0("se_", spec$target))
  tail <- v3fx_num(row, paste0("p_", spec$target))
  cols <- context$design_columns; p <- length(cols)
  names_cov <- paste0("cov_", seq_len(p * (p + 1L) / 2L))
  v3fx_assert(is.data.frame(fit$covariance) && all(names_cov %in% names(fit$covariance)) &&
    nrow(fit$covariance) == nrow(fit$summary), "nebula_covariance_schema")
  values <- as.numeric(unlist(fit$covariance[i, names_cov, drop = FALSE], use.names = FALSE))
  v3fx_assert(is.data.frame(fit$overdispersion) && all(c("Subject", "Cell") %in% names(fit$overdispersion)) &&
    nrow(fit$overdispersion) == nrow(fit$summary), "nebula_dispersion_schema")
  dispersion_ok <- v3fx_finite(fit$overdispersion$Subject[[i]]) && v3fx_finite(fit$overdispersion$Cell[[i]])
  covariance <- matrix(0, p, p); covariance[lower.tri(covariance, diag = TRUE)] <- values
  covariance <- covariance + t(covariance) - diag(diag(covariance))
  eig <- if (all(is.finite(covariance))) eigen(covariance, symmetric = TRUE, only.values = TRUE)$values else NA_real_
  j <- match(spec$target, cols); variance <- covariance[j, j]
  covariance_ok <- dispersion_ok && all(is.finite(values)) && all(is.finite(eig)) &&
    min(eig) >= -sqrt(.Machine$double.eps) * max(1, max(abs(diag(covariance)))) &&
    v3fx_finite(variance) && variance > 0 && v3fx_close(se^2, variance, 1e-7)
  statistic <- if (v3fx_finite(beta) && v3fx_finite(variance) && variance > 0) beta^2 / variance else NULL
  list(request = v3fx_wald(out, spec, beta, se, statistic, tail, point, point && covariance_ok,
    TRUE, v3fx_root(context), "nebula_point_covariance_or_tail_unavailable", 1e-7), diagnostic = NULL)
}
