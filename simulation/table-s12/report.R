# Rebuild each numerical body cell independently of the manuscript table.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
out <- normalizePath(args[[1L]])
fit_dir <- file.path(out, "fits")
files <- sprintf("rep%03d.rds", seq_len(500L))
stopifnot(setequal(list.files(fit_dir), files))
source("summarize-slopes.R")
columns <- c("coefficient", "beta", "model_se", "robust_se", "model_p_value", "p_value",
             "available", "model_available", "route", "source")
extract <- function(i) {
  capsule <- readRDS(file.path(fit_dir, files[i]))
  stopifnot(capsule$rep == i)
  ca <- capsule$result$public$coefficient_availability
  stopifnot(!anyDuplicated(ca$coefficient), all(c("z", "x") %in% ca$coefficient))
  both <- ca[match(c("z", "x"), ca$coefficient), columns, drop = FALSE]
  list(input_hash = capsule$input_sha256, public = cbind(rep = i, both), slopes = read_slopes(capsule))
}
records <- lapply(seq_len(500L), extract)
estimates <- do.call(rbind, lapply(records, `[[`, "slopes"))
rows <- do.call(rbind, lapply(records, `[[`, "public"))
rownames(rows) <- NULL
write.csv(rows, file.path(out, "fitted-contrasts.csv"), row.names = FALSE)

write.csv(data.frame(rep = seq_along(records), input_sha256 = vapply(records, `[[`, "", "input_hash")),
          file.path(out, "input-hashes.csv"), row.names = FALSE)

# Both groups have a direct effect of zero. The marginal log-mean in group z
# is 0.05*exp(1.5*z). The scientific slope for x is zero at each z.
result <- rbind(summarize_slope("z", 0.05 * expm1(1.5)), summarize_slope("x", 0))
stopifnot(all(result$replicates == 500L))
write.csv(result, file.path(out, "table-s12-numeric.csv"), row.names = FALSE)
f5 <- function(x) sprintf("%.5f", x)
math <- function(x) paste0("\\(", x, "\\)")
format_rows <- function(k) {
  a <- result[result$coefficient == k, ]
  pct <- function(k) sprintf("%d/500 (%.1f\\%%)", as.integer(k), 100 * k / 500)
  c(if (a[["marginal_contrast"]] == 0) "0" else f5(a[["marginal_contrast"]]),
    if (a[["mean_slope"]] < 0) math(f5(a[["mean_slope"]])) else f5(a[["mean_slope"]]),
    math(sprintf("(%.5f, %.5f)", a[["mc_lower"]], a[["mc_upper"]])),
    f5(a[["empirical_sd"]]), f5(a[["mean_model_se"]]), f5(a[["mean_robust_se"]]),
    pct(a[["model_reject_zero"]]), pct(a[["robust_reject_zero"]]), pct(a[["robust_cover_marginal"]]))
}
labels <- c("True marginal log contrast", "Mean fitted slope", "95\\% Monte Carlo interval for mean slope",
            "Empirical SD of fitted slopes", "Mean model-based standard error",
            "Mean donor-robust standard error", "Model-based test rejected zero",
            "Donor-robust test rejected zero", "Donor-robust 95\\% interval covered true contrast")
body <- paste(labels, format_rows("z"), format_rows("x"), sep = " & ")
body <- paste(body, "\\\\")
layout <- readLines("layout.tex", warn = FALSE)
at <- match("% GENERATED_ROWS", layout)
stopifnot(length(at) == 1L, !is.na(at))
writeLines(append(layout[-at], body, after = at - 1L), file.path(out, "table-s12.tex"))
message("Wrote Table S12 from 500 new fits.")
