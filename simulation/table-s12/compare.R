args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
out <- args[[1]]
read_result <- function(name) read.csv(file.path(out, name))
expected <- read.csv("reference/original-fits.csv")
actual <- read_result("fitted-contrasts.csv")
hashes <- read.csv("reference/hashes.csv")[c("rep", "input_sha256")]
stopifnot(identical(hashes, read_result("input-hashes.csv")), nrow(actual) == 1000L)
measure <- c("beta", "model_se", "robust_se", "model_p_value", "p_value")
flags <- setdiff(names(expected), measure)
stopifnot(identical(actual[flags], expected[flags]))
error <- vapply(measure, function(k) max(abs(actual[[k]] - expected[[k]])), 0.0)
stopifnot(all(is.finite(error)), all(error <= 1e-8),
          identical(readLines(file.path(out, "table-s12.tex")), readLines("reference/manuscript-table.tex")))
jsonlite::write_json(list(input_hashes = 500L, numeric_comparisons = 5000L,
  maximum_absolute_difference = as.list(error), printed_body_cells = 18L, status = "PASS"),
  file.path(out, "verification.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE)
message("All 500 inputs, 1,000 contrasts and 18 printed cells matched.")
