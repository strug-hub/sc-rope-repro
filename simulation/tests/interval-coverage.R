# Run with Rscript --vanilla tests/interval-coverage.R from the simulation/ directory.
source("R/study.R")

endpoints <- data.frame(
  case_id = "example", workflow = "JLN_PRIMARY", kind = "WALD", target = "z",
  test = "robust", truth = c(0, 0, 0, 0.5, 0.5, 1), estimation_only = FALSE,
  estimate = 0, se = 1, p = 0.5, available = TRUE,
  lower = c(-1, NA, 0.1, 0.1, 0.5, NA), upper = c(0, NA, 0.2, 0.2, 1, NA)
)

summary <- as.data.frame(summarize_study(endpoints))
summary <- summary[order(summary$truth), ]
stopifnot(identical(summary$interval_count, c(2L, 2L, 0L)),
          identical(summary$generative_coverage, c(0.5, 0.5, NA_real_)))
