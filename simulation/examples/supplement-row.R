# Turn one fresh JLN summary into a Table S2 row and a Figure S2B point.
# Run from the simulation/ directory with the two paths in docs/from-fits-to-displays.md.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript supplement-row.R FIT_DIRECTORY NEW_DISPLAY_DIRECTORY")

results <- read.csv(file.path(args[1], "summary.csv"))
case <- "EXT26_NEXT_GAMMA_BOTH_MEDIUM_MP_N200_NULL"
donor <- subset(results, case_id == case & workflow == "JLN_PRIMARY" &
                kind == "WALD" & target == "z" & !estimation_only)
model <- subset(donor, test == "model")
robust <- subset(donor, test == "robust")
stopifnot(nrow(model) == 1L, nrow(robust) == 1L, robust$truth == 0,
          model$requested == robust$requested, model$estimates == robust$estimates,
          model$mean_estimate == robust$mean_estimate,
          model$empirical_sd == robust$empirical_sd, robust$empirical_sd > 0)

# Table S2 uses one estimate per fit and two ways of calculating uncertainty.
row <- data.frame(
  donors = 200L, fold_change = exp(robust$truth),
  mean_estimate = robust$mean_estimate, empirical_sd = robust$empirical_sd,
  model_mean_se_over_sd = model$mean_se / model$empirical_sd,
  robust_mean_se_over_sd = robust$mean_se / robust$empirical_sd,
  model_coverage_pct = 100 * model$generative_coverage,
  robust_coverage_pct = 100 * robust$generative_coverage,
  model_rejection_pct = 100 * model$rejection_fraction,
  robust_rejection_pct = 100 * robust$rejection_fraction
)

# Figure S2B uses the robust rejection fraction and a pointwise 95% Wilson interval.
n <- robust$available
k <- robust$rejected
stopifnot(n > 0)
p <- k / n
z <- qnorm(0.975)
center <- (k + z^2 / 2) / (n + z^2)
radius <- z * sqrt(n * p * (1 - p) + z^2 / 4) / (n + z^2)
point <- data.frame(
  case_id = case, target_coordinate = "z", method_route = "JLN_WALD_ROBUST",
  valid_tests = n, reject_p_lt_0p05 = k, rejection_probability = p,
  wilson_95_low = max(0, center - radius), wilson_95_high = min(1, center + radius)
)

out <- args[2]
if (file.exists(out) || !dir.create(out, recursive = TRUE)) stop("Choose a new display directory")
write.csv(row, file.path(out, "table-s2-row.csv"), row.names = FALSE)
write.csv(point, file.path(out, "figure-s2b-point.csv"), row.names = FALSE)
pdf(file.path(out, "figure-s2b-point.pdf"), width = 6, height = 2.6)
par(mar = c(3.5, 1, 3.5, 1))
plot(100 * p, 1, type = "n", xlim = c(0, 100), ylim = c(0.8, 1.2), yaxt = "n",
     ylab = "", xlab = "Donor null rejection (%)", main = "Figure S2B, robust JLN")
mtext(sprintf("Hidden donor and cell variation, 200 donors, %d/%d valid tests rejected", k, n))
abline(v = 5, lty = 2, col = "grey55")
segments(100 * point$wilson_95_low, 1, 100 * point$wilson_95_high, 1, lwd = 2)
points(100 * p, 1, pch = 19)
invisible(dev.off())
