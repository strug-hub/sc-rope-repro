# SPDX-License-Identifier: GPL-2.0-only
# Adapted from simulate_and_compare() in the original sc-RoPE simulation workflow.
# See the source link in simulation/README.md and the license in simulation/LICENSES/GPL-2.0.txt.
generate_input <- function() {
  # The caller selects the RNG stream before each dataset.
  ng <- 200L
  CPS <- 400
  sig2 <- 0.1
  phi <- 10
  gamma_phi <- 1
  gamma_sig2 <- 1.5
  lambda_s <- 0
  effcell <- 0
  effsub <- 0

  fs <- rpois(ng, CPS)
  fs[fs == 0] <- 1
  n <- sum(fs)

  df <- data.frame(num = seq_len(n))
  df$x <- rnorm(n)
  zt <- rbinom(ng, 1, 0.5)
  df$z <- rep(zt, times = fs)
  df$id <- rep(seq_len(ng), times = fs)

  sig2_i <- sig2 * exp(gamma_sig2 * zt)
  shape_subj <- 1 / (exp(sig2_i) - 1)
  rate_subj <- 1 / (exp(sig2_i / 2) * (exp(sig2_i) - 1))
  omega_i <- rgamma(ng, shape = shape_subj, rate = rate_subj)
  df$ref <- rep(omega_i, times = fs)

  phi_ij <- phi * exp(gamma_phi * df$x)
  df$wincell <- rgamma(n, shape = 1 / phi_ij, rate = 1 / phi_ij)
  df$offset <- 1

  eta_ij <- lambda_s + effcell * df$x + effsub * df$z + log(df$ref) + log(df$wincell)
  mu <- exp(eta_ij)
  df$y <- rpois(n, lambda = mu)

  pred <- cbind("(Intercept)" = 1, x = df$x, z = df$z)

  count_mat <- Matrix::Matrix(matrix(df$y, nrow = 1), sparse = TRUE)
  rownames(count_mat) <- "gene1"
  colnames(count_mat) <- paste0("cell", seq_len(n))
  list(count = count_mat, id = df$id, pred = pred, offset = df$offset)
}
