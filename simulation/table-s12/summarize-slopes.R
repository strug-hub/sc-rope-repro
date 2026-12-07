# From the verified two-contrast reporter, summarize-s6ab-refresh.R.
# The caller has already verified each replicate ID and input hash.
read_slopes <- function(capsule) {
  p <- capsule$result$public
  stopifnot(p$provenance$estimator == "ln_joint_root", is.na(p$error),
            p$availability$selected_route == "ordinary_jln", !p$availability$recovery_attempted)
  cc <- p$coefficient_availability
  cc <- cc[match(c("z", "x"), cc$coefficient), ]
  stopifnot(identical(cc$coefficient, c("z", "x")), all(cc$point_available),
            all(cc$model_available), all(cc$available), all(cc$model_se > 0), all(cc$robust_se > 0))
  wald <- function(se) 2 * pnorm(-abs(cc$beta / se))
  model_p <- wald(cc$model_se)
  robust_p <- wald(cc$robust_se)
  from_summary <- function(prefix) as.numeric(unlist(p$summary[paste0(prefix, cc$coefficient)]))
  stopifnot(all(cc$beta == from_summary("logFC_")),
            all(cc$model_se == from_summary("se_")), all(cc$robust_se == from_summary("se_robust_")),
            all(abs(model_p - cc$model_p_value) < 1e-10), all(abs(robust_p - cc$p_value) < 1e-10),
            all(abs(model_p - from_summary("p_naive_")) < 1e-10),
            all(abs(robust_p - from_summary("p_robust_")) < 1e-10))
  data.frame(coefficient = cc$coefficient, slope = cc$beta,
             model_se = cc$model_se, robust_se = cc$robust_se,
             model_reject_zero = model_p < 0.05, robust_reject_zero = robust_p < 0.05)
}

summarize_slope <- function(coefficient, target) {
  a <- estimates[estimates$coefficient == coefficient, ]
  ci <- t.test(a$slope, conf.level = 0.95)$conf.int
  covered <- abs(a$slope - target) <= qnorm(0.975) * a$robust_se
  data.frame(coefficient, replicates = nrow(a), marginal_contrast = target,
             mean_slope = mean(a$slope), mc_lower = ci[1], mc_upper = ci[2],
             empirical_sd = sd(a$slope), mean_model_se = mean(a$model_se),
             mean_robust_se = mean(a$robust_se), model_reject_zero = sum(a$model_reject_zero),
             robust_reject_zero = sum(a$robust_reject_zero), robust_cover_marginal = sum(covered))
}
