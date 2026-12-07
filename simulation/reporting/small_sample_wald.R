# Calculate the four small-sample Wald decisions from the saved endpoints.
# Run: Rscript small-sample-wald.R [results-pack/data] [output.tex]
# Requires R, data.table and R.utils (for fread's gzip support).
library(data.table)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 2L)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
script <- gsub("~+~", " ", script, fixed = TRUE)
default_data <- file.path(dirname(dirname(normalizePath(script))), "data", "table-s13")
data_dir <- normalizePath(if (length(args)) args[1L] else default_data, mustWork = TRUE)
output <- if (length(args) == 2L) args[2L] else
  "table-s13.tex"

if (file.exists(output)) stop("Output already exists")

donors <- c(30L, 50L, 100L, 200L)
cases <- sprintf("FIN26_GAMMA_REF_N%03d_NULL", donors)
panel_id <- "SIM-REFERENCE-P01"
alpha <- 0.05
zcrit <- qnorm(1 - alpha / 2)
design <- fread(file.path(data_dir, "design.csv"))[match(cases, case)]
stopifnot(identical(design$case, cases), all(design$N == donors),
          all(design$design_family == "GAMMA" & design$mechanism == "REF"),
          all(design$truth_x == 0))

# Each contract can carry several case or panel tags on a single physical fit.
has_tag <- function(values, tag) {
  grepl(paste0("|", tag, "|"), paste0("|", values, "|"), fixed = TRUE)
}
contracts <- fread(file.path(data_dir, "contracts.csv.gz"),
                   select = c("call", "input", "workflow", "kind", "targets",
                              "cases", "panels", "estimation_only"))
contracts <- contracts[workflow == "JLN_PRIMARY" & kind == "WALD" &
                       !as.logical(estimation_only) & has_tag(targets, "x") &
                       has_tag(panels, panel_id)]
calls <- rbindlist(lapply(seq_along(donors), function(i) {
  case_id <- cases[i]
  contracts[has_tag(cases, case_id), .(m = donors[i], call, input)]
}))
stopifnot(!anyNA(calls), !anyDuplicated(calls$call),
          !anyDuplicated(calls[, .(m, input)]),
          nrow(calls) == 4000L, all(calls[, .N, by = m]$N == 1000L))

ep <- fread(file.path(data_dir, "wald_endpoints.csv.gz"),
            select = c("call", "workflow", "kind", "scope", "clock", "origin", "route",
                       "gene", "coefficient", "family", "attempted", "terminal", "failure",
                       "point_ok", "cov_ok", "se_ok", "stat_ok", "p_ok", "estimate", "se", "p"))
ep <- ep[call %chin% calls$call & gene == "G001_TARGET" & coefficient == "x" &
         family %chin% c("model", "robust")]
stopifnot(nrow(ep) == 2L * nrow(calls), !anyDuplicated(ep[, .(call, family)]),
          all(ep$workflow == "JLN_PRIMARY" & ep$kind == "WALD" &
              ep$scope == "FOCAL" & ep$clock == "FOCAL_WALD"))
ep[, usable := attempted == 1L & terminal == 1L & point_ok == 1L & cov_ok == 1L &
       se_ok == 1L & stat_ok == 1L & p_ok == 1L & is.finite(estimate) &
       is.finite(se) & se > 0 & is.finite(p) & p >= 0 & p <= 1]
stopifnot(!anyNA(ep$usable), all(ep[usable == TRUE, route == "ordinary_jln"]),
          all(ep[usable == FALSE, origin == "HELD" & attempted == 0L &
                 failure == "historical input identity hold" & is.na(p)]))

# Recalculate every ordinary normal decision from the estimate and SE.
# The saved 'statistic' is squared; the t comparison below uses the absolute ratio.
ep[usable == TRUE, z_abs := abs(estimate) / se]
stopifnot(ep[usable == TRUE, all(abs(2 * pnorm(-z_abs) - p) < 1e-10)],
          ep[usable == TRUE, all((z_abs > zcrit) == (p < alpha))])
pairs <- dcast(ep, call ~ family, value.var = c("usable", "estimate", "z_abs"))
pairs <- merge(calls, pairs, by = "call")
stopifnot(nrow(pairs) == nrow(calls), all(pairs$usable_model == pairs$usable_robust))
eligible <- pairs[usable_model & usable_robust]
stopifnot(all(eligible$estimate_model == eligible$estimate_robust))

# Reconcile the ordinary tests before changing either the SE or the critical value.
counts <- eligible[, .(eligible = .N, robust = sum(z_abs_robust > zcrit),
                       model = sum(z_abs_model > zcrit)), by = m][order(m)]
stopifnot(identical(counts$m, donors),
          counts[m == 30L, eligible == 1000L & robust == 84L & model == 57L])
recorded <- fread(file.path(dirname(data_dir), "integrated", "tables", "candidate_scientific_results.csv"))
recorded <- recorded[group == "reference" & panel == panel_id & case %chin% cases &
                     target == "x" & workflow == "JLN_PRIMARY"]
for (family in c("model", "robust")) {
  route_id <- paste0("JLN_WALD_", toupper(family))
  ref <- recorded[method_route == route_id]
  stopifnot(nrow(ref) == length(cases), !anyDuplicated(ref$case))
  ref <- ref[match(cases, case)]
  stopifnot(all(ref$planned == 1000L), all(ref$available == counts$eligible),
            all(ref$rejected == counts[[family]]))
}

# Apply each change on its own to the original robust statistic and common fits.
adjusted <- eligible[, .(
  scaled = sum(z_abs_robust / sqrt(m / (m - 1)) > zcrit),
  t_ref = sum(z_abs_robust > qt(1 - alpha / 2, df = m - 1))
), by = m]
counts <- merge(counts, adjusted, by = "m")
setcolorder(counts, c("m", "eligible", "robust", "scaled", "t_ref", "model"))
print(counts)

cell <- function(n) sprintf("%d (%.1f\\%%)", n, 100 * n / counts$eligible)
rows <- sprintf("%d & %s & %s & %s & %s & %s \\\\", counts$m,
                format(counts$eligible, big.mark = ",", trim = TRUE),
                cell(counts$robust), cell(counts$scaled), cell(counts$t_ref), cell(counts$model))
held <- pairs[usable_model == FALSE, .N, by = m][order(m)]
hold_note <- paste(sprintf("%d at $m=%d$", held$N, held$m), collapse = " and ")
writeLines(c(
  "% Generated by small-sample-wald.R. Requires the booktabs package.",
  "\\begin{table}[htbp]\\centering",
  "\\caption{Rejection of a true within-donor cell-level null by JLN Wald tests in the gamma-reference simulation.}",
  "\\label{tab:jln-small-sample-wald}",
  "\\small\\setlength{\\tabcolsep}{4pt}",
  "\\begin{tabular}{@{}rrrrrr@{}}\\toprule",
  " & & \\multicolumn{3}{c}{Donor-robust} & Model-based \\\\",
  "\\cmidrule(lr){3-5}\\cmidrule(l){6-6}",
  "Donors ($m$) & Eligible & Normal & Scaled SE, normal & $t_{m-1}$ & Normal \\\\",
  "\\midrule", rows, "\\bottomrule\\end{tabular}",
  "\\par\\smallskip\\begin{minipage}{\\linewidth}\\footnotesize",
  "Entries give rejection counts (percentages) for two-sided tests at the 5\\% level.",
  "All four tests use the same eligible fits in each row for the focal gene's cell-level coefficient ($\\beta_x=0$).",
  "The scaled-SE test multiplies the original robust SE by $\\sqrt{m/(m-1)}$ and uses the normal critical value.",
  "The $t$ test uses the original robust SE and the $t_{m-1}$ critical value.",
  paste0("Of 1,000 planned datasets per row, ", hold_note,
         " were held before fitting because their input identities could not be verified."),
  "\\end{minipage}\\end{table}"
), output)
message("Wrote ", normalizePath(output))
