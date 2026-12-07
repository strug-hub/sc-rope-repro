# Optional curation step for an independently held original 500-fit archive.
# Rscript --vanilla extract-original.R <archived-run> <new-output.csv>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, dir.exists(args[1L]), !file.exists(args[2L]))
archive <- args[[1L]]
ledger_file <- file.path(archive, "EVIDENCE_SHA256.csv")
stopifnot(unname(tools::sha256sum(ledger_file)) ==
  "52363600216ee9af86253f0535d568c5f2d27534f6b4dd4124102b9268451783")
ledger <- read.csv(ledger_file)
capsules <- sprintf("primary/capsules/rep%03d.rds", seq_len(500L))
inputs <- sprintf("primary/inputs/rep%03d.rds", seq_len(500L))
paths <- file.path(archive, capsules)
stopifnot(identical(unname(tools::sha256sum(paths)), ledger$sha256[match(capsules, ledger$file)]))
fields <- c("coefficient", "beta", "model_se", "robust_se", "model_p_value", "p_value",
            "available", "model_available", "route", "source")
read_record <- function(i) {
  record <- readRDS(paths[i])
  stopifnot(record$rep == i,
            record$input_sha256 == ledger$sha256[match(inputs[i], ledger$file)])
  ca <- record$result$public$coefficient_availability
  both <- ca[match(c("z", "x"), ca$coefficient), fields, drop = FALSE]
  stopifnot(identical(both$coefficient, c("z", "x")),
            all(both$available), all(both$model_available))
  cbind(rep = i, both)
}
write.csv(do.call(rbind, lapply(seq_len(500L), read_record)), args[[2L]], row.names = FALSE)
