# Run with Rscript --vanilla tests/fit-input-hash.R from hlca_coexpression/.
source("scripts/lib/fit_input_hash.R")

counts <- matrix(c(0L, 4L, 3L, 1L), nrow = 1, dimnames = list("gene", letters[1:4]))
donors <- c(1L, 1L, 2L, 2L)
design <- cbind(intercept = 1, predictor = c(-0.25, 0, 0.25, 0.5))
offset <- c(1, 1, 2, 2)
hash <- function(y = counts, id = donors, x = design, o = offset) {
  design_rounded_input_sha256(y, id, x, o)
}

rounded <- hash()
perturbed <- design
perturbed[1, 2] <- perturbed[1, 2] + 2e-12
stopifnot(identical(hash(x = perturbed), rounded))
perturbed[1, 2] <- perturbed[1, 2] + 1e-6
renamed <- design
colnames(renamed)[2] <- "other"
stopifnot(hash(x = perturbed) != rounded, hash(x = renamed) != rounded,
          hash(y = counts + 1L) != rounded, hash(id = rev(donors)) != rounded,
          hash(o = offset + 2e-12) != rounded)
