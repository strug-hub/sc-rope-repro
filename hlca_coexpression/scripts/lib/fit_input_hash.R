# Hash the entire fit input, allowing only roundoff in numerical design entries.
# Integer-valued doubles encode units of 1e-8. Normalize signed zero for hashing.
design_rounded_input_sha256 <- function(counts, donors, design, offset) {
  stopifnot(is.matrix(design), all(is.finite(design)))
  units <- round(design * 1e8)
  units[units == 0] <- 0
  digest::digest(list(counts, donors, units, offset), algo = "sha256")
}
