versions <- read.csv("design/versions.csv", colClasses = "character")
stopifnot(as.character(getRversion()) == "4.5.2")
for (i in seq_len(nrow(versions))) {
  pkg <- versions$package[i]
  found <- as.character(utils::packageVersion(pkg))
  if (package_version(found) != package_version(versions$version[i])) {
    stop(sprintf("%s version %s requested; found %s", pkg, versions$version[i], found))
  }
}
sha <- utils::packageDescription("scRoPE")[["RemoteSha"]]
if (!is.null(sha)) stopifnot(sha == "c87c9069b5d8ebb2e43fd802c6c9827cba5f789e")
cat("R 4.5.2 and all locked package versions verified.\n")

# The original registry starts after three pilots and 56 earlier datasets.
# Every dataset has separate generation and fitting streams.
registry <- read.csv("design/seeds.csv")
stopifnot(identical(registry$rep, seq_len(500L)), identical(unique(registry$stage), "primary"))
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(20261126L)
state <- .Random.seed
for (i in seq_len(2L * (3L + 56L))) state <- parallel::nextRNGStream(state)
for (i in registry$rep) {
  stopifnot(identical(paste(state, collapse = "/"), registry$gen_state[i]))
  state <- parallel::nextRNGStream(state)
  stopifnot(identical(paste(state, collapse = "/"), registry$fit_state[i]))
  state <- parallel::nextRNGStream(state)
}
cat("All 1,000 generation and fit streams agree with the master seed.\n")
