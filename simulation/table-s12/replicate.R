# Run by run.py with this directory as the R working directory.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
index <- as.integer(args[[1L]])
destination <- args[[2L]]
source("generate.R")
source("fit.R")
seeds <- read.csv("design/seeds.csv")
stopifnot(identical(seeds$rep, seq_len(500L)),
          identical(unique(seeds$stage), "primary"), index %in% seeds$rep)
set_stream <- function(state) {
  assign(".Random.seed", as.integer(strsplit(state, "/", fixed = TRUE)[[1L]]),
         envir = .GlobalEnv)
}
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set_stream(seeds$gen_state[index])
input <- generate_input()
input_hash <- unname(tools::sha256sum(bytes = serialize(input, NULL, version = 3)))
set_stream(seeds$fit_state[index])
fit <- run_fit(input)
record <- list(rep = index, input_sha256 = input_hash, result = fit)
tmp <- tempfile(pattern = "partial-", tmpdir = destination)
saveRDS(record, tmp, version = 3)
stopifnot(file.rename(tmp, file.path(destination, sprintf("rep%03d.rds", index))))
