args <- commandArgs(trailingOnly = TRUE)
getarg <- function(n, default = NULL) {
  j <- match(n, args)
  if (is.na(j))
    default else args[j + 1L]
}
script <- gsub("~+~", " ", sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())][1]), fixed = TRUE)
ROOT <- normalizePath(file.path(dirname(script), ".."), mustWork = TRUE)
suppressPackageStartupMessages(library(jsonlite))
cfg <- read_json(getarg("--config", file.path(ROOT, "config/paths.json")), simplifyVector = TRUE)
resolve <- function(p) {
  p <- path.expand(p)
  if (grepl("^/|^[A-Za-z]:", p))
    p else file.path(ROOT, p)
}
WORK <- resolve(cfg$work_dir)
LIB <- resolve(cfg$r_library)
.libPaths(c(LIB, .Library))
suppressPackageStartupMessages({
  library(Matrix)
  library(digest)
})
sha <- function(p) digest(p, algo = "sha256", file = TRUE, serialize = FALSE)
utc <- function() format(Sys.time(), tz = "UTC", usetz = TRUE)
slug <- function(x) gsub("^_|_$", "", gsub("[^a-z0-9]+", "_", tolower(x)))
write_csv <- function(x, p) write.csv(x, p, row.names = FALSE, na = "")
write_new <- function(x, p) {
  stopifnot(!file.exists(p), !file.exists(paste0(p, ".partial")))
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  saveRDS(x, paste0(p, ".partial"), version = 3)
  stopifnot(file.rename(paste0(p, ".partial"), p))
  writeLines(paste(sha(p), basename(p)), paste0(p, ".sha256"))
}
verify_cp <- function(p) stopifnot(file.exists(p), sha(p) == strsplit(readLines(paste0(p, ".sha256")),
  " ")[[1]][1])
specs <- c("R0_reference", "R1_dataset", "R2_quality", "R4_log_cftr", "R5_state", "S0_smoking_reference",
  "S1_smoking_adjusted")
full_run <- "--all" %in% args
if (!full_run) specs <- "R0_reference"
n_blocks <- length(specs) * 6L
n_requests <- length(specs) * 49L
verify_versions <- function() {
  lock <- read_json(file.path(ROOT, "renv.lock"), simplifyVector = FALSE)
  stopifnot(as.character(getRversion()) == lock$R$Version)
  for (n in names(lock$Packages)) if (packageVersion(n, lib.loc = LIB) != package_version(lock$Packages[[n]]$Version))
    stop(paste("Version mismatch:", n))
  invisible(TRUE)
}
