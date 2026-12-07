#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
getarg <- function(n, d = NULL) {
  j <- match(n, args)
  if (is.na(j))
    d else args[j + 1]
}
script <- gsub("~+~", " ", sub("^--file=", "", commandArgs()[grep("^--file=", commandArgs())][1]), fixed = TRUE)
ROOT <- normalizePath(file.path(dirname(script), ".."))
bootstrap <- file.path(ROOT, "software/bootstrap")
dir.create(bootstrap, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(bootstrap, .libPaths()))
Sys.setenv(RENV_PATHS_ROOT = file.path(ROOT, "software/renv"), RENV_PATHS_CACHE = file.path(ROOT, "software/renv/cache"))
options(repos = c(CRAN = "https://cloud.r-project.org"))
cached <- "--use-installed-dependencies" %in% args
bootstrap_versions <- if (cached) character() else c(jsonlite = "2.0.0", renv = "1.1.4", digest = "0.6.39")
for (p in names(bootstrap_versions)) {
  version <- bootstrap_versions[[p]]
  installed <- tryCatch(packageVersion(p), error = function(e) package_version("0.0.0"))
  if (installed != package_version(version)) {
    filename <- paste0(p, "_", version, ".tar.gz")
    urls <- c(paste0("https://cloud.r-project.org/src/contrib/", filename),
      paste0("https://cloud.r-project.org/src/contrib/Archive/", p, "/", filename))
    archive <- file.path(bootstrap, filename)
    downloaded <- FALSE
    for (url in urls) {
      downloaded <- tryCatch(download.file(url, archive, mode = "wb", method = "libcurl") == 0L,
        error = function(e) FALSE)
      if (downloaded) break
    }
    stopifnot(downloaded)
    install.packages(archive, repos = NULL, type = "source", lib = bootstrap)
    stopifnot(packageVersion(p, lib.loc = bootstrap) == package_version(version))
  }
}
resolve <- function(p) {
  p <- path.expand(p)
  if (grepl("^/|^[A-Za-z]:", p))
    p else file.path(ROOT, p)
}
cfg <- jsonlite::read_json(getarg("--config", file.path(ROOT, "config/paths.json")), simplifyVector = TRUE)
lib <- resolve(cfg$r_library)
work <- resolve(cfg$work_dir)
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
dir.create(work, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(RENV_PATHS_ROOT = file.path(work, "renv"), RENV_PATHS_CACHE = file.path(work, "renv/cache"))
lock <- jsonlite::read_json(file.path(ROOT, "renv.lock"))
stopifnot(as.character(getRversion()) == lock$R$Version)
# Activate a disposable project so renv's base-library sandbox excludes ambient contributed
# packages. Merely passing library= to restore can reuse system ones.
if (!cached) {
  restore_project <- file.path(work, "restore-project")
  dir.create(restore_project, showWarnings = FALSE)
  renv::init(project = restore_project, bare = TRUE, restart = FALSE)
  renv::restore(project = restore_project, library = lib, lockfile = file.path(ROOT, "renv.lock"), prompt = FALSE)
  # Recommended R packages remain visible in renv's base sandbox. Install their lock versions
  # explicitly as well, for a fully enumerated contributed library.
  missing <- names(lock$Packages)[!vapply(names(lock$Packages), function(n) file.exists(file.path(lib,
    n, "DESCRIPTION")), TRUE)]
  if (length(missing)) {
    stopifnot(all(vapply(lock$Packages[missing], function(p) p$Repository == "CRAN", TRUE)))
    pinned <- vapply(missing, function(n) paste0(n, "@", lock$Packages[[n]]$Version), "")
    renv::install(pinned, library = lib, rebuild = TRUE, dependencies = FALSE, prompt = FALSE, project = restore_project)
  }
}
.libPaths(c(lib, .Library))
Sys.setenv(R_LIBS_USER = lib)
for (n in names(lock$Packages)) if (packageVersion(n, lib.loc = lib) != package_version(lock$Packages[[n]]$Version)) stop(paste("Version mismatch:",
  n))
release <- jsonlite::read_json(file.path(ROOT, "config/release.json"), simplifyVector = TRUE)
archive <- file.path(work, "package/release.tar")
stopifnot(digest::digest(archive, algo = "sha256", file = TRUE, serialize = FALSE) == release$source_sha256)
unpack <- tempfile("scrope-source-", tmpdir = work)
dir.create(unpack)
untar(archive, exdir = unpack)
source <- file.path(unpack, "scRoPE")
status <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--preclean", paste0("--library=",
  shQuote(lib)), shQuote(source)))
stopifnot(status == 0L, as.character(packageVersion("scRoPE", lib.loc = lib)) == release$version)
files <- list.files(file.path(lib, "scRoPE"), recursive = TRUE, full.names = TRUE, all.files = TRUE)
write.csv(data.frame(file = substring(files, nchar(lib) + 2L), sha256 = vapply(files, function(p) digest::digest(p,
  algo = "sha256", file = TRUE, serialize = FALSE), "")), file.path(work, "installed_scrope_files.csv"),
  row.names = FALSE)
jsonlite::write_json(list(version = release$version, commit = release$commit, archive_sha256 = release$source_sha256,
  installed_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)), file.path(work, "SOFTWARE.json"),
  auto_unbox = TRUE, pretty = TRUE)
message("Pinned dependencies restored and scRoPE release installed.")
