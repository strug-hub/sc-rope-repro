# Kernel-backed per-process high-water telemetry. No fitting, RNG or sampling.
# Loaded by methods.R; native helper loading is deferred until a measurement.
sc_memory_state <- new.env(parent=emptyenv())
sc_memory_state$library <- NULL
sc_memory_state$symbol <- NULL

sc_memory_snapshot <- function(phase, pid=Sys.getpid()) {
  system <- unname(Sys.info()[["sysname"]])
  out <- list(schema="SCROPE_PROCESS_RSS_SNAPSHOT_V1", phase=phase,
    observed_utc=format(Sys.time(),tz="UTC",usetz=TRUE), pid=as.integer(pid),
    status="UNAVAILABLE", backend=NULL, peak_rss_bytes=NULL, current_rss_bytes=NULL,
    scope="ONE_PROCESS_NOT_SUM_OF_DESCENDANTS", window="PROCESS_HIGH_WATER_THROUGH_SNAPSHOT",
    includes_setup_and_inherited_resident_baseline=TRUE, baseline_subtracted=FALSE,
    sampled_rss_maximum=FALSE, system=system, reason=NULL)
  tryCatch({
    if (identical(system,"Linux")) {
      fields <- readLines(sprintf("/proc/%d/status",pid),warn=FALSE)
      get_kib <- function(key) {
        hit <- fields[startsWith(fields,paste0(key,":"))]
        if(length(hit)!=1L || !grepl("^[A-Za-z]+:[[:space:]]+[0-9]+[[:space:]]+kB$",hit))return(NULL)
        as.double(sub("^[A-Za-z]+:[[:space:]]+([0-9]+)[[:space:]]+kB$","\\1",hit))*1024
      }
      peak <- get_kib("VmHWM")
      if(is.null(peak)||!is.finite(peak)||peak<=0)stop("Kernel VmHWM unavailable (process may have exited)")
      out$backend <- "LINUX_PROC_STATUS_VMHWM_KIB"
      out$peak_rss_bytes <- peak;out$current_rss_bytes<-get_kib("VmRSS")
    } else if(identical(system,"Darwin") && identical(as.integer(pid),as.integer(Sys.getpid()))) {
      path <- Sys.getenv("SCROPE_MEMORY_LIBRARY",unset="")
      if(!nzchar(path)||!file.exists(path))stop("Set SCROPE_MEMORY_LIBRARY to the compiled scrope_memory helper")
      path <- normalizePath(path)
      if(!identical(sc_memory_state$library,path)) {
        dll <- dyn.load(path)
        sc_memory_state$symbol <- getNativeSymbolInfo("scrope_memory_self",PACKAGE=dll)$address
        sc_memory_state$library <- path
      }
      value <- .Call(sc_memory_state$symbol)
      if(!isTRUE(value$available)||!identical(as.integer(value$pid),as.integer(pid))||
         !is.finite(value$peak_rss_bytes)||value$peak_rss_bytes<=0)
        stop("getrusage(RUSAGE_SELF) did not return a positive peak")
      out$backend <- "POSIX_GETRUSAGE_SELF_MACOS_BYTES"
      out$peak_rss_bytes <- value$peak_rss_bytes
    } else stop("No supported kernel high-water backend for this process/platform")
    out$status <- "MEASURED_KERNEL_HIGH_WATER"
    out
  },error=function(e) {out$reason<-conditionMessage(e);out})
}

sc_memory_backend_ready <- function(required=FALSE) {
  snapshot <- sc_memory_snapshot("backend_preflight")
  if(required && !identical(snapshot$status,"MEASURED_KERNEL_HIGH_WATER"))
    stop("Required process memory telemetry unavailable before method entry: ",snapshot$reason)
  snapshot
}

sc_memory_record <- function(snapshots, interrupted=FALSE) {
  values <- vapply(snapshots,function(x)if(is.null(x$peak_rss_bytes))NA_real_ else x$peak_rss_bytes,numeric(1))
  available <- any(is.finite(values))
  returned <- snapshots[["method_return"]]
  list(schema="SCROPE_METHOD_PROCESS_MEMORY_V1",
    status=if(!available)"UNAVAILABLE" else if(!is.null(returned)&&is.null(returned$peak_rss_bytes))"PARTIAL" else "MEASURED",
    scope="NATIVE_METHOD_WORKER_PROCESS_ONLY_NOT_COORDINATOR_OR_PROCESS_TREE",
    method_return_peak_rss_bytes=if(is.null(returned))NULL else returned$peak_rss_bytes,
    last_observed_peak_rss_bytes=if(available)max(values,na.rm=TRUE)else NULL,
    completeness=if(interrupted)"LOWER_BOUND_AT_LAST_KERNEL_SNAPSHOT_OR_UNAVAILABLE" else
      if(!is.null(returned))"KERNEL_PROCESS_HIGH_WATER_THROUGH_METHOD_RETURN" else "THROUGH_LAST_SNAPSHOT_ONLY",
    includes_setup_and_inherited_resident_baseline=TRUE,baseline_subtracted=FALSE,
    aggregate_cgroup_peak=list(status="NOT_MEASURED",bytes=NULL,
      reason="No authenticated dedicated cgroup supplied; process RSS is not aggregate cgroup memory"),
    snapshots=snapshots)
}

sc_memory_publish <- function(directory, snapshots, phase) {
  snapshots[[phase]] <- sc_memory_snapshot(phase)
  temp <- file.path(directory,"memory-latest.tmp")
  saveRDS(sc_memory_record(snapshots),temp,compress=FALSE,version=3)
  if(!file.rename(temp,file.path(directory,"memory-latest.rds")))stop("Memory marker publication failed")
  snapshots
}

sc_memory_collect <- function(directory, pid=NULL, interrupted=FALSE) {
  record <- tryCatch(readRDS(file.path(directory,"memory-latest.rds")),error=function(e)NULL)
  snapshots <- if(is.null(record))list()else record$snapshots
  if(!is.null(pid) && identical(unname(Sys.info()[["sysname"]]),"Linux"))
    snapshots$parent_observation <- sc_memory_snapshot("parent_observation",pid)
  sc_memory_record(snapshots,interrupted=interrupted)
}
