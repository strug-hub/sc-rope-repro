#!/usr/bin/env Rscript
# Generate and fit selected datasets from the study design and RNG streams.
args <- commandArgs(trailingOnly=TRUE)
path <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~"," ",path,fixed=TRUE))))
design_dir <- file.path(root,"design")
catalog <- read.csv(file.path(design_dir,"scenarios.csv"))
if (identical(args,"--list")) {write.csv(catalog,stdout(),row.names=FALSE); quit()}
counts_only <- "--counts-only" %in% args
save_counts <- counts_only || "--save-counts" %in% args
args <- args[!args %in% c("--counts-only","--save-counts")]
if (length(args)<4L || length(args)>6L) stop(paste(
  "Usage: Rscript --vanilla scripts/simulate.R CASE FIRST LAST NEW_OUTPUT [METHODS|all] [KINDS|all]",
  "Use --list for the case catalog. FIRST and LAST are inclusive. Supply comma-separated names. Add --counts-only or --save-counts to export the generated input.",sep="\n"))
stopifnot(getRversion()=="4.5.2",args[1]%in%catalog$case_id,all(grepl("^[0-9]+$",args[2:3])))
for (f in list.files(file.path(root,"R"),pattern="[.]R$",full.names=TRUE)) source(f)
id <- args[1]; first <- as.integer(args[2]); last <- as.integer(args[3]); output <- args[4]
limits <- catalog[catalog$case_id==id,]
stopifnot(first>=limits$first,last<=limits$last,first<=last)
plan <- data.table::fread(file.path(design_dir,"allocations",paste0(id,".csv.gz")))
select <- function(column,value) {
  if (identical(value,"all")) return(rep(TRUE,length(column)))
  choices <- strsplit(value,",",fixed=TRUE)[[1]]
  if (!all(choices%in%column)) stop("Unknown or unallocated selection: ",value)
  column%in%choices
}
jobs <- plan[which(plan$replicate>=first & plan$replicate<=last &
  select(plan$workflow,if(length(args)>=5L) args[5] else "all") &
  select(plan$kind,if(length(args)==6L) args[6] else "all")),]
if (!nrow(jobs)) stop("No calls allocated in this range for this selection.")
if (!counts_only) check_fit_software(unique(jobs$workflow))
if (file.exists(output) || !dir.create(output,recursive=TRUE)) stop("Choose a new output directory")
design <- read_study_design(design_dir)
RNGkind("L'Ecuyer-CMRG","Inversion","Rejection")
set.seed(1032964926L)
current <- .Random.seed
rank <- 0L
# Commit one dataset at a time. Output from an interrupted run remains readable.
for (dataset in unique(jobs[order(rank)]$input)) {
  portion <- jobs[input==dataset]
  to <- unique(portion$rank)
  stopifnot(length(to)==1L,to>rank)
  for (jump in seq_len(to-rank)) current <- parallel::nextRNGStream(current)
  rank <- to
  ns <- strsplit(dataset,"::",fixed=TRUE)[[1]][1]
  states <- scrope_expand_roles(current,dataset,if (ns=="SCROPEV3F") "formal_simulation" else ns)
  if (ns=="SCROPEV3F") {
    states <- states[seq_len(399L)]
    attr(states,"input_id") <- dataset
    attr(states,"rng_kind") <- RNGkind()
    attr(states,"namespace") <- "formal_simulation"
  }
  data <- generate_study_input(dataset,portion$replicate[1],states,design,any(portion$workflow=="EDGER_QL"))
  input_record <- data.frame(case_id=id,replicate=portion$replicate[1],input=dataset,rank=rank,
    donors=length(unique(data$id)),cells=ncol(data$count),genes=nrow(data$count),
    focal_count_sha256=digest::digest(data$count["G001_TARGET",,drop=FALSE],algo="sha256"))
  append_csv <- function(frame,name) {
    path <- file.path(output,name)
    data.table::fwrite(frame,path,append=file.exists(path),na="")
  }
  if (save_counts) {
    counts_dir <- file.path(output,"counts")
    if (!dir.exists(counts_dir)) stopifnot(dir.create(counts_dir))
    fields <- c("count","id","pred","offset","truth","gene_metadata","donor_counts")
    saveRDS(data[intersect(fields,names(data))],file.path(counts_dir,sprintf("rank-%06d.rds",rank)))
  }
  if (!counts_only) for (i in seq_len(nrow(portion))) {
    job <- portion[i]
    fit <- fit_study_method(data,job,states)
    rows <- fit$tests
    if (job$estimation_only) {
      rows$available <- FALSE
      rows$p <- rows$lower <- rows$upper <- NA_real_
    }
    rows$truth <- unname(data$truth[rows$target])
    key <- job[,.(replicate,input,workflow,kind,estimation_only)]
    append_csv(cbind(case_id=id,key[rep(1L,nrow(rows))],rows),"endpoints.csv")
    if (!is.null(fit$dispersion)) {
      params <- as.data.frame(fit$dispersion)
      append_csv(data.frame(case_id=id,key,subject=params$Subject[1],
        cell=if(is.null(params$Cell)) NA_real_ else params$Cell[1]),"dispersion.csv")
    }
  }
  append_csv(input_record,"inputs.csv")
}
if (!counts_only) data.table::fwrite(summarize_study(data.table::fread(file.path(output,"endpoints.csv"))),
                   file.path(output,"summary.csv"))
writeLines(capture.output(sessionInfo()),file.path(output,"session-info.txt"))
message("Generated ",data.table::uniqueN(jobs$input)," datasets and completed ", if(counts_only) 0L else nrow(jobs)," allocated calls.")
