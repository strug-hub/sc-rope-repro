#!/usr/bin/env Rscript
# Check the published run plan without touching simulation outcomes.
library(data.table)
path <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
design <- file.path(dirname(dirname(normalizePath(gsub("~+~"," ",path,fixed=TRUE)))),"design")
catalog <- fread(file.path(design,"scenarios.csv"))
ranks <- fread(file.path(design,"dataset-ranks.csv.gz"))
stopifnot(!anyNA(ranks),!anyDuplicated(ranks$rank),!anyDuplicated(ranks$input),min(ranks$rank)==1L)
figure_rows <- fread(file.path(design,"main-figures.csv"))
method <- c(JLN="JLN_PRIMARY",PGMM="PGMM",NEBULA="NEBULA_LN",EDGER="EDGER_QL")
physical <- vector("list",nrow(catalog))
for (i in seq_len(nrow(catalog))) {
  case <- catalog[i]
  calls <- fread(file.path(design,"allocations",paste0(case$case_id,".csv.gz")))
  stopifnot(nrow(calls)==case$calls,uniqueN(calls$input)==case$datasets,
    identical(range(calls$replicate),c(case$first,case$last)),
    !anyNA(calls),!anyDuplicated(calls[,.(replicate,workflow,kind)]),
    all(ranks[calls,on="input",x.rank]==calls$rank))
  physical[[i]] <- unique(calls$input)
  fig <- figure_rows[case_id==case$case_id]
  for (j in seq_len(nrow(fig))) {
    row <- fig[j]
    wf <- unname(method[sub("_.*","",row$method_route)])
    selected <- calls[workflow==wf & kind%in%c("WALD","NATIVE") &
      replicate<=row$planned_datasets & grepl(paste0("(^|[|])",row$target,"([|]|$)"),targets)]
    stopifnot(setequal(selected$replicate,seq_len(row$planned_datasets)))
  }
}
message(nrow(catalog)," logical cases, ",sum(catalog$calls)," case-specific calls, ",
        length(unique(unlist(physical)))," distinct physical inputs. All main figure allocations checked.")
