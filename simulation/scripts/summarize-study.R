#!/usr/bin/env Rscript
# Pool disjoint replicates within each named case and pair methods on the same generated input.
library(data.table)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
root <- normalizePath(args[1])
out <- args[2]
stopifnot(!file.exists(out),dir.create(out,recursive=TRUE))
self <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
source(file.path(dirname(dirname(normalizePath(gsub("~+~"," ",self,fixed=TRUE)))),"R/study.R"))
spec <- jsonlite::read_json(file.path(root,"run.json"),simplifyVector=TRUE)
write_result <- function(frame,name) {
  if (!nrow(frame)) return(invisible(NULL))
  file <- file.path(out,name)
  fwrite(frame,file,append=file.exists(file),na="")
}
for (scenario in spec$cases) {
  chunks <- list.dirs(root,recursive=FALSE,full.names=TRUE)
  chunks <- chunks[startsWith(basename(chunks),paste0(scenario,"."))]
  stopifnot(length(chunks)>0L,all(file.exists(file.path(chunks,"session-info.txt"))))
  x <- rbindlist(lapply(file.path(chunks,"endpoints.csv"),fread),use.names=TRUE)
  keys <- c("input","workflow","kind","target","test")
  stopifnot(all(x$case_id==scenario),!anyDuplicated(x[,..keys]))
  write_result(summarize_study(x),"case-summaries.csv")
  d <- x[kind %chin% c("WALD","NATIVE") & !estimation_only]
  left <- d[workflow=="JLN_PRIMARY" & test=="robust",.(input,target,jln=estimate,jln_p=p)]
  right <- d[!(workflow=="JLN_PRIMARY" & test=="robust")]
  pairs <- merge(left,right,by=c("input","target"),allow.cartesian=TRUE)
  if (nrow(pairs)) {
    result <- pairs[,{
      e <- is.finite(jln) & is.finite(estimate)
      a <- jln[e]; b <- estimate[e]
      ratio <- sd(a)/sd(b)
      mc <- NA_real_
      if (length(a)>1L && is.finite(ratio) && ratio>0) {
        da <- (a-mean(a))^2; db <- (b-mean(b))^2
        mc <- sd(.5*(da/mean(da)-db/mean(db)))/sqrt(length(a))
      }
      both <- is.finite(jln_p) & is.finite(p)
      da <- jln_p[both]<.05; db <- p[both]<.05
      delta <- as.numeric(da)-as.numeric(db)
      list(matched_inputs=.N,paired_estimates=sum(e),sd_ratio=ratio,
        sd_ratio_low=ratio*exp(-1.96*mc),sd_ratio_high=ratio*exp(1.96*mc),
        paired_tests=sum(both),both_reject=sum(da & db),only_jln=sum(da & !db),
        only_other=sum(db & !da),rejection_difference=mean(delta),paired_mcse=sd(delta)/sqrt(length(delta)))
    },by=.(case_id,target,workflow,test)]
    write_result(result,"paired-comparisons.csv")
  }
  if (any(x$kind=="JLN_SCORE_PACE")) {
    opt <- x[workflow=="JLN_PRIMARY" & (kind=="JLN_SCORE_PACE" | (kind=="WALD" & test=="robust"))]
    wide <- dcast(opt,input+target~test,value.var="p")
    common <- wide[is.finite(robust) & is.finite(Score) & is.finite(Pace)]
    if (nrow(common)) write_result(common[,.(case_id=scenario,common_valid=.N,
       robust_rejected=sum(robust<.05),score_rejected=sum(Score<.05),
       pace_rejected=sum(Pace<.05)),by=target],"optional-common.csv")
  }
  if (scenario=="FOCUSED_108") {
    estimates <- x[test=="robust" & is.finite(estimate)]
    anchors <- rbindlist(lapply(c(0,.4),function(anchor) {
      estimates[,.(anchor=anchor,estimates=.N,mean=mean(estimate),sd=sd(estimate),
                   mean_distance=mean(estimate-anchor),rms_distance=sqrt(mean((estimate-anchor)^2))),
                by=.(case_id,workflow,target)]
    }))
    write_result(anchors,"estimation-anchors.csv")
  }
}
