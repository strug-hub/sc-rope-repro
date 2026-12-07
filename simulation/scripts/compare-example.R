#!/usr/bin/env Rscript
# Compare the documented Figure 3 example after generating and fitting its two datasets.
library(data.table)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
self <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
root <- dirname(dirname(normalizePath(gsub("~+~"," ",self,fixed=TRUE))))
ref <- fread(file.path(root,"data/main/fg-endpoints.csv.gz"))
ref <- ref[case=="FOCUSED_102" & replicate%in%1:2 & workflow%in%c("JLN_PRIMARY","PGMM"),
   .(replicate,input=physical_input,workflow,target,test=ifelse(endsWith(route,"ROBUST"),"robust","model"),
     paper_estimate=estimate,paper_se=se,paper_p=p,paper_available=as.logical(p_available))]
obs <- fread(file.path(args[1],"endpoints.csv"))
a <- merge(ref,obs[kind=="WALD" & case_id=="FOCUSED_102"],by=c("input","replicate","workflow","target","test"))
stopifnot(nrow(ref)==8L,nrow(a)==8L,!anyDuplicated(a[,.(input,workflow,target,test)]))
print(a[,.(replicate,workflow,test,estimate_difference=estimate-paper_estimate,se_difference=se-paper_se,
           p_difference=p-paper_p,availability_agrees=available==paper_available,
           decision_agrees=(p<.05)==(paper_p<.05))])
