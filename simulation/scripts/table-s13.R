args <- commandArgs(trailingOnly=TRUE)
out <- args[1]
n <- as.integer(args[2])
rows <- lapply(c(30,50,100,200),function(m) {
  e <- read.csv(file.path(out,sprintf("FIN26_GAMMA_REF_N%03d_NULL",m),"endpoints.csv"))
  x <- subset(e,target=="x" & workflow=="JLN_PRIMARY" & kind=="WALD")
  pair <- merge(subset(x,test=="model"),subset(x,test=="robust"),
                by=c("input","replicate"),suffixes=c(".m",".r"))
  stopifnot(nrow(pair)==n,!anyDuplicated(pair$input),!anyDuplicated(pair$replicate))
  a <- subset(pair,available.m & available.r & is.finite(p.m) & is.finite(p.r))
  z <- abs(a$estimate.r/a$se.r)
  data.frame(donors=m,requested=n,eligible=nrow(a),robust=sum(a$p.r<.05),
    scaled=sum(z/sqrt(m/(m-1))>qnorm(.975)),t_ref=sum(z>qt(.975,m-1)),model=sum(a$p.m<.05))
})
table <- do.call(rbind,rows)
write.csv(table,file.path(out,"table-s13.csv"),row.names=FALSE)
if(n==1000L) {
  cell <- function(k) ifelse(table$eligible>0,sprintf("%d (%.1f\\%%)",k,100*k/table$eligible),"--")
  writeLines(c("\\begin{tabular}{rrrrrr}\\toprule",
    "Donors & Eligible & Robust normal & Scaled SE & $t_{m-1}$ & Model normal \\\\",
    "\\midrule",paste(table$donors,table$eligible,cell(table$robust),cell(table$scaled),
       cell(table$t_ref),paste0(cell(table$model)," \\\\"),sep=" & "),"\\bottomrule\\end{tabular}"),
    file.path(out,"table-s13.tex"))
}
