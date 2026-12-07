pilot_fixed <- function(workflow) {
  stopifnot(workflow %in% c('JLN_PRIMARY','PGMM','CORRECTED_HL'))
  list(min=c(1e-4,1e-4),max=c(10,1000),opt='lbfgs',verbose=FALSE,
       cpc=0,mincp=1,ncore=1,fmaxsize=Inf,cutoff_cell=20,kappa=800,
       allow_per_gene_switch=FALSE,use_betas='betae',output_re=FALSE,
       additional_tests=character(0),lrt=FALSE,lrt_contrasts=NULL,
       lrt_include_scale=FALSE,lrt_details=FALSE,keep_diagnostics=workflow=='PGMM',
       model=switch(workflow,JLN_PRIMARY='LN',PGMM='PGMM',CORRECTED_HL='HL'),
       ln_estimator='joint_ln',ln_operational_fallback='none',
       pgmm_control=if(workflow=='PGMM')list(iter.max=500L,eval.max=500L) else NULL,
       ln_recovery='auto',hl_score_recovery='none',recovery='auto')
}
