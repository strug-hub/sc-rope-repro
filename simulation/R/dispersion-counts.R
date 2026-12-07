# Scope experiment: mean-one Gamma multipliers with independently sampled donors.
# Definitions only. Source does not allocate RNG states or generate inputs.

sc_scope_scenarios <- function() c("BASELINE", "DONOR_INDEPENDENT",
  "DONOR_MAGNITUDE", "DONOR_DIRECTIONAL", "CELL_INDEPENDENT",
  "CELL_MAGNITUDE", "CELL_DIRECTIONAL", "EXTRA_NB_NOISE")

sc_scope_profile <- function(q) {
  scrope_assert(is.numeric(q) && length(q)>0L && all(is.finite(q)) &&
    all(q>=0 & q<=1), "profile quantiles must lie in [0,1]")
  log(4)*4^q/3
}

sc_scope_quantiles <- function(alignment, predictor, independent = NULL) {
  scrope_assert(alignment %in% c("INDEPENDENT","MAGNITUDE","DIRECTIONAL") &&
    is.numeric(predictor) && all(is.finite(predictor)) &&
    all(predictor>=-1 & predictor<=1), "invalid scope alignment or predictor")
  if(alignment=="INDEPENDENT") {
    scrope_assert(is.numeric(independent) && length(independent)==length(predictor) &&
      all(is.finite(independent)) && all(independent>=0 & independent<=1),
      "independent profile requires its separate uniform draws")
    return(independent)
  }
  if(alignment=="MAGNITUDE") abs(predictor) else (predictor+1)/2
}

sc_scope_validate_case <- function(case, fixture = FALSE) {
  required <- c("case_id","scenario","family","N","C_mean","layout",
    "baseline_mean","donor_variance","cell_variance","profile_ratio",
    "beta_x","beta_z","gene_panel_rows","outcome_family","nb_size","targets")
  scrope_assert(is.list(case) && all(required%in%names(case)) &&
    all(vapply(case[required],length,0L)==1L), "complete scope case required")
  scrope_assert(case$scenario%in%sc_scope_scenarios() && case$family=="MEAN_ONE_GAMMA" &&
    case$layout=="CONSTANT" && case$baseline_mean==.5 && case$donor_variance==.35 &&
    case$cell_variance==.25 && case$profile_ratio==4 && case$beta_x==0 && case$beta_z==0 &&
    case$gene_panel_rows==1 && case$targets=="x|z" && case$nb_size==1 &&
    case$outcome_family==if(case$scenario=="EXTRA_NB_NOISE")"NEGATIVE_BINOMIAL"else"POISSON",
    "scope scientific parameters differ from accepted design")
  if(fixture) {
    scrope_assert(grepl("^GENERIC_DEMO::SCOPE_",case$case_id) &&
      case$N>=3 && case$N<=24 && case$N==floor(case$N) &&
      case$C_mean>=2 && case$C_mean<=20 && case$C_mean==floor(case$C_mean),
      "scope fixture must use bounded generic dimensions and namespace")
  } else {
    scrope_assert(case$N%in%c(30,50,100,200) && case$C_mean==400 &&
      identical(case$case_id,paste0("EXT26_SCOPE_",case$scenario,"_N",sprintf("%03d",case$N),"_NULL")),
      "scope case identity or registered dimensions differ")
  }
  invisible(TRUE)
}

sc_scope_moments <- function(donor_variance=.35,cell_variance=.25,
    baseline_mean=.5,nb_size=Inf) {
  scrope_assert(all(is.finite(donor_variance)) && all(donor_variance>0) &&
    all(is.finite(cell_variance)) && all(cell_variance>0) &&
    is.finite(baseline_mean) && baseline_mean>0 && length(nb_size)==1L && nb_size>0,
    "invalid scope moment parameters")
  second_intensity <- baseline_mean^2*(1+donor_variance)*(1+cell_variance)
  list(mean=baseline_mean,variance=baseline_mean+second_intensity-baseline_mean^2+
    if(is.finite(nb_size))second_intensity/nb_size else 0,
    same_donor_covariance=baseline_mean^2*donor_variance)
}

sc_scope_generate_input <- function(case,role_states,scope="REGISTERED",keep_trace=FALSE) {
  fixture <- identical(scope,"VALIDATION_FIXTURE")
  sc_scope_validate_case(case,fixture)
  scrope_validate_roles(role_states)
  input_id <- attr(role_states,"input_id")
  used_roles <- character()
  draw <- function(role,callback) {
    scrope_assert(role%in%names(role_states) && !role%in%used_roles,
      "unregistered or repeated scope role")
    used_roles <<- c(used_roles,role)
    scrope_with_rng(callback,state=role_states[[role]])
  }
  sizes <- rep(as.integer(case$C_mean),as.integer(case$N))
  n <- sum(sizes)
  donor_index <- rep(seq_len(case$N),sizes)
  donor_ids <- paste0(input_id,"::",sprintf("D%03d",seq_len(case$N)))
  cell_ids <- paste0(input_id,"::",sprintf("C%07d",seq_len(n)))
  z <- draw("donor_predictor",function()stats::runif(case$N,-1,1))
  x <- draw("cell_predictor",function()stats::runif(n,-1,1))
  donor_variance <- rep(case$donor_variance,case$N)
  cell_variance <- rep(case$cell_variance,n)
  profile_q <- NULL
  active <- strsplit(case$scenario,"_",fixed=TRUE)[[1L]]
  if(active[[1L]]%in%c("DONOR","CELL")) {
    predictor <- if(active[[1L]]=="DONOR")z else x
    independent <- if(active[[2L]]=="INDEPENDENT")
      draw("G001.mechanism",function()stats::runif(length(predictor))) else NULL
    profile_q <- sc_scope_quantiles(active[[2L]],predictor,independent)
    if(active[[1L]]=="DONOR") donor_variance<-case$donor_variance*sc_scope_profile(profile_q)
    else cell_variance<-case$cell_variance*sc_scope_profile(profile_q)
  }
  donor <- draw("G001.donor",function()stats::rgamma(case$N,
    shape=1/donor_variance,rate=1/donor_variance))
  cell <- draw("G001.cell",function()stats::rgamma(n,
    shape=1/cell_variance,rate=1/cell_variance))
  mu <- case$baseline_mean*donor[donor_index]*cell
  scrope_assert(all(is.finite(mu)) && all(mu>=0),"invalid scope intensity; no redraw")
  y <- draw("G001.outcome",function() {
    if(case$outcome_family=="NEGATIVE_BINOMIAL")
      stats::rnbinom(n,mu=mu,size=case$nb_size) else stats::rpois(n,lambda=mu)
  })
  scrope_assert(all(is.finite(y)) && all(y>=0) && all(y<=2^53) && all(y==floor(y)),
    "scope count overflow; no redraw")
  pred <- cbind("(Intercept)"=1,x=x,z=z[donor_index]);rownames(pred)<-cell_ids
  scrope_assert(qr(pred)$rank==ncol(pred),"rank-deficient scope design; no redraw")
  count <- matrix(as.double(y),1L,n,dimnames=list("G001_TARGET",cell_ids))
  id <- setNames(donor_ids[donor_index],cell_ids)
  donor_counts <- t(rowsum(t(count),group=factor(id,levels=donor_ids),reorder=FALSE))
  scrope_assert(all(is.finite(donor_counts)) && all(donor_counts<2^53),
    "scope donor sums exceed exact integer bound; no redraw")
  genes <- data.frame(gene_order=1L,gene_id="G001_TARGET",gene_role="target",
    baseline_mean_multiplier=1,beta_x=0,beta_z=0,stringsAsFactors=FALSE)
  trace <- if(keep_trace)list(donor=donor,cell=cell,donor_variance=donor_variance,
    cell_variance=cell_variance,profile_q=profile_q,conditional_mean=mu)else NULL
  list(count=count,id=id,pred=pred,offset=setNames(rep(1,n),cell_ids),
    truth=c(x=0,z=0),case=case,call_case=list(plan_case_id=case$case_id,plan_block="SCOPE"),
    layout=list(donors=data.frame(donor_id=donor_ids,donor_index=seq_len(case$N),
      cell_count=sizes,z=z),cell_id=cell_ids,donor_index=donor_index,
      within_donor_index=sequence(sizes)),gene_metadata=genes,donor_counts=donor_counts,
    component_trace=trace,provenance=list(input_id=input_id,
      namespace=attr(role_states,"namespace"),formal_contribution=if(fixture)0L else 1L,
      scope=scope,role_states=role_states,roles_used=used_roles,
      roles_reserved_not_used=setdiff(names(role_states),used_roles),
      storage_contract="FULL_SINGLE_GENE_INPUT_CONTINUOUS_PREDICTORS_V1",
      profile_matching="IDENTICAL_POPULATION_DISTRIBUTION_NOT_SAMPLE_MATCHED",
      mean_contract="E_COUNT_GIVEN_X_Z_EQUALS_0.5",
      inference_target_caveat="Generative zero coefficients do not prove a misspecified integrated-likelihood pseudo-target is zero",
      interpretation="implementation_output_not_calibration_evidence"))
}
