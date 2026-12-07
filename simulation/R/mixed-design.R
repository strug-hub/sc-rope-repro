sc_extension_validate_case <- function(case) {
  if (is.list(case) && is.character(case$case_id) && grepl("^EXT26_NEXT_",case$case_id)) {
    needed <- c("case_id","family","mechanism","N","C_mean","lambda_log","v_match",
      "phi","tau_d2","tau_c2","beta_x","beta_z","gene_panel_rows","centering","effect","strength")
    stopifnot(all(needed %in% names(case)),all(vapply(case[needed],length,0L)==1L),
      case$family=="GAMMA",case$mechanism%in%c("DONOR","CELL","BOTH"),
      case$N%in%c(30,50,100,200),case$C_mean==400,case$lambda_log==0,
      case$v_match==1,case$phi==1,case$strength%in%c("MILD","MEDIUM"),
      case$centering%in%c("MEAN_PRESERVING","UNCENTERED"),
      case$effect%in%c("NULL","X102","X105","Z120","Z150"))
    close<-function(a,b)isTRUE(all.equal(as.double(a),as.double(b),tolerance=1e-14))
    variance<-if(case$strength=="MILD")log(1.10)else log(1.25)
    stopifnot(close(case$tau_d2,if(case$mechanism%in%c("DONOR","BOTH"))variance else 0),
      close(case$tau_c2,if(case$mechanism%in%c("CELL","BOTH"))variance else 0))
    fc<-c(NULL=1,X102=1.02,X105=1.05,Z120=1.20,Z150=1.50)[[case$effect]]
    stopifnot(close(case$beta_x,if(grepl("^X",case$effect))log(fc)else 0),
      close(case$beta_z,if(grepl("^Z",case$effect))log(fc)else 0),
      case$gene_panel_rows==if(grepl("^X",case$effect))1L else 100L)
    expected<-paste0("EXT26_NEXT_GAMMA_",case$mechanism,"_",case$strength,"_",
      if(case$centering=="MEAN_PRESERVING")"MP"else"NMP","_N",sprintf("%03d",case$N),"_",case$effect)
    stopifnot(identical(case$case_id,expected))
    if(case$effect!="NULL")stopifnot(case$strength=="MEDIUM",case$mechanism=="BOTH",
      case$centering=="MEAN_PRESERVING")
    return(invisible(TRUE))
  }
  needed <- c("case_id", "family", "mechanism", "N", "C_mean", "lambda_log",
    "v_match", "phi", "tau_d2", "tau_c2", "beta_x", "beta_z",
    "gene_panel_rows", "centering", "effect")
  stopifnot(is.list(case), all(needed %in% names(case)),
    all(vapply(case[needed], length, 0L) == 1L),
    grepl("^EXT26_", case$case_id), case$N %in% c(30,50,100,200),
    case$C_mean == 400, case$gene_panel_rows %in% c(1L,100L),
    case$centering %in% c("MEAN_PRESERVING", "UNCENTERED"),
    case$effect %in% c("NULL", "X102", "X105", "Z120", "Z150"))
  close <- function(a,b) isTRUE(all.equal(as.double(a),as.double(b),tolerance=1e-14))
  fc <- c(NULL=1,X102=1.02,X105=1.05,Z120=1.20,Z150=1.50)[[case$effect]]
  stopifnot(close(case$beta_x,if(grepl("^X",case$effect))log(fc)else 0),
    close(case$beta_z,if(grepl("^Z",case$effect))log(fc)else 0))
  if(case$mechanism == "BOTH") {
    levels <- c(MILD=log(1.25),MIDDLE=log(2),STRONG=2)
    strength <- names(levels)[vapply(levels,function(x)close(x,case$tau_d2),FALSE)]
    stopifnot(case$family == "GAMMA",length(strength)==1L,
      close(case$tau_c2,case$tau_d2),case$lambda_log==0,
      case$v_match==1,case$phi==1)
    expected <- paste0("EXT26_GAMMA_BOTH_",strength,"_",
      if(case$centering=="MEAN_PRESERVING")"MP"else"NMP",
      "_N",sprintf("%03d",case$N),"_",case$effect)
    stopifnot(identical(case$case_id,expected))
    if(case$effect!="NULL")stopifnot(case$N==200,strength=="MIDDLE",
      case$centering=="MEAN_PRESERVING")
  } else {
    stopifnot(case$mechanism=="REF",case$family%in%c("GAMMA","LOGNORMAL"),
      case$N==200,case$effect=="NULL",case$tau_d2==0,case$tau_c2==0,
      case$v_match%in%c(.1,1),case$phi%in%c(.1,1),
      close(case$lambda_log,(1-case$v_match)/2),case$centering=="MEAN_PRESERVING")
    token<-function(x)if(x==1)"1"else"0p1"
    stopifnot(identical(case$case_id,paste0("EXT26_DISP_",case$family,
      "_V",token(case$v_match),"_PHI",token(case$phi),"_N200_NULL")))
  }
  stopifnot(case$gene_panel_rows==if(grepl("^X",case$effect))1L else 100L)
  invisible(TRUE)
}
