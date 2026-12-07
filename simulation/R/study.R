# Called from scripts/simulate.R. Each physical input has an absolute stream rank.
read_study_design <- function(directory) {
  read_chars <- function(file) read.csv(file.path(directory,file), colClasses="character",
                                        na.strings=NULL, check.names=FALSE)
  read_rows <- function(file) read.csv(file.path(directory,file), stringsAsFactors=FALSE)
  list(focused=read_chars("CASE_REGISTRY.csv"), genes=read_chars("PSEUDOBULK_GENE_PANEL.csv"),
       ranges=read_rows("ALLOCATION_RANGES.csv"), replacements=read_rows("replacements.csv"),
       cases=data.table::rbindlist(lapply(c("reference.csv","extension.csv","main.csv","scope.csv"),
                                          read_rows),fill=TRUE))
}

generate_study_input <- function(input, replicate, states, design, needs_edgeR) {
  parts <- strsplit(input,"::",fixed=TRUE)[[1]]
  source_case <- parts[length(parts)-1L]
  if (parts[1] == "SCROPEV3F") {
    case <- as.list(design$focused[match(source_case,design$focused$plan_case_id),,drop=FALSE])
    v3f_gen_bind_case(case,design$focused)
    p <- v3f_gen_case_parameters(case)
    ranges <- design$ranges
    allocated <- any(ranges$plan_case_id == source_case & ranges$fit_group == "EDGER_QL" &
      ranges$allocation_kind == "primary_fit_group" & ranges$rep_start <= replicate & ranges$rep_end >= replicate)
    panel <- v3f_gen_panel_definition(design$genes, allocated, p)
    if (needs_edgeR && !allocated) {
      stopifnot(source_case %in% c("FOCUSED_002","FOCUSED_006","FOCUSED_010"),
                p$N == 50L, p$block == "B", p$beta_x == 0, p$beta_z == 0)
      panel <- design$genes
      panel$beta_x <- panel$beta_z <- 0
      panel$baseline_mean_multiplier <- as.double(panel$baseline_mean_multiplier)
    }
    data <- v3formal_generate_bound(p,panel,states,12000000L,case,nrow(panel)==100)
    data$truth <- c(x=p$beta_x,z=p$beta_z)
    return(data)
  }
  if ("REPLACE" %in% parts) source_case <- design$replacements$source_case[match(input,design$replacements$input)]
  case <- as.list(design$cases[which(design$cases$case_id == source_case),])
  stopifnot(length(case$case_id)==1L)
  if (startsWith(source_case,"EXT26_SCOPE_")) return(sc_scope_generate_input(case,states))
  scrope_generate_input(case,states)
}

# Estimates and unavailability for one fit. Optional tests retain candidate tails
# and their qualification status in separate columns.
endpoint <- function(target, test, estimate=NA_real_, se=NA_real_, p=NA_real_,
                     available=FALSE, status="", candidate_p=NA_real_, statistic=NA_real_,
                     lower=NA_real_, upper=NA_real_) {
  scalar <- function(x) if (length(x)==1L) x else NA_real_
  data.frame(target=target,test=test,estimate=scalar(estimate),se=scalar(se),
             p=if (isTRUE(available)) scalar(p) else NA_real_,available=isTRUE(available),
             status=as.character(status),candidate_p=scalar(candidate_p),statistic=scalar(statistic),
             lower=scalar(lower),upper=scalar(upper))
}
scrope_endpoints <- function(fit, targets, kind) {
  rows <- list()
  for (target in targets) {
    if (kind=="WALD") {
      co <- fit$coefficient_availability
      a <- co[co$gene=="G001_TARGET" & co$coefficient==target,,drop=FALSE]
      stopifnot(nrow(a)==1L)
      beta <- if (isTRUE(a$point_available)) a$beta else NA_real_
      for (family in c("model","robust")) {
        model <- family=="model"
        se <- if (model) a$model_se else a$robust_se
        cov <- if (model) a$model_covariance_available else a$covariance_available
        if (!isTRUE(cov) || !is.finite(se) || se<=0) se <- NA_real_
        prob <- if (model) a$model_p_value else a$p_value
        avail <- if (model) a$model_available else a$available
        stat <- if (model) a$model_statistic else a$statistic
        if (!isTRUE(if(model) avail else a$statistic_available)) stat <- NA_real_
        interval <- if (model) a$model_interval_available else a$interval_available
        half <- if (isTRUE(interval)) qnorm(.975)*se else NA_real_
        ok <- isTRUE(avail) && is.finite(prob) && prob>=0 && prob<=1
        rows <- c(rows,list(endpoint(target,family,beta,se,prob,ok,
          a$route,statistic=stat,lower=beta-half,upper=beta+half)))
      }
    } else for (test in if(kind=="HL_SCORE") "score" else c("score","lrt")) {
      st <- fit$test_status
      ix <- which(st$gene=="G001_TARGET" & st$contrast==target & st$test==test)
      stopifnot(length(ix)<=1L)
      if (kind=="HL_SCORE") {
        s <- fit$summary
        j <- which(s$gene=="G001_TARGET")
        prob <- s[[paste0("p_hl_score_",target)]][j]
        stat <- s[[paste0("hl_score_adj_",target)]][j]
      } else {
        d <- fit$lrt_details
        j <- which(d$gene=="G001_TARGET" & d$contrast==target)
        prob <- if(test=="score") d$score_p_value[j] else d$p_value[j]
        stat <- if(test=="score") d$score_stat[j] else d$stat[j]
      }
      ok <- length(ix)==1L && isTRUE(st$success[ix]) && length(prob)==1L && is.finite(prob)
      status <- if(length(ix)) as.character(st$status[ix]) else "unavailable"
      rows <- c(rows,list(endpoint(target,if(test=="score") "Score" else "Pace",
        p=prob,available=ok,status=status,candidate_p=prob,statistic=stat)))
    }
  }
  do.call(rbind,rows)
}

fit_study_method <- function(data, job, states) {
  workflow <- job$workflow
  targets <- strsplit(job$targets,"|",fixed=TRUE)[[1]]
  state <- states[[paste0("method.",workflow)]]
  if (job$kind=="NATIVE") {
    envelope <- scrope_with_rng(function() sc_run_method(data,workflow,targets),state=state)
    extracted <- sc_extract(envelope,data,workflow,targets)
    rows <- lapply(extracted$requests,function(request) {
      v <- request$numeric_payload
      value <- function(fields) {
        for (field in fields) if (!is.null(v[[field]])) return(v[[field]])
        NA_real_
      }
      endpoint(request$target,request$method_route,value(c("estimate","estimate_log")),
        value("se"),value(c("native_tail","native_max_tail")),request$tail_available,
        request$terminal_state,statistic=value(c("statistic","F")),
        lower=value("interval_lower_95"),upper=value("interval_upper_95"))
    })
    return(list(tests=do.call(rbind,rows),dispersion=NULL))
  }
  settings <- pilot_fixed(workflow)
  if (job$kind=="JLN_SCORE_PACE") {
    settings$additional_tests <- c("score","lrt")
    settings$lrt_details <- settings$keep_diagnostics <- TRUE
  } else if (job$kind=="HL_SCORE") settings$additional_tests <- "score"
  args <- c(list(count=data$count["G001_TARGET",,drop=FALSE],id=as.character(data$id),
                 pred=data$pred,offset=as.double(data$offset)),settings)
  fit <- tryCatch(scrope_with_rng(function() do.call(scRoPE::scrope,args),state=state),error=identity)
  if (inherits(fit,"error")) {
    labels <- switch(job$kind,WALD=c("model","robust"),HL_SCORE="Score",JLN_SCORE_PACE=c("Score","Pace"))
    failures <- lapply(targets,function(target) do.call(rbind,lapply(labels,function(label)
      endpoint(target,label,status=paste("fit error",conditionMessage(fit),sep=": ")))))
    return(list(tests=do.call(rbind,failures),dispersion=NULL))
  }
  list(tests=scrope_endpoints(fit,targets,job$kind),dispersion=fit$overdispersion)
}

check_fit_software <- function(workflows) {
  packages <- c(JLN_PRIMARY="scRoPE",PGMM="scRoPE",CORRECTED_HL="scRoPE",
                NEBULA_LN="nebula",NEBULA_HL="nebula",EDGER_QL="edgeR",DEVIL="devil")
  versions <- c(scRoPE="0.4.1",nebula="1.5.3",edgeR="4.6.1",devil="0.99.0")
  for (pkg in unique(unname(packages[workflows]))) {
    if (!requireNamespace(pkg,quietly=TRUE) || utils::packageVersion(pkg)!=versions[[pkg]])
      stop(sprintf("Install %s %s for the selected methods",pkg,versions[[pkg]]))
  }
}

summarize_study <- function(results) {
  x <- data.table::as.data.table(results)
  x[, {
    valid <- available & is.finite(p)
    points <- is.finite(estimate)
    usable_se <- is.finite(se) & se>0 & points
    bounds <- is.finite(lower) & is.finite(upper) & is.finite(truth)
    list(requested=.N, available=sum(valid), rejected=if(all(estimation_only)) NA_integer_ else sum(p[valid]<.05),
         rejection_fraction=if(any(valid)) mean(p[valid]<.05) else NA_real_,
         estimates=sum(points), mean_estimate=if(any(points)) mean(estimate[points]) else NA_real_,
         empirical_sd=sd(estimate[points]), mean_se=if(any(usable_se)) mean(se[usable_se]) else NA_real_,
         interval_count=sum(bounds), generative_coverage=if(any(bounds))
           mean(lower[bounds]<=truth & truth<=upper[bounds]) else NA_real_)
  },by=.(case_id,workflow,kind,target,test,truth,estimation_only)]
}
