# Balanced, independent quadrature panels are the uncertainty units.
# Missing pieces and statistical failures cannot qualify a design cell.
summary_file <- function(out,id) file.path(out,"summaries",sprintf("case-%04d.rds",id))
collapse_parts <- function(pieces) {
  cols <- unique(unlist(lapply(pieces,function(z) colnames(z$x))))
  rows <- lapply(pieces,function(z) {
    xx <- matrix(NA_real_,nrow(z$x),length(cols),dimnames=list(NULL,cols))
    if(ncol(z$x)) xx[,colnames(z$x)] <- z$x
    cbind(grid=z$grid,rep=z$rep,xx)
  })
  x <- do.call(rbind,rows)
  x[order(x[,"grid"],x[,"rep"]),,drop=FALSE]
}
panel_ci <- function(y,grid,diff=FALSE) {
  n <- length(y); mu <- mean(y)
  g <- as.vector(tapply(y,grid,mean)); G <- length(g)
  se <- sd(g)/sqrt(G)
  # A floor for conditional simulation noise plus a nondegenerate bound at 0/1.
  h <- qt(.975,G-1)*se
  pq <- function(p) {
    z2 <- qnorm(.975)^2
    (p+z2/(2*n)+c(-1,1)*sqrt(p*(1-p)*z2/n+z2^2/(4*n^2)))/(1+z2/n)
  }
  a <- if(diff) mu+c(-1,1)*max(h,1.96*sd(y)/sqrt(n),4/n) else pq(mu)
  c(rate=mu,mcse=se,lo=max(if(diff) -1 else 0,min(mu-h,a[1])),hi=min(1,max(mu+h,a[2])))
}
extract4 <- function(x,p) {
  y <- x[,paste0(p,methods4),drop=FALSE]; colnames(y) <- methods4; y
}
case_tables <- function(case,x,cfg) {
  G <- cfg$G; B <- cfg$B; N <- nrow(x)
  grid <- x[,"grid"]; r <- x[,"rep"]
  stopifnot(N==case$reps,all(table(grid)==case$per_grid),length(unique(grid))==G,
    identical(as.integer(r),rep(seq_len(case$per_grid),G)))
  ranks <- extract4(x,"rank_")
  stopped <- x[,"used"]<B
  stopifnot(all(is.finite(ranks)),all(ranks>=1 & ranks<=B+1),
            all(ranks[stopped,,drop=FALSE]>.1*(B+1)),
            all(extract4(x,"half_")[stopped,,drop=FALSE]>.1*(B+1)))
  # Use all available first resamples within a grid. Unlike individual rank
  # inference, this intentionally changes the reference distribution.
  wp <- ranks
  for(g in seq_len(G)) {
    sel <- grid==g
    wp[sel,] <- loo_rank(extract4(x[sel,],"obs_"),extract4(x[sel,],"star_"))
  }
  null <- case$family=="null"
  levels <- if(B<99) .05 else c(.01,.05,.10)
  rates <- pairs <- grids <- list()
  for(level in levels) {
    y <- ranks<=floor(level*(B+1))
    for(j in 1:4) {
      ci <- panel_ci(y[,j],grid)
      band <- if(level==.05) .01 else if(level==.01) .005 else .015
      outcome <- if(!null) "power_or_stress" else if(ci[3]>=level-band && ci[4]<=level+band)
        "within" else if(ci[3]>level+band) "liberal" else if(ci[4]<level-band) "conservative" else "unresolved"
      rates[[length(rates)+1L]] <- data.frame(level=level,method=methods4[j],as.list(ci),
          status=outcome,mean_B=mean(x[,"used"]),rank_censored=mean(stopped),
          ties_observed=sum(x[,paste0("ties_",methods4[j])]),row.names=NULL)
      grids[[length(grids)+1L]] <- data.frame(level=level,method=methods4[j],grid=1:G,
           rate=as.vector(tapply(y[,j],grid,mean)))
    }
    for(j in 1:3) for(k in (j+1):4) {
      delta <- y[,j]-y[,k]
      z <- panel_ci(delta,grid,TRUE)
      # Approximate paired inference, with finite-sample floor on the SE.
      se <- max(z[2],sd(delta)/sqrt(N),2/N)
      pairs[[length(pairs)+1L]] <- data.frame(level=level,method=methods4[j],other=methods4[k],
        difference=z[[1]],grid_mcse=z[[2]],lo=z[[3]],hi=z[[4]],only_first=mean(delta>0),
        only_second=mean(delta<0),discordant=mean(delta!=0),either=mean(y[,j]|y[,k]),
        p=2*pt(-abs(mean(delta))/se,df=G-1))
    }
  }
  sens <- list()
  add_sens <- function(variant,A,den,ix=rep(TRUE,N),censored=FALSE) {
    z <- A/den
    base <- ranks[ix,,drop=FALSE]/(B+1)
    for(j in 1:4) {
      delta <- (z[,j]<=.05)-(base[,j]<=.05)
      ci <- panel_ci(delta,grid[ix],TRUE)
      sens[[length(sens)+1L]] <<- data.frame(variant=variant,method=methods4[j],paired_N=sum(ix),
          resolution=1/den,base_rate=mean(base[,j]<=.05),new_rate=mean(z[,j]<=.05),
          difference=ci[[1]],grid_mcse=ci[[2]],lo=ci[[3]],hi=ci[[4]],
          flips=mean(abs(delta)),mean_abs_p_change=if(censored) NA_real_ else mean(abs(z[,j]-base[,j])))
    }
  }
  if(cfg$short+1>=20) add_sens("short_B",extract4(x,"short_"),cfg$short+1,censored=any(stopped))
  add_sens("half_L",extract4(x,"half_"),B+1,censored=any(stopped))
  if(case$per_grid>=20) add_sens("warp_LOO",wp,case$per_grid,censored=any(stopped))
  if(case$sensitivity) {
    ix <- r<=cfg$n_diag
    for(v in c("more","grid","mu075","mu200","raw","units",if(null) "oracle")) {
      add_sens(v,extract4(x[ix,,drop=FALSE],paste0(v,"_")),if(v=="more") 2*(B+1) else B+1,ix)
    }
  }
  a <- x[,"alpha"]; interior <- x[,"low"]+x[,"high"]==0
  fit <- data.frame(mean_alpha=mean(a),sd_alpha=sd(a),q025=quantile(a,.025,names=FALSE),
       q975=quantile(a,.975,names=FALSE),low=mean(x[,"low"]),high=mean(x[,"high"]),
       mean_boot_clip_uncut=if(any(x[,"uncut"]==1)) mean(x[x[,"uncut"]==1,"boot_clip"]) else NA_real_,median_condition=median(x[,"condition"]),
       max_score=if(any(interior)) max(x[interior,"score"]) else NA_real_,
       max_degree=max(x[,"degree"]),max_bound=max(x[,"bound"]),max_indicator=max(x[,"indicator"]),
       max_retries=max(x[,"retries"]))
  pop <- model_target(case$n,case$m,2*case$alpha,case$model)
  fit$target_mean_factor <- pop$mean_factor
  fit$target_gap <- pop$gap
  fit$unrestricted_target <- pop$pseudo_alpha
  fit$target_interior <- pop$interior
  fit$mean_gap <- mean(x[,"gap"])
  fit$bias_to_unrestricted <- mean(a)-pop$pseudo_alpha
  fit$mcse_mean_alpha <- sd(a)/sqrt(N)
  fit$rmse_to_unrestricted <- sqrt(mean((a-pop$pseudo_alpha)^2))
  err <- calibration <- NULL
  if(null) {
    error <- cbind(alpha=a/case$alpha-1,x[,c("scale_err","prec_err","mean_err")])
    err <- data.frame(relative_bias_alpha=mean(error[,1]),mcse_bias_alpha=sd(error[,1])/sqrt(N),
      as.list(setNames(sqrt(colMeans(error^2)),paste0("rmse_",colnames(error)))),
      as.list(setNames(apply(error^2,2,sd)/(2*sqrt(N)*sqrt(colMeans(error^2))),paste0("se_rmse_",colnames(error)))),
      as.list(colMeans(x[,c("cover_a","cover_s","cover_o")])))
    calibration <- do.call(rbind,lapply(1:4,function(j) {
      pp <- cumsum(tabulate(ranks[,j],nbins=B+1))/N
      delta <- pp-seq_len(B+1)/(B+1)
      data.frame(method=methods4[j],p=seq_len(B+1)/(B+1),cdf=pp,gap=delta)
    }))
  }
  hist <- array(0L,c(G,4L,B+1L))
  ranks[stopped,] <- B+1L
  for(j in 1:4) hist[,j,] <- matrix(tabulate(grid+G*(ranks[,j]-1L),nbins=G*(B+1)),nrow=G)
  list(hist=hist,rates=do.call(rbind,rates),pairs=do.call(rbind,pairs),grids=do.call(rbind,grids),
       sensitivity=do.call(rbind,sens),fit=fit,estimation=err,cdf=calibration)
}
reduce_case <- function(out,j,case,cfg,tag) {
  pieces <- lapply(seq_len(nrow(j)),function(i) get_piece(out,j[i,],tag))
  absent <- vapply(pieces,is.null,TRUE)
  pieces <- pieces[!absent]
  bad <- do.call(rbind,lapply(pieces,function(z) {
    k <- nzchar(z$error)
    if(any(k)) data.frame(grid=z$grid,rep=z$rep[k],error=z$error[k])
  }))
  planned <- case$reps
  attempted <- sum(vapply(pieces,function(p) length(p$rep),0L))
  invalid <- NROW(bad); ok <- !any(absent) && !invalid && attempted==planned
  tabs <- list(completion=data.frame(planned=planned,attempted=attempted,missing=planned-attempted,
                                      invalid=invalid,complete=ok),errors=bad)
  if(ok) tabs <- c(tabs,case_tables(case,collapse_parts(pieces),cfg)) else {
    valid <- attempted-invalid
    ranks <- if(valid>0L) {
      all <- collapse_parts(pieces)
      mat <- extract4(all,"rank_")
      mat[complete.cases(mat),,drop=FALSE]
    } else matrix(numeric(),0L,4L)
    stopifnot(nrow(ranks)==valid)
    tabs$bounds <- do.call(rbind,lapply(c(.01,.05,.10),function(level) {
      count <- colSums(ranks<=floor(level*(cfg$B+1)))
      data.frame(method=methods4,level=level,valid=valid,planned=planned,
        min_rate=count/planned,max_rate=(count+planned-valid)/planned,row.names=NULL)
    }))
  }
  save_atomic(list(tag=tag,tabs=tabs),summary_file(out,case$id))
  ok
}
report <- function(out) {
  f <- file.path(out,"plan.rds"); p <- readRDS(f); d <- p$d
  tag <- unname(tools::md5sum(f))
  # Version the report so that partial results cannot inherit stale tables.
  stage <- tempfile(pattern="report-",tmpdir=out)
  stopifnot(dir.create(stage))
  have <- file.exists(part_path(out,p$jobs))
  missing_ids <- unique(p$jobs$id[!have])
  tabs <- lapply(d$id,function(i) {
    z <- tryCatch(readRDS(summary_file(out,i)),error=function(e) NULL)
    if(is.null(z) || !identical(z$tag,tag) || (i%in%missing_ids && isTRUE(z$tabs$completion$complete))) return(list(completion=data.frame(
      planned=d$reps[i],attempted=NA,missing=NA,invalid=NA,complete=FALSE)))
    z$tabs
  })
  collect <- function(key) {
    tt <- lapply(tabs,"[[",key)
    use <- which(lengths(tt)>0L)
    if(length(use)) {
      a <- do.call(rbind,tt[use]); a$id <- rep(use,vapply(tt[use],nrow,0L))
      cbind(d[a$id,c("id","model","m","n","alpha","scale","family","null_id")],a[names(a)!="id"])
    }
  }
  write_tab <- function(a,key) if(NROW(a)) write.csv(a,file.path(stage,paste0(key,".csv")),row.names=FALSE)
  completion <- collect("completion"); write_tab(completion,"completion")
  ok <- all(completion$complete)
  for(k in c("rates","grids","fit","estimation","sensitivity","errors","bounds","cdf")) {
    a <- collect(k)
    write_tab(a,k)
    if(k=="rates") rates <- a
  }
  pair <- collect("pairs")
  if(NROW(pair)) {
    key <- function(i,j,k) paste(i,j,k)
    status <- setNames(rates$status,key(rates$id,rates$method,rates$level))
    pair$matched_sizes <- status[key(pair$null_id,pair$method,pair$level)]=="within" &
                          status[key(pair$null_id,pair$other,pair$level)]=="within"
    pair$holm <- NA_real_
    keep <- pair$family%in%c("alternative","local") & pair$level==.05
    if(any(keep)) pair$holm[keep] <- p.adjust(pair$p[keep],"holm",
          n=6L*sum(d$family%in%c("alternative","local")))
    write_tab(pair,"pairs")
  }
  write_tab(adjusted_summary(d,tabs,p$cfg$B),"adjusted")
  text <- c(if(ok) "COMPLETE" else "INCOMPLETE. No confirmatory use.",
            paste("Profile",p$s$profile),paste("Complete settings",sum(completion$complete),"of",nrow(d)),
            paste("Planned outer samples",sum(d$reps)),
            paste("Known statistical failures",sum(completion$invalid,na.rm=TRUE)),
            "Read completion.csv and the project README before interpreting results.")
  writeLines(text,file.path(stage,"STATUS.txt"))
  writeLines(basename(stage),file.path(out,"LATEST.txt"))
  cat(paste(text,collapse="\n"),"\n",stage,"\n")
  ok
}
