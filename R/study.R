# Study design and the unit of work. Seed blocks depend on scenario, grid and
# replicate only. Every grid is independent, with common nodes within a grid.
study_design <- function(profile="production") {
  cases <- list()
  add <- function(m,n,a,model="W",scale="I",label="base") {
    cases[[length(cases)+1L]] <<- data.frame(m=as.integer(m),n=as.integer(n),
      alpha=as.numeric(a),model=model,scale=scale,regime=label)
  }
  catlg <- model_catalog()
  for(m in 2:3) {
    floor_a <- m-.5
    info <- sum(trigamma(floor_a-(seq_len(m)-1)/2))-m/floor_a
    for(n in c(10,25,50,100,250,500)) {
      for(a in c(floor_a+.005,floor_a+.05,floor_a+1.2/sqrt(n*info),m,m+2,10,50,200))
        add(m,n,a,label=if(a<m) "boundary" else "interior")
      if(n%in%c(10,50,250))
        for(a in c(floor_a+0.5/n^2,95*n,110*n)) add(m,n,a,label="guard")
      if(n%in%c(25,50,100,250)) {
        for(sc in c("corr","diagonal","rotated","dense","heterogeneous"))
          for(a in c(floor_a+.05,m+2,50)) add(m,n,a,scale=sc,label="scale")
      }
    }
    for(n in c(10,25,50,100,250))
      for(model in catlg$model[catlg$family %in% c("alternative","local") & catlg$tier!="ebner"])
        add(m,n,m+2,model)
    for(n in c(25,100,250)) {
      for(model in c("mixture_weak","directional_weak","inverse","log_scale","bartlett_skew",
                     "bartlett_m4_strong","matrix_beta","nc_rank1","tail_f16","scatter_t5")) {
        for(a in c(m,10,50)) add(m,n,a,model,label="shape")
        if(model%in%c("mixture_weak","directional_weak","bartlett_skew"))
          for(sc in c("corr","rotated","dense")) add(m,n,m+2,model,sc,"scale")
      }
    }
    for(n in c(50,100))
      for(model in catlg$model[catlg$family=="stress"]) add(m,n,m+2,model,label="stress")
    for(model in c("W","mixture_weak","matrix_beta","bartlett_m6_strong","local_scale"))
      add(m,500,m+2,model,label="long")
  }
  for(a in c(1.55,2,2.91,3.45,7.5,10))
    for(sc in c("I","corr","heterogeneous")) add(2,42,a,scale=sc,label="voice")
  # The original seven examples at n=100, alpha=5, and additional strengths.
  # In this block identity precision corresponds to R scale I/2.
  for(m in 2:3) {
    use <- catlg$tier=="ebner" & (m==2 | !catlg$only2)
    for(n in c(10L,25L,50L,100L,250L)) {
      for(model in c("W",catlg$model[use])) add(m,n,5,model,"Ebner","ebner")
      if(n%in%c(25,100)) for(a in c(m,10))
        for(model in c("W",catlg$model[use & catlg$default])) add(m,n,a,model,"Ebner","ebner_shape")
    }
  }
  z <- do.call(rbind,cases)
  z <- z[!duplicated(z[c("m","n","alpha","model","scale")]),]
  z$family <- catlg$family[match(z$model,catlg$model)]
  z$sensitivity <- with(z,scale=="I" & n%in%c(25,100) &
    ((model=="W" & alpha %in% c(1.55,2.55,4,5,50)) |
     (alpha==m+2 & model%in%c("mixture_weak","local_scale","bartlett_m4_strong",
                               "directional_weak","tail_f16","matrix_beta"))))
  z$sensitivity <- z$sensitivity | with(z,regime=="ebner" & n%in%c(25,100) &
    model%in%c("W",catlg$model[catlg$default]))
  if(profile!="production") {
    keep <- with(z,n==25 & scale=="I" & ((model=="W" & (alpha==m+2 | alpha==m-.5+.05)) |
           (model%in%c("mixture_weak","local_scale","tail_f6") & alpha==m+2)))
    keep <- keep | with(z,n==100 & regime=="ebner" & (model=="W" |
      (model%in%catlg$model[catlg$default] & ((m==3)==(model=="eb_axes_k1")))))
    if(profile=="pilot") keep <- keep | with(z,n==50 & scale=="I" & alpha==m+2)
    z <- z[keep,]
  }
  rownames(z) <- NULL; z$id <- seq_len(nrow(z))
  key <- with(z,paste(m,n,scale,sprintf("%.14g",alpha),sep="/"))
  null <- which(z$model=="W")
  z$null_id <- null[match(key,key[null])]
  stopifnot(!anyNA(z$null_id),!anyDuplicated(key[null]),nrow(z)<1500L)
  z[c("id","family","regime","model","m","n","alpha","scale","null_id","sensitivity")]
}
settings <- function(profile) {
  switch(profile,
    production=list(G=24L,B=999L,L=256L,short=199L,unit=100L,diag=4L,seed=330000L),
    pilot=list(G=8L,B=199L,L=128L,short=99L,unit=20L,diag=2L,seed=730000L),
    smoke=list(G=2L,B=19L,L=12L,short=9L,unit=2L,diag=1L,seed=1130000L),
    stop("Invalid profile"))
}
make_grid <- function(case,grid,cfg) {
  # One stream for the two disjoint node sets. Each replicate starts at a
  # separate substream of the next stream, regardless of early stopping.
  rng4(cfg$seed+100L*case$id+grid)
  seed <- parallel::nextRNGStream(.Random.seed)
  T <- make_nodes(case$m,2L*cfg$L)$T
  list(main=as_nodes(T[,,seq_len(cfg$L),drop=FALSE]),
       second=as_nodes(T[,,cfg$L+seq_len(cfg$L),drop=FALSE]),seed=seed)
}
grid_variants <- function(g) {
  m <- g$main$m
  list(g$main,g$second,as_nodes(g$main$T*.75/1.25),as_nodes(g$main$T*2/1.25))
}
# The short-B / half-L comparisons are on all primary trials.
evaluate_at <- function(fit,g) {
  ans <- four_parts(fit,g)
  full <- c(colMeans(ans$sq),moment=ans$moment)
  half <- c(colMeans(ans$sq[seq_len(g$L%/%2L),,drop=FALSE]),moment=ans$moment)
  list(full=full,half=half,d=ans$diagnostic)
}
prefix4 <- function(p,x) setNames(as.numeric(x),paste0(p,methods4))
compare4 <- function(obs,ref) as.integer(ref>=obs)
one_trial <- function(case,gr,cfg,r) {
  m <- case$m; a <- case$alpha; n <- case$n; B <- cfg$B
  X <- draw_spd(n,m,2*a,case$model,case$scale)
  f <- fit_wishart(X)
  o <- evaluate_at(f,gr$main)
  diagnostic <- case$sensitivity && r<=cfg$n_diag
  no_cut <- diagnostic || case$family=="null" || (r-1L)%%10L==0L
  if (diagnostic) {
    gv <- grid_variants(gr)
    other <- vapply(gv[2:4],function(g) stat4(f,g),o$full)
    alt_rank <- matrix(1L,4,3)
    more <- raw <- oracle <- rep(1L,4)
    # Change units through a fixed nonorthogonal congruence.
    A <- t(chol(model_scale(m,"heterogeneous")))
    rot <- stat4(fit_wishart(sym_batch(X,A)),gr$main)
    trans <- rep(1L,4)
    R <- t(chol(f$Sigma))*sqrt(2)
  }
  ranks <- small <- half <- rep(1L,4)
  worst <- o$d; clips <- 0L; ties <- integer(4)
  for(b in seq_len(B)) {
    Y <- rWishart(n,2*f$alpha,diag(m)/2)
    fitb <- fit_wishart(Y,FALSE)
    q <- evaluate_at(fitb,gr$main)
    if(b==1L) first <- q$full
    ranks <- ranks+compare4(o$full,q$full)
    half <- half+compare4(o$half,q$half)
    if(b<=cfg$short) small <- ranks
    ties <- ties+(o$full==q$full)
    clips <- clips+(fitb$lower_hit || fitb$upper_hit)
    worst <- pmax(worst,q$d)
    if(diagnostic) {
      alt_rank <- alt_rank+(vapply(gv[2:4],function(g) stat4(fitb,g),o$full)>=other)
      raw <- raw+compare4(o$full,stat4(fit_wishart(sym_batch(Y,R)),gr$main))
      trans <- trans+compare4(rot,q$full)
    }
    if(!no_cut && b>=cfg$short && min(ranks,half)>floor(.1*(B+1))) break
  }
  # Censored ranks are only used for tail decisions at or below .10.
  out <- c(prefix4("obs_",o$full),prefix4("star_",first),prefix4("rank_",ranks),
           prefix4("short_",small),prefix4("half_",half),prefix4("ties_",ties),
           used=b,uncut=as.numeric(no_cut),alpha=f$alpha,low=as.integer(f$lower_hit),
           high=as.integer(f$upper_hit),boot_clip=clips/b,condition=kappa(f$mean,exact=TRUE),
           score=abs(f$root_residual),gap=f$gap,worst)
  if(case$family=="null") {
    S <- model_scale(m,case$scale)
    rel <- function(a,b) sqrt(sum((a-b)^2)/sum(b^2))
    j <- (seq_len(m)-1)/2
    info <- sum(trigamma(f$alpha-j))-m/f$alpha
    va <- 1/(n*info*f$alpha^2)
    # Log Wald diagnostics use the block-orthogonal (alpha, mean) parametrization.
    # For the inverse mean diagonal use the same first-order relative variance.
    cover <- function(x,v) as.numeric(abs(log(x))<=qnorm(.975)*sqrt(v))
    out <- c(out,scale_err=rel(f$Sigma,S),prec_err=rel(f$Omega,solve(S)/2),
             mean_err=rel(f$mean,2*a*S),cover_a=cover(f$alpha/a,va),
             cover_s=cover(f$Sigma[1,1]/S[1,1],va+1/(n*f$alpha)),
             cover_o=cover(2*f$Omega[1,1]/solve(S)[1,1],va+1/(n*f$alpha)))
  }
  if(diagnostic) {
    # Independent extra bootstrap suffix and true-shape oracle. The primary
    # prefix above is generated identically whether diagnostics are on or off.
    for(i in seq_len(B+1L)) {
      fb <- fit_wishart(rWishart(n,2*f$alpha,diag(m)/2),FALSE)
      more <- more+compare4(o$full,stat4(fb,gr$main))
      if(case$family=="null" && i<=B) {
        fo <- fit_wishart(rWishart(n,2*a,diag(m)/2),FALSE)
        oracle <- oracle+compare4(o$full,stat4(fo,gr$main))
      }
    }
    out <- c(out,prefix4("more_",more+ranks-1L),prefix4("grid_",alt_rank[,1]),
             prefix4("mu075_",alt_rank[,2]),prefix4("mu200_",alt_rank[,3]),
             prefix4("raw_",raw),prefix4("units_",trans))
    if(case$family=="null") out <- c(out,prefix4("oracle_",oracle))
  }
  if(any(!is.finite(out))) stop("Nonfinite trial")
  out
}
# Never silently retry a failed statistical sample with a different random draw.
simulation_piece <- function(case,j,cfg) {
  g <- make_grid(case,j$grid,cfg)
  seed <- g$seed
  if(j$first>1L) for(i in 2:j$first) seed <- parallel::nextRNGSubStream(seed)
  ids <- seq.int(j$first,j$last)
  value <- vector("list",length(ids)); error <- rep("",length(ids))
  for(i in seq_along(ids)) {
    assign(".Random.seed",seed,envir=.GlobalEnv)
    seed <- parallel::nextRNGSubStream(seed)
    ans <- tryCatch(one_trial(case,g,cfg,ids[i]),error=identity)
    if(inherits(ans,"error")) error[i] <- conditionMessage(ans) else value[[i]] <- ans
  }
  fields <- unique(unlist(lapply(value,names)))
  x <- matrix(NA_real_,length(ids),length(fields),dimnames=list(NULL,fields))
  for(i in seq_along(value)) if(length(value[[i]])) x[i,names(value[[i]])] <- value[[i]]
  list(id=case$id,grid=j$grid,rep=ids,x=x,error=error)
}
