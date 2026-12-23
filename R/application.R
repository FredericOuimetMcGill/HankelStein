#!/usr/bin/env Rscript
# From CSDA/ run "bash build.sh" and "Rscript --vanilla R/application.R".
# Uses the included UCI extract. No network request is needed for analysis.

voice_data <- function(file="data/voice.csv") {
  z <- read.csv(file, check.names=FALSE, comment.char="")
  stopifnot(identical(names(z), c("subject#", "test_time", "Jitter(%)", "Shimmer")),
            nrow(z)==5875L, all(is.finite(as.matrix(z))), all(z[,3:4]>0),
            identical(sort(unique(z[[1L]])), 1:42))
  names(z) <- c("subject","time","jitter","shimmer")
  z$source_row <- seq_len(nrow(z))
  z <- z[z$time>=0, ]
  z$day <- floor(z$time)
  z <- z[ave(z$time, z$subject, z$day, FUN=length)==6L, ]
  z <- z[order(z$subject, z$day, z$time, z$source_row), ]
  z$slot <- ave(z$time, z$subject, z$day, FUN=seq_along)
  z$visit <- ave(z$day, z$subject, FUN=function(x) match(x, unique(x)))
  z$n_visit <- ave(z$visit, z$subject, FUN=max)
  stopifnot(nrow(z)==907L*6L, length(unique(z$subject))==42L,
            min(z$n_visit)==14L, max(z$n_visit)==26L)
  z
}

# For each subject, residualize both columns within each day. The additional
# slot adjustment projects out time-invariant recording position effects
# across the four days. The day and slot projections commute after centering
# because every retained day is complete and each slot appears exactly once.
voice_scatter <- function(z, last=FALSE, adjust_slot=FALSE, use_log=TRUE) {
  keep <- if (last) z$n_visit-z$visit < 4L else z$visit <= 4L
  people <- split(z[keep, ], z$subject[keep])
  result <- lapply(people, function(w) {
    stopifnot(nrow(w)==24L, all(table(w$day,w$slot)==1L))
    y <- as.matrix(w[c("jitter","shimmer")])
    if (use_log) y <- log(y)
    r <- apply(y, 2L, function(col) {
      e <- col-ave(col, w$day)
      if (adjust_slot) e <- e-ave(e,w$slot)
      e
    })
    X <- crossprod(r)
    # Independent QR check of the residual model and the benchmark df.
    M <- if (adjust_slot) model.matrix(~factor(day)+factor(slot),w) else
                         model.matrix(~factor(day),w)
    Q <- qr(M)
    stopifnot(nrow(M)-Q$rank==if (adjust_slot) 15L else 20L,
              isTRUE(all.equal(X, crossprod(qr.resid(Q,y)), tolerance=1e-11)),
              all(diag(chol(X))>0))
    X
  })
  X <- simplify2array(result)
  stopifnot(identical(dim(X), c(2L,2L,42L)))
  X
}

voice_diagnostics <- function(X, fit, sample) {
  S <- fit$mean
  nu <- 2*fit$alpha
  cv <- function(y) sd(y)/mean(y)
  data.frame(sample=sample, n=dim(X)[3L], nu=nu, lower=fit$lower_hit,
             upper=fit$upper_hit, gap=fit$gap,
             mean11=S[1,1], mean12=S[1,2], mean22=S[2,2],
             jitter_cv=cv(X[1,1,]), shimmer_cv=cv(X[2,2,]),
             fitted_cv=sqrt(2/nu), min_eigen=min(apply(X,3L,function(A)
               min(eigen(A, symmetric=TRUE, only.values=TRUE)$values))),
             max_kappa=max(apply(X,3L,kappa,exact=TRUE)))
}

voice_boot <- function(X, sample, B, L, seed, mu) {
  out <- four_tests(X, B=B, L=L, seed=seed, mu=mu)
  stopifnot(identical(dim(out$stars), c(as.integer(B),4L)),
            all(is.finite(out$stars)), all(is.finite(out$stat)))
  counts <- colSums(sweep(out$stars,2L,out$stat,FUN=">="))
  stopifnot(isTRUE(all.equal(as.numeric(out$p), as.numeric((1+counts)/(1+B)))))
  ci <- vapply(counts, function(k) binom.test(k, B)$conf.int, numeric(2L))
  data.frame(sample=sample, test=names(out$stat), B=B, L=L, seed=seed, mu=mu,
             stat=out$stat, exceed=counts, p=out$p,
             boot_low=out$boot_low, boot_high=out$boot_high,
             holm=p.adjust(out$p,"holm"), mc_low=ci[1,], mc_high=ci[2,],
             row.names=NULL)
}

# A pointwise reference for normalized diagonals. The replicate includes
# re-estimation of both shape and mean. Plot quantiles of y*/q* times q,
# with q at the original fit. This is a diagnostic, not a simultaneous band.
voice_qq <- function(X, B=4999L, seed=734121L, path="results/application",
                     fig="paper/figures/voice.pdf") {
  n <- dim(X)[3L]
  p <- (seq_len(n)-0.5)/n
  fit <- fit_wishart(X)
  nu <- 2*fit$alpha
  q <- qchisq(p,nu)/nu
  margins <- function(a)
    sapply(1:2,function(j) sort(a[j,j,])/mean(a[j,j,]))
  observed <- margins(X)
  set.seed(seed,kind="L'Ecuyer-CMRG",normal.kind="Inversion",sample.kind="Rejection")
  ratios <- replicate(B, {
    a <- rWishart(n,nu,fit$Sigma)
    b <- 2*fit_wishart(a,FALSE)$alpha
    margins(a)/(qchisq(p,b)/b)
  })
  band <- apply(ratios,c(1L,2L),quantile,probs=c(.025,.975),type=7)
  lo <- band[1,,]*q
  hi <- band[2,,]*q
  write.csv(data.frame(rank=seq_len(n),p=p,q=q,jitter=observed[,1],
                       jitter_low=lo[,1],jitter_high=hi[,1],shimmer=observed[,2],
                       shimmer_low=lo[,2],shimmer_high=hi[,2]),
            file.path(path,"qq.csv"),row.names=FALSE)
  if (!dir.exists(dirname(fig))) dir.create(dirname(fig),recursive=TRUE)
  if (capabilities("cairo")) {
    cairo_pdf(fig,width=6.3,height=2.68,pointsize=10,family="sans")
  } else {
    pdf(fig,width=6.3,height=2.68,pointsize=10,useDingbats=FALSE)
  }
  on.exit(dev.off())
  par(mfrow=c(1,2),mar=c(.3,1.75,1.5,.5),oma=c(2.6,1.5,.1,.1),
      mgp=c(1.4,.35,0),tcl=-.22,las=1,xaxs="i",yaxs="i",fg="#252A2F",
      col.axis="#252A2F",col.lab="#252A2F",family="sans")
  ylim <- c(0,1.05*max(hi,observed))
  for (j in 1:2) {
    plot(q,observed[,j],type="n",axes=FALSE,xlab="",ylab="",xlim=c(0,3),ylim=ylim)
    abline(h=1:4,col="#E7EAEC",lwd=.6)
    polygon(c(q,rev(q)),c(lo[,j],rev(hi[,j])),col="#D4E5EA",border=NA)
    abline(0,1,lty=2,col="#2B3435",lwd=1.1)
    points(q,observed[,j],pch=21,cex=.82,bg="#006A70",col="white",lwd=.45)
    axis(1,at=0:3)
    axis(2,at=0:4)
    mtext(c("Log jitter","Log shimmer")[j],side=3,line=.1,adj=0,font=2)
  }
  mtext("Fitted quantile",side=1,line=1.1,outer=TRUE)
  mtext("Relative scatter",side=2,line=.1,outer=TRUE,las=0)
}

run_voice <- function(path="results/application", B=9999L, L=256L,
                      seed=310123L, mu=1.25, grid_repeats=4L, B_grid=1999L,
                      fig="paper/figures/voice.pdf") {
  stopifnot(B>=1L,L>=1L,grid_repeats>=0L,B_grid>=1L)
  if (!dir.exists(path)) dir.create(path,recursive=TRUE)
  write_tab <- function(x,name)
    write.csv(x, file.path(path,paste0(name,".csv")), row.names=FALSE)
  z <- voice_data()
  d <- list(first=voice_scatter(z), last=voice_scatter(z,last=TRUE),
            position=voice_scatter(z,adjust_slot=TRUE))
  raw <- voice_scatter(z,use_log=FALSE)
  raw_fit <- fit_wishart(raw)
  # Unrestricted Wishart root only to diagnose the raw-scale boundary.
  raw_nu <- uniroot(function(nu)
    digamma(nu/2)+digamma((nu-1)/2)-2*log(nu/2)-raw_fit$gap,
    c(1.0001,1000),tol=1e-11)$root
  stopifnot(raw_fit$lower_hit, raw_nu<3)
  write_tab(data.frame(nu_unrestricted=raw_nu,nu_constrained=2*raw_fit$alpha,
                       lower_hit=raw_fit$lower_hit),"raw_scale")
  ds <- do.call(rbind,lapply(names(d),function(nm)
    voice_diagnostics(d[[nm]],fit_wishart(d[[nm]]),nm)))
  write_tab(ds,"fits")
  write_tab(do.call(rbind,lapply(names(d),function(nm) {
    X <- d[[nm]]
    data.frame(sample=nm,subject=dimnames(X)[[3L]],X11=X[1,1,],
               X12=X[1,2,],X22=X[2,2,])
  })),"scatters")
  set.seed(seed,kind="L'Ecuyer-CMRG",normal.kind="Inversion",sample.kind="Rejection")
  g <- make_nodes(2L, L, mu)
  write_tab(do.call(rbind,lapply(names(d),function(nm) {
    X <- d[[nm]]
    do.call(rbind,lapply(seq_len(dim(X)[3L]),function(j) {
      x <- X[,,-j]
      f <- fit_wishart(x)
      data.frame(omit=dimnames(X)[[3L]][j], voice_diagnostics(x,f,nm),
                 as.list(stat4(f,g)))
    }))
  })),"deletions")
  main <- do.call(rbind,lapply(names(d),function(nm)
    voice_boot(d[[nm]],nm,B,L,seed,mu)))
  stopifnot(isTRUE(all.equal(main$stat[1:4],unname(stat4(fit_wishart(d$first),g)))))
  write_tab(main,"bootstrap")
  if (grid_repeats>0L) {
    grd <- do.call(rbind,lapply(seq_len(grid_repeats), function(i)
      voice_boot(d$first,"first",B_grid,L,seed+i,mu)))
    write_tab(grd,"sensitivity")
  }
  if (!is.null(fig)) voice_qq(d$first,path=path,fig=fig)
  writeLines(capture.output(sessionInfo()),file.path(path,"session.txt"))
  print(ds)
  print(main)
  invisible(main)
}

if (sys.nframe()==0L) {
  source("R/engine.R")
  load_engine()
  run_voice()
}
