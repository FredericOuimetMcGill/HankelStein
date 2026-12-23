# Descriptive equal-size comparisons, using only reduced histograms.
# x[g,j,r] is the count on panel g for method j at rank r = 1 + # exceedances.
# Censored ranks must be stored ABOVE floor(.10*(B+1)). The procedure reads
# only the first 10% plus totals. All panels in a case must have equal size.
#
# For each method we choose the first rank k attaining 5% rejection on the
# pooled, independent generating-null reference. The fraction of observations
# at k required to attain 5% is integrated analytically. This estimates
# a size-standardized contrast under that particular reference law, not a
# calibrated test for a new dataset or an adjustment for every null shape.
#
# Delete the same panel for both methods in a contrast. The alternative and
# reference cases have independent streams, so their two jackknife variance
# components add. The intervals are exploratory: the calibration functional
# has kinks at rank boundaries and few panels can give unstable intervals.
# The histograms do not support individual paired discordance counts.
# Multiple comparisons can share a null reference. Their errors are dependent.

.adj_methods <- c("HS","direct","laplace","moment")

.adj_cdf <- function(hist,B) {
  if(is.null(hist)) return(NULL)
  stopifnot(is.numeric(hist),length(dim(hist))==3L,dim(hist)[2]==4L,
            dim(hist)[3]==B+1L,all(is.finite(hist)),all(hist>=0),all(hist==floor(hist)))
  labels <- dimnames(hist)[[2]]
  if(!is.null(labels)) {
    stopifnot(setequal(labels,.adj_methods))
    hist <- hist[,.adj_methods,,drop=FALSE]
  }
  G <- dim(hist)[1L]
  counts <- rowSums(hist,dims=2L)
  stopifnot(G>=1L,counts[1]>0,all(counts==counts[1]))
  J <- (B+1L)%/%10L
  x <- lapply(1:4,function(j) {
    h <- matrix(hist[,j,seq_len(J),drop=FALSE],G,J)
    # One added column for rank zero.
    cum <- vapply(seq_len(G),function(i) as.numeric(cumsum(h[i,])),numeric(J),
                  USE.NAMES=FALSE)
    cbind(0,t(matrix(cum,J,G)))
  })
  list(cdf=x,n=counts[1L],G=G)
}

.adj_cut <- function(cdf,total) {
  # cdf[1] = 0, cdf[k+1] counts ranks <= k. The first crossing must
  # have positive mass, including when the target is attained exactly.
  k <- match(TRUE, 20*cdf>=total) - 1L
  if(is.na(k)) return(c(k=NA_real_,fraction=NA_real_))
  rho <- (total/20-cdf[k])/(cdf[k+1L]-cdf[k])
  stopifnot(rho>=0,rho<=1)
  c(k=k,fraction=rho)
}

.adj_rate <- function(cdf,total,cut) {
  k <- cut[[1L]]
  if(is.na(k)) return(NA_real_)
  (cdf[k]+cut[[2L]]*(cdf[k+1L]-cdf[k]))/total
}

.adj_reference <- function(ref,jackknife) {
  lapply(ref$cdf,function(x) {
    pooled <- colSums(x)
    cut <- .adj_cut(pooled,ref$n*ref$G)
    out <- list(cut=cut,hold=NA_real_,leave=NULL)
    if(jackknife && ref$G>=2L && !is.na(cut[1L])) {
      omit <- vapply(seq_len(ref$G),function(g)
        .adj_cut(pooled-x[g,],ref$n*(ref$G-1L)),numeric(2L))
      out$leave <- omit
      # An unavailable delete-one threshold invalidates the complete
      # holdout calculation. Never average only the successful folds.
      out$hold <- mean(vapply(seq_len(ref$G),function(g)
        .adj_rate(x[g,],ref$n,omit[,g]),0))
    }
    out
  })
}

.adj_pair_rows <- function(alt,ref,calib,B,jackknife) {
  pair <- combn(4L,2L)
  first <- pair[1,]
  second <- pair[2,]
  out <- data.frame(level=.05,method=.adj_methods[first],other=.adj_methods[second],
    status="ok",cutoff=NA_real_,fraction=NA_real_,other_cutoff=NA_real_,
    other_fraction=NA_real_,heldout_size=NA_real_,other_heldout_size=NA_real_,
    power=NA_real_,other_power=NA_real_,difference=NA_real_,
    se_alt=NA_real_,se_ref=NA_real_,mcse=NA_real_,lo=NA_real_,hi=NA_real_,
    caution=if(jackknife) "Descriptive only. Rank boundaries and few panels can destabilize the jackknife."
                           else "Descriptive only. No uncertainty estimate requested.",
    stringsAsFactors=FALSE)
  if(is.null(alt) || is.null(ref)) {
    out$status <- if(is.null(alt)) "missing_alternative" else "missing_reference"
    return(out)
  }
  cut <- vapply(calib,function(z) z$cut,numeric(2))
  held <- vapply(calib,function(z) z$hold,numeric(1))
  total <- alt$n*alt$G
  pooled <- lapply(alt$cdf,colSums)
  power <- vapply(1:4,function(j) .adj_rate(pooled[[j]],total,cut[,j]),0)
  out$cutoff <- cut[1,first]/(B+1)
  out$other_cutoff <- cut[1,second]/(B+1)
  out$fraction <- cut[2,first]
  out$other_fraction <- cut[2,second]
  out$heldout_size <- held[first]
  out$other_heldout_size <- held[second]
  out$power <- power[first]
  out$other_power <- power[second]
  out$difference <- out$power-out$other_power
  bad <- is.na(out$difference)
  out$status[bad] <- "cutoff_above_0.10"
  if(!jackknife) {
    out$status[!bad] <- "point_only"
    return(out)
  }
  if(min(alt$G,ref$G)<2L) {
    out$status[!bad] <- "insufficient_panels"
    return(out)
  }
  ja <- jr <- vector("list",4L)
  for(j in 1:4) if(!is.na(power[j])) {
    ja[[j]] <- vapply(seq_len(alt$G),function(g)
      .adj_rate(pooled[[j]]-alt$cdf[[j]][g,],total-alt$n,cut[,j]),0)
    jr[[j]] <- vapply(seq_len(ref$G),function(g)
      .adj_rate(pooled[[j]],total,calib[[j]]$leave[,g]),0)
  }
  jack_se <- function(z) sqrt((length(z)-1)/length(z)*sum((z-mean(z))^2))
  q <- qt(.975,min(alt$G,ref$G)-1)
  for(i in which(!bad)) {
    j <- first[i]
    k <- second[i]
    out$se_alt[i] <- jack_se(ja[[j]]-ja[[k]])
    out$se_ref[i] <- jack_se(jr[[j]]-jr[[k]])
    if(is.na(out$se_ref[i])) {
      out$status[i] <- "leaveout_above_0.10"
      next
    }
    se <- sqrt(out$se_alt[i]^2+out$se_ref[i]^2)
    out$mcse[i] <- se
    if(se<=.Machine$double.eps) {
      out$status[i] <- "degenerate_jackknife"
      next
    }
    out$lo[i] <- max(-1,out$difference[i]-q*se)
    out$hi[i] <- min( 1,out$difference[i]+q*se)
  }
  out
}

adjusted_summary <- function(d,tabs,B,jackknife=TRUE) {
  stopifnot(is.data.frame(d),all(c("id","family","null_id") %in% names(d)),
            is.list(tabs),length(B)==1L,is.finite(B),B>=9L,B==as.integer(B),
            is.logical(jackknife),length(jackknife)==1L,!is.na(jackknife),
            !anyDuplicated(d$id),all(d$id>=1L))
  keep <- which(d$family %in% c("alternative","local"))
  if(!length(keep)) return(data.frame())
  tab_hist <- function(id) {
    if(is.na(id) || id<1L || id>length(tabs)) return(NULL)
    .adj_cdf(tabs[[id]]$hist,B)
  }
  meta <- intersect(c("id","null_id","model","m","n","alpha","scale","family"),names(d))
  cache <- new.env(parent=emptyenv())
  rows <- lapply(keep,function(i) {
    id <- d$id[i]
    anchor <- d$null_id[i]
    key <- paste0("ref",anchor)
    index <- match(anchor,d$id)
    if(!is.na(index)) {
      stopifnot(d$family[index]=="null")
      for(col in intersect(c("m","n","alpha","scale"),meta))
        stopifnot(d[[col]][i]==d[[col]][index])
    }
    if(is.null(cache[[key]])) {
      ref <- if(!is.na(index)) tab_hist(anchor)
      cache[[key]] <- list(ref=ref,calib=if(!is.null(ref)) .adj_reference(ref,jackknife))
    }
    e <- cache[[key]]
    values <- .adj_pair_rows(tab_hist(id),e$ref,e$calib,B,jackknife)
    cbind(d[rep(i,nrow(values)),meta,drop=FALSE],values)
  })
  ans <- do.call(rbind,rows)
  rownames(ans) <- NULL
  ans
}
