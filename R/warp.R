# Paired audit of cell-wise, leave-one-out warp speed. A panel uses K datasets,
# one fitted-null resample per dataset, and Q nested-bootstrap comparators.
# The first bootstrap of each comparator is also its contribution to the pool.
# Seed ranges are reserved separately from the cluster main experiment.
methods4 <- c("HS","direct","laplace","moment")
rng4 <- function(seed) set.seed(seed,kind="L'Ecuyer-CMRG",normal.kind="Inversion",sample.kind="Rejection")

warp_design <- function() {
  main <- data.frame(id=1:10,model=c(rep("W",6),"matrix_beta","scatter_uniform","nc_rank1","tail_f6"),
             m=c(2,2,2,2,3,3,2,2,2,2),n=c(25,25,25,42,10,10,25,25,25,25),
             alpha=c(1.55,4,50,2.91,2.55,5,4,4,4,4),scale="I")
  more <- data.frame(id=11:13,model=c("bartlett_m4_strong","directional_tilt","copula_strong"),
                     m=2,n=25,alpha=4,scale="I")
  rbind(main,more)
}
# For levels up to 10%, once all four ranks are above cutoff the final
# decisions are known exactly. Only a lower bound on each p is then stored.
short_ranks <- function(obs,first,draw,B,limit=.10) {
  r <- 1L+(first>=obs); b <- 1L
  while(b<B && any(r<=floor(limit*(B+1)))) {
    r <- r+(draw()>=obs)
    b <- b+1L
  }
  list(rank=r,used=b)
}
loo_rank <- function(obs,stars) {
  stopifnot(identical(dim(obs),dim(stars)),ncol(obs)==4,all(is.finite(c(obs,stars))))
  tab <- vapply(1:4,function(j) {
    # left.open gives the number strictly less, including exact ties in the tail.
    1L+nrow(stars)-findInterval(obs[,j],sort(stars[,j]),left.open=TRUE)-
      as.integer(stars[,j]>=obs[,j])
  },integer(nrow(obs)))
  colnames(tab) <- methods4
  tab
}
warp_panel <- function(case,grid,K=200L,Q=100L,L=64L,base=1700000000L) {
  stopifnot(case$id<5000L,grid<=100L,K<=5000L,K%%100L==0L,Q<=K,Q>=1L)
  rng4(base+100L*case$id+grid)
  g <- make_nodes(case$m,L)
  O <- S <- matrix(NA_real_,K,4,dimnames=list(NULL,methods4))
  ranks <- matrix(NA_integer_,Q,4,dimnames=list(NULL,methods4))
  used <- integer(Q)
  ahat <- numeric(K)
  # Use long nonoverlapping substreams inside this independent panel.
  seed <- parallel::nextRNGStream(.Random.seed)
  for(i in seq_len(K)) {
    assign(".Random.seed",seed,envir=.GlobalEnv)
    seed <- parallel::nextRNGSubStream(seed)
    X <- if(case$model=="W" && case$scale=="I")
      rWishart(case$n,2*case$alpha,diag(case$m)) else
      draw_spd(case$n,case$m,2*case$alpha,case$model,case$scale)
    f <- fit_wishart(X)
    ahat[i] <- f$alpha
    O[i,] <- stat4(f,g)
    resample <- function() stat4(fit_wishart(rWishart(case$n,2*f$alpha,diag(case$m)/2),FALSE),g)
    S[i,] <- resample()
    if(i<=Q) {
      z <- short_ranks(O[i,],S[i,],resample,K-1L)
      ranks[i,] <- z$rank
      used[i] <- z$used
    }
  }
  list(case=case,grid=grid,K=K,Q=Q,L=L,observed=O,first=S,alpha=ahat,
       warp=loo_rank(O,S),nested=ranks,used=used)
}
warp_rows <- function(p) {
  do.call(rbind,lapply(c(.01,.05,.10),function(level) {
    cutoff <- round(p$K*level)
    W <- p$warp<=cutoff
    A <- W[seq_len(p$Q),,drop=FALSE]; B <- p$nested<=cutoff
    data.frame(id=p$case$id,grid=p$grid,level=level,method=methods4,
      warp_all=colMeans(W),warp=colMeans(A),nested=colMeans(B),
      difference=colMeans(A-B),flips=colMeans(A!=B),mean_B=mean(p$used),
      K=p$K,Q=p$Q,L=p$L,row.names=NULL)
  }))
}
warp_report <- function(rows) {
  by_group <- split(rows,list(rows$id,rows$method,rows$level),drop=TRUE)
  do.call(rbind,lapply(by_group,function(d) {
    G <- nrow(d); stopifnot(G>1L,!anyDuplicated(d$grid))
    se <- function(x) sd(x)/sqrt(G)
    delta <- mean(d$difference); margin <- qt(.975,G-1)*se(d$difference)
    data.frame(d[1,c("id","level","method","K","Q","L")],grids=G,
      warp_all=mean(d$warp_all),warp=mean(d$warp),nested=mean(d$nested),
      difference=delta,lower=delta-margin,upper=delta+margin,flips=mean(d$flips),
      se_nested=se(d$nested),se_warp=se(d$warp),se_flips=se(d$flips),mean_B=mean(d$mean_B))
  }))
}
