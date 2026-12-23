# Independent audit at exactly the seven illustrated configurations and two
# spherical reference distributions in the supplied example. No recentering
# of the population law: all eight generators use R scale I/2.
source("R/engine.R"); load_engine()
source("R/warp.R"); source("R/ebner.R")
design <- data.frame(id=1:9,model=c("W","W","eb_angle_k2","eb_angle_e08","eb_axes_k1",
                     "eb_bart_t5","eb_bart_laplace","eb_regime_r05","eb_scale_s04"),
                     m=c(2,3,2,2,3,2,2,2,2),n=100,alpha=5,scale="Ebner")
draw_spd <- function(n,d,nu,model,scale) {
  stopifnot(n==100L,nu==10,scale=="Ebner")
  X <- switch(model,W=r_wishart(n,m=d),eb_angle_k2=r_angular(n,kappa=2),
      eb_angle_e08=r_angular(n,epsilon=.8),eb_axes_k1=r_axes(n,m=3,kappa=1),
      eb_bart_t5=r_bartlett(n,law="t",nu=5),eb_bart_laplace=r_bartlett(n,law="laplace"),
      eb_regime_r05=r_regime(n,rho=.5),eb_scale_s04=r_scale(n,sigma=.4))
  stopifnot(dim(X)[1]==d,max(abs(X-aperm(X,c(2,1,3))))<1e-10*max(abs(X)))
  (X+aperm(X,c(2,1,3)))/2
}
args <- commandArgs(TRUE)
nc <- if(length(args)) as.integer(args[1]) else 2L
dir.create("results/ebner",showWarnings=FALSE)
jobs <- expand.grid(id=1:9,grid=1:12)
one <- function(j) {
  i <- jobs$id[j]; k <- jobs$grid[j]
  f <- sprintf("results/ebner/eb-%02d-%02d.rds",i,k)
  if(!file.exists(f)) {
    p <- warp_panel(design[i,],k,K=100L,Q=40L,L=64L,base=1800000000L)
    saveRDS(p,paste0(f,".tmp"))
    stopifnot(file.rename(paste0(f,".tmp"),f))
  } else p <- readRDS(f)
  stopifnot(identical(p$case,design[i,]),p$grid==k,p$K==100,p$Q==40,p$L==64)
  warp_rows(p)
}
ans <- parallel::mclapply(seq_len(nrow(jobs)),one,mc.cores=nc,mc.set.seed=FALSE,mc.preschedule=FALSE)
stopifnot(all(vapply(ans,is.data.frame,TRUE)))
tab <- do.call(rbind,ans)
write.csv(tab,"results/ebner_grids.csv",row.names=FALSE)
a <- merge(design,warp_report(tab),by="id")
write.csv(a,"results/ebner.csv",row.names=FALSE)
labels <- c("Wishart, order two","Wishart, order three","Angle, exponential",
            "Angle, cosine","Axes, order three","Bartlett, Student","Bartlett, Laplace",
            "Diagonal regimes","Scale multiplier")
cell <- sapply(methods4,function(k) {
    x <- subset(a,method==k & level==.05)
    x <- x[order(x$id),]
    sprintf("%.1f (%.1f)",100*x$nested,100*x$se_nested)
})
writeLines(paste0(apply(cbind(labels,cell),1,paste,collapse=" & ")," \\\\"),"paper/tables/ebner.tex")
