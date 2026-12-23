# Single-process elapsed time, seconds per fully fitted sample and ms in CSV.
# The same fixed observations and grid are reused across methods.
source("R/engine.R"); load_engine(); source("R/single.R")
set.seed(97934,kind="L'Ecuyer-CMRG")
res <- list()
for(m in 2:3) for(n in c(50L,250L)) {
  g <- make_nodes(m,256L)
  X <- replicate(16L,rWishart(n,2*(m+2),diag(m)),simplify=FALSE)
  modes <- c("M","L","H","HS","joint")
  eval1 <- function(x,method) {
    f <- fit_wishart(x,FALSE)
    if(method=="joint") stat4(f,g) else single_stat(f,g,method)
  }
  for(x in X) {
    v <- sapply(modes[-5],function(k) eval1(x,k))
    stopifnot(max(abs(v[c("HS","H","L","M")]-eval1(x,"joint")))<1e-9)
  }
  for(i in 1:11) for(k in sample(modes)) {
    t0 <- Sys.time()
    for(x in X) invisible(eval1(x,k))
    elapsed <- as.numeric(difftime(Sys.time(),t0,units="secs"))
    res[[length(res)+1L]] <- data.frame(m,n,method=k,block=i,ms=1000*elapsed/length(X))
  }
}
z <- do.call(rbind,res)
write.csv(z,"results/timing_blocks.csv",row.names=FALSE)
u <- aggregate(ms~m+n+method,z,median)
write.csv(u,"results/timing.csv",row.names=FALSE)
w <- reshape(u,idvar=c("m","n"),timevar="method",direction="wide")
w <- w[order(w$m,w$n),c("m","n","ms.M","ms.L","ms.H","ms.HS","ms.joint")]
writeLines(paste0(apply(cbind(w[1:2],sapply(w[3:7],function(y)sprintf("%.2f",y))),1,paste,collapse=" & ")," \\\\"),"paper/tables/timing.tex")
print(w)
