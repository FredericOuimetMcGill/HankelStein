# Evaluate one prespecified method without paying for the other transforms.
# source("R/engine.R"); load_engine(); source("R/single.R")
# method codes in manuscript order, e.g. test_one(X, "L", B=9999).
single_stat <- function(fit,g,method) {
  a <- fit$alpha; m <- dim(fit$Y)[1]; n <- dim(fit$Y)[3]
  if(method=="M") {
    index <- which(lower.tri(diag(m),diag=TRUE))
    I <- diag(m)[index]
    U <- (matrix(fit$Y,m*m)[index,,drop=FALSE]/a-I)*sqrt(a*(2-I))
    return(n*sum((tcrossprod(U)/n-diag(length(index)))^2))
  }
  if(method=="L") {
    vals <- exp(-crossprod(matrix(fit$Y/a,m*m),g$A))
    h <- colMeans(vals)-exp(-a*colSums(log1p(g$ev/a)))
  } else {
    stopifnot(method%in%c("HS","H"))
    b <- bessel_pair(invars(fit$Y/a),g,a)
    h <- if(method=="HS") colMeans(matrix(b$psi,n)) else
      colMeans(matrix(b$j,n))-exp(-g$tr)
  }
  n*mean(h^2)
}
test_one <- function(X,method,B=1999L,L=256L,seed=234L,mu=1.25,nodes=NULL) {
  stopifnot(length(method)==1L,method %in% c("HS","H","L","M"),length(B)==1L,
            is.finite(B),B>=1L,B==as.integer(B))
  set.seed(seed,kind="L'Ecuyer-CMRG",normal.kind="Inversion",sample.kind="Rejection")
  f <- fit_wishart(X)
  m <- dim(X)[1]; n <- dim(X)[3]
  g <- if(!is.null(nodes)) nodes else if(method!="M") make_nodes(m,L,mu)
  if(method!="M") stopifnot(g$m==m)
  # Without nodes, M consumes no random numbers for integration, so it
  # draws its own reproducible bootstrap stream rather than the joint one.
  obs <- single_stat(f,g,method)
  stars <- vapply(seq_len(B),function(i) {
    x <- rWishart(n,2*f$alpha,diag(m)/2)
    single_stat(fit_wishart(x,FALSE),g,method)
  },0)
  stopifnot(all(is.finite(c(obs,stars))))
  k <- sum(stars>=obs)
  list(method=method,fit=f,stat=obs,p=(k+1)/(B+1),exceed=k,stars=stars,
       ci=binom.test(k,B)$conf.int[1:2],nodes=g)
}
