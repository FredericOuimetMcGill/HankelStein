# Four upper-tail tests for the composite real Wishart family, m=2,3.
# R scale Sigma = solve(Omega)/2. Run ./build.sh once on Linux.
# The interpreted direct series is also a stand-alone reference.
load_engine <- function(path=file.path("build",paste0("engine",.Platform$dynlib.ext))) {
  if (!is.loaded("csda_bessel")) dyn.load(normalizePath(path,mustWork=TRUE))
  stopifnot(is.loaded("csda_bessel"))
  wide <- file.path(dirname(path),paste0("wide",.Platform$dynlib.ext))
  if (file.exists(wide) && !is.loaded("csda_wide")) dyn.load(normalizePath(wide))
  invisible(TRUE)
}
profile_score <- function(a,m) {
  off <- (seq_len(m)-1)/2
  if(a < 1e4) return(sum(digamma(a-off))-m*log(a))
  z <- 1/(a-off)
  sum(log1p(-off/a)-z/2-z^2/12+z^4/120-z^6/252)
}
sym_batch <- function(X,A) {
  dims <- dim(X)
  temp <- array(A %*% matrix(X,dims[1]),dims)
  P <- array(A %*% matrix(aperm(temp,c(2,1,3)),dims[1]),dims)
  (P + aperm(P,c(2,1,3)))/2
}
log_dets <- function(x) {
  u <- x[1,1,]
  if (any(u<=0)) stop("Not positive definite")
  v <- x[2,2,]-x[1,2,]^2/u
  if (any(v<=0)) stop("Nonpositive pivot")
  z <- log(u)+log(v)
  if (dim(x)[1]==3L) {
    w <- x[3,3,]-x[1,3,]^2/u-(x[2,3,]-x[1,2,]*x[1,3,]/u)^2/v
    if (any(w<=0)) stop("Nonpositive pivot")
    z <- z+log(w)
  }
  z
}
fit_wishart <- function(X,check=TRUE) {
  d <- dim(X)
  if (length(d)!=3L || !is.numeric(X) || d[1]!=d[2] || !(d[1] %in% 2:3) ||
      d[3]<2L || !all(is.finite(X))) stop("Need a finite m x m x n array, m=2,3 and n>=2")
  m <- d[1]; n <- d[3]; s <- max(abs(X))
  if(s==0) stop("Zero sample")
  x <- X/s
  if (check) {
    xt <- aperm(x,c(2,1,3))
    if(any(abs(x-xt)>1e-11*pmax(abs(x),abs(xt),1e-300))) stop("Asymmetric matrix")
    x <- (x+xt)/2
  }
  M <- matrix(rowMeans(matrix(x,m*m)),m)
  R <- chol(M)
  gap <- mean(log_dets(x))-2*sum(log(diag(R)))
  range <- c(m-.5+n^(-2),100*n)
  ends <- vapply(range,profile_score,0,m=m)-gap
  low <- ends[1]>=0; high <- ends[2]<=0
  a <- if(low) range[1] else if(high) range[2] else
    uniroot(function(t) profile_score(t,m)-gap,range,f.lower=ends[1],f.upper=ends[2],
            check.conv=TRUE,tol=1e-11)$root
  eig <- eigen(M,symmetric=TRUE)
  if(min(eig$values)<=0) stop("Nonpositive sample mean")
  A <- (eig$vectors * rep(sqrt(a/eig$values),each=m)) %*% t(eig$vectors)
  out <- list(alpha=a,Sigma=M*(s/(2*a)),Omega=chol2inv(R)*(a/s),mean=M*s,
              Y=sym_batch(x,A),lower_hit=low,upper_hit=high,gap=gap,
              root_residual=profile_score(a,m)-gap)
  if (!all(is.finite(c(out$Y,out$Sigma,out$Omega)))) stop("Nonfinite fit")
  out
}

# Flattened symmetric matrices, determinants and cofactors.
invars <- function(T) {
  m <- dim(T)[1]; x <- matrix(T,m*m)
  u <- x[1,]; v <- x[2,]; w <- x[m+2,]
  det2 <- u*w-v*v
  if (m==2) return(list(A=x,tr=u+w,det=det2))
  p <- x[3,]; q <- x[6,]; r <- x[9,]
  h <- w*r-q*q; k <- p*q-r*v; l <- v*q-w*p; j <- v*p-u*q
  list(A=x,tr=u+w+r,det=u*h+v*k+p*l,
       adj=rbind(h,k,l,k,u*r-p*p,j,l,j,det2))
}
as_nodes <- function(T) {
  m <- dim(T)[1]; L <- dim(T)[3]
  stopifnot(length(dim(T))==3,is.numeric(T),m %in% 2:3,L>=1,dim(T)[2]==m,all(is.finite(T)))
  TT <- aperm(T,c(2,1,3))
  if(any(abs(T-TT)>1e-11*pmax(abs(T),abs(TT),1e-300))) stop("Asymmetric node")
  T <- (T+TT)/2
  ev <- vapply(seq_len(L),function(i)
    eigen(T[,,i],symmetric=TRUE,only.values=TRUE)$values,numeric(m))
  if (min(ev)<=0) stop("Nonpositive node")
  c(invars(T),list(T=T,m=m,L=L,ev=ev))
}
make_nodes <- function(m,L=256L,mu=1.25,beta=(m+1)/2) {
  stopifnot(length(m)==1L,m %in% 2:3,length(L)==1L,is.finite(L),L>=1,L==as.integer(L),
            length(mu)==1L,is.finite(mu),mu>0,length(beta)==1L,is.finite(beta),2*beta>=m)
  as_nodes(rWishart(L,2*beta,diag(m)*(mu/(2*m*beta))))
}

# Individual homogeneous coefficient by direct summation. Used without a DLL
# and for comparisons against the compiled recurrence on small inputs.
bessel_reference <- function(x,y,z,tau,a,m,D) {
  powers <- function(x,k) lapply(0:k,function(u) x^u/factorial(u))
  rise <- function(a,k) prod(a+seq_len(k)-1)
  X <- powers(x,D); Y <- powers(y,D%/%2); Z <- powers(z,D%/%3)
  j <- e <- mass <- numeric(length(x))
  for (k in 0:D) {
    t <- 0
    for(w in 0:(if(m==3) k%/%3 else 0)) {
      q <- rise(k+2*a-2,w)*Z[[w+1]]/rise(a-1,w)
      for(v in 0:((k-3*w)%/%2)) {
        u <- k-2*v-3*w
        t <- t+q*X[[u+1]]*Y[[v+1]]/rise(a-.5,v+2*w)
      }
    }
    term <- t*prod(-a/(a+seq_len(k)-1))
    j <- j+term; e <- e+k*term; mass <- mass+(k+1)*abs(term)
  }
  err <- max(mass*(1+tau))*.Machine$double.eps
  if (!is.finite(err) || err>1e-6 || max(abs(j))>1+1e-6) stop("Unstable reference sum")
  structure(cbind(j,e),indicator=err,retries=0)
}
bessel_pair <- function(h,g,a,tol=2e-10,native=is.loaded("csda_bessel")) {
  m <- g$m
  x <- as.vector(crossprod(h$A,g$A))
  y <- if(m==3L) as.vector(crossprod(h$adj,g$adj)) else as.vector(outer(h$det,g$det))
  z <- if(m==3L) as.vector(outer(h$det,g$det)) else numeric(length(x))
  if(any(!is.finite(x+y+z)) || min(x,y,z)< -1e-10) stop("Bad pair invariants")
  x <- pmax(x,0); y <- pmax(y,0); z <- pmax(z,0)
  tau <- rep(g$tr,each=ncol(h$A))
  i <- 0:96; k <- i+1
  logerr <- log(k+max(tau))+k*log(max(x,1e-300))-lgamma(k+1) -
    cumsum(log1p((i%/%m-(i%%m)/2)/a))
  D <- which(i>=4L & logerr<=log(tol))[1L]-1L
  val <- if(is.na(D)) NULL else if(native)
    tryCatch(.Call("csda_bessel",x,y,z,tau,a,m,D),error=function(e) NULL) else
      bessel_reference(x,y,z,tau,a,m,D)
  if(is.null(val)) {
    if(!native || !is.loaded("csda_wide")) stop("Large or unstable kernel requires GMP fallback")
    slow <- split_bessel(x,y,z,tau,a,m,tol)
    return(list(j=slow$value[,1],psi=slow$value[,2]+tau*slow$value[,1],x=x,
                diagnostic=slow$diagnostic))
  }
  list(j=val[,1],psi=val[,2]+tau*val[,1],x=x,
       diagnostic=c(degree=D,bound=exp(logerr[D+1]),indicator=attr(val,"indicator"),
                    retries=attr(val,"retries")))
}
# Return per-node squared discrepancies for nested-grid comparisons.
four_parts <- function(fit,g,native=is.loaded("csda_bessel")) {
  a <- fit$alpha; m <- g$m; n <- dim(fit$Y)[3]
  stopifnot(dim(fit$Y)[1]==m)
  h <- invars(fit$Y/a)
  b <- bessel_pair(h,g,a,native=native)
  avg <- function(z) colMeans(matrix(z,n))
  sq <- n*cbind(HS=avg(b$psi)^2,direct=(avg(b$j)-exp(-g$tr))^2,
                laplace=(avg(exp(-b$x))-exp(-a*colSums(log1p(g$ev/a))))^2)
  keep <- which(lower.tri(diag(m),diag=TRUE))
  v <- diag(m)[keep]
  U <- (h$A[keep,,drop=FALSE]-v)*sqrt(a*(2-v))
  moment <- n*sum((tcrossprod(U)/n-diag(length(v)))^2)
  if (!all(is.finite(c(sq,moment)))) stop("Statistic overflow")
  list(sq=sq,moment=moment,diagnostic=b$diagnostic)
}
stat4 <- function(fit,g) {
  u <- four_parts(fit,g)
  c(colMeans(u$sq),moment=u$moment)
}
four_tests <- function(X,B=1999L,L=256L,seed=234L,mu=1.25,beta=(dim(X)[1]+1)/2,
                       nodes=NULL) {
  stopifnot(length(B)==1L,B>=1L,B==as.integer(B))
  set.seed(seed,kind="L'Ecuyer-CMRG",normal.kind="Inversion",sample.kind="Rejection")
  m <- dim(X)[1]; n <- dim(X)[3]
  fit <- fit_wishart(X)
  g <- if(is.null(nodes)) make_nodes(m,L,mu,beta) else nodes
  obs <- stat4(fit,g)
  boot_alpha <- numeric(B)
  stars <- t(vapply(seq_len(B),function(b) {
    Z <- rWishart(n,2*fit$alpha,diag(m)/2)
    fb <- fit_wishart(Z,FALSE)
    boot_alpha[b] <<- fb$alpha
    stat4(fb,g)
  },obs))
  k <- colSums(sweep(stars,2,obs,">="))
  ci <- t(vapply(k,function(r) binom.test(r,B)$conf.int[1:2],numeric(2)))
  list(fit=fit,stat=obs,p=(k+1)/(B+1),stars=stars,exceed=k,ci=ci,nodes=g,
       boot_alpha=boot_alpha,boot_low=mean(boot_alpha==m-.5+n^(-2)),
       boot_high=mean(boot_alpha==100*n))
}

# Divide and conquer only on flagged batches, keeping ordinary pairs on the fast path.
split_bessel <- function(x,y,z,tau,a,m,tol) {
  n <- length(x)
  i <- if(n==1L) 0:1024 else 0:96
  k <- i+1
  logerr <- log(k+max(tau))+k*log(max(x,1e-300))-lgamma(k+1) -
    cumsum(log1p((i%/%m-(i%%m)/2)/a))
  D <- which(i>=4L & logerr<=log(tol))[1L]-1L
  if(n==1L) {
    if(is.na(D)) stop("Degree above 1024")
    ans <- .Call("csda_wide",as.double(c(x,y,z,tau,a,m,D)))
    return(list(value=matrix(ans[1:2],1L),diagnostic=c(degree=D,bound=exp(logerr[D+1]),
                 indicator=ans[3],retries=1)))
  }
  if(!is.na(D)) {
    v <- tryCatch(.Call("csda_bessel",x,y,z,tau,a,m,D),error=function(e) NULL)
    if(!is.null(v)) return(list(value=v,diagnostic=c(degree=D,bound=exp(logerr[D+1]),
      indicator=attr(v,"indicator"),retries=attr(v,"retries"))))
  }
  sub <- function(ix) split_bessel(x[ix],y[ix],z[ix],tau[ix],a,m,tol)
  first <- sub(seq_len(n%/%2L)); last <- sub((n%/%2L+1L):n)
  d <- pmax(first$diagnostic,last$diagnostic)
  d[4] <- first$diagnostic[4]+last$diagnostic[4]
  list(value=rbind(first$value,last$value),diagnostic=d)
}
