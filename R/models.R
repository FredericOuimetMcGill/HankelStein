# Real SPD observations in dimension 2 or 3. Each call returns a d x d x n array.
# nu is the usual number of degrees of freedom, twice the paper's shape.
# The scale S is the R scale, i.e. W has expectation nu*S. Alpha, not nu,
# enters the Hankel features. No internal seeds, packages or worker state.

# The six functions in R/ebner.R are the unmodified supplied generators.
# Their scale is I/2. Use the public draw_spd(..., scale="Ebner") wrapper
# to retain those units, or call the functions directly for custom strengths.
source("R/ebner.R", local=TRUE)

# The first seven entries are the seven non-null examples in the supplied
# file. 'nu' in its Student generator is the Student df, not the Wishart df.
.ebner_grid <- list(
    eb_angle_k2     = list(generator="r_angular",  kappa=2),
    eb_angle_e08    = list(generator="r_angular",  epsilon=.8),
    eb_axes_k1      = list(generator="r_axes",     kappa=1),
    eb_bart_t5      = list(generator="r_bartlett", law="t", nu=5),
    eb_bart_laplace = list(generator="r_bartlett", law="laplace"),
    eb_regime_r05   = list(generator="r_regime",   rho=.5),
    eb_scale_s04    = list(generator="r_scale",    sigma=.4),
    eb_angle_k05    = list(generator="r_angular",  kappa=.5),
    eb_angle_k4     = list(generator="r_angular",  kappa=4),
    eb_angle_em08   = list(generator="r_angular",  epsilon=-.8),
    eb_angle_e04    = list(generator="r_angular",  epsilon=.4),
    eb_axes_k05     = list(generator="r_axes",     kappa=.5),
    eb_axes_k2      = list(generator="r_axes",     kappa=2),
    eb_bart_t3      = list(generator="r_bartlett", law="t", nu=3),
    eb_bart_t12     = list(generator="r_bartlett", law="t", nu=12),
    eb_regime_r02   = list(generator="r_regime",   rho=.2),
    eb_regime_r08   = list(generator="r_regime",   rho=.8),
    eb_scale_s02    = list(generator="r_scale",    sigma=.2),
    eb_scale_s06    = list(generator="r_scale",    sigma=.6)
)

.ebner_draw <- function(n, d, nu, model) {
    spec <- .ebner_grid[[model]]
    args <- list(n=n,alpha=nu/2)
    if (spec$generator!="r_angular") args$m <- d
    x <- do.call(spec$generator,c(args,spec[-1L]))
    # Reconstructing the rotated matrix in r_angular computes the two
    # symmetric entries separately. Average only this round-off difference.
    if (spec$generator=="r_angular") x <- (x+aperm(x,c(2,1,3)))/2
    x
}

.model_catalog <- local({
    z <- read.table(header = TRUE, sep = "|", quote = "", comment.char = "",
      stringsAsFactors = FALSE, text = "
model|family|tier|mechanism|description
W|null|original|Wishart|Central Wishart with real degrees of freedom
mixture|alternative|original|correlation|Random sign times correlation .68
mixture_weak|alternative|original|correlation|Random sign times correlation .30
directional|alternative|original|axes|All eigenbases replaced by random coordinate permutations
directional_weak|alternative|original|axes|20 percent of eigenbases replaced
lognormal|alternative|original|lognormal|Matrix exponential of a centered symmetric Gaussian
inverse|alternative|original|inverse|Mean-matched inverse Wishart
shape_mix|alternative|original|shape|Equal weight on df 2d or 2nu with common mean
contamination|alternative|original|outliers|Multiply by 4 with probability .08
trace_fixed|alternative|original|trace|Trace fixed at d*nu
copula_weak|alternative|original|copula|Trace and normalized shape coupled with probability .10
bartlett_skew|alternative|original|skew|Replace L21 by standardized gamma with shape 4
tail_f16|alternative|original|scalar-F|Multiply by 14 over chi-squared with 16 df
bartlett_m4_weak|alternative|original|M4|L21 matches through fourth moment, rho=.80
bartlett_m4_strong|alternative|original|M4|L21 matches through fourth moment, rho=.98
bartlett_m6_weak|alternative|original|M6|L21 matches through sixth moment, rho=.80
bartlett_m6_strong|alternative|original|M6|L21 matches through sixth moment, rho=.98
local_scale|local|original|local-scale|Multiply by 1.55 with probability 2/sqrt(n)
local_weak|local|original|local-scale|Multiply by 1.55 with probability .5/sqrt(n)
local_corr|local|original|local-correlation|Mix correlations +/-.45 with probability 1/sqrt(n)
ar_dependence|stress|original|dependence|Gaussian AR(1) factors with coefficient .8
paired_ties|stress|original|dependence|Every two observations identical, last may be single
rounded|stress|original|rounding|Round Cholesky entries on grid .25, diagonal at least .25
change_point|stress|original|change|Correlation switches from .5 to -.5 halfway
one_outlier|stress|original|outlier|Exactly one uniformly chosen observation multiplied by 6
below_range|stress|original|restricted-null|Wishart with df 2.5 (d=2) or 4 (d=3), same mean
all_equal|stress|original|degeneracy|Identical deterministic matrices equal to the mean
matrix_f|alternative|extension|matrix-F|Ratio with denominator Wishart df nu+d+1
matrix_beta|alternative|extension|matrix-beta|Bounded symmetric type-I beta with both df nu
nc_rank1|alternative|extension|noncentral|Noncentrality nu along first coordinate, mean corrected
nc_full|alternative|extension|noncentral|Noncentrality nu*I, mean corrected
scatter_uniform|alternative|extension|sample-scatter|Centered scatter of independent standardized uniforms
scatter_exp|alternative|extension|sample-scatter|Centered scatter of independent standardized exponentials
scatter_t3|alternative|extension|sample-scatter|Centered scatter of standardized multivariate t(3)
scatter_t5|alternative|extension|sample-scatter|Centered scatter of standardized multivariate t(5)
scatter_t12|alternative|extension|sample-scatter|Centered scatter of standardized multivariate t(12)
log_scale|alternative|extension|log-scale|Multiply by mean-one lognormal with log SD .30
tail_f6|alternative|extension|scalar-F|Multiply by 4 over chi-squared with 6 df
directional_tilt|alternative|extension|tilt|Smooth reweighting of eigenvectors preserving spectrum
copula_strong|alternative|extension|copula|Trace and normalized shape always coupled
det_fixed|alternative|extension|determinant|Determinant fixed at nu^d
local_tilt|local|extension|local-tilt|Smooth orientation mixture with probability 2/sqrt(n)
local_copula|local|extension|local-copula|Couple trace and shape with probability 2/sqrt(n)
sum_scalar|alternative|extension|unequal-sum|Independent components of equal df with proportional scales
sum_axis|alternative|extension|unequal-sum|Independent components of equal df with opposite anisotropy
rad_weibull|alternative|radial|radial|Replace trace by a scaled Weibull with shape 4
rad_ig|alternative|radial|radial|Inverse Gaussian trace with first two moments matched
rad_lognormal|alternative|radial|radial|Lognormal trace with first two moments matched
rad_power|alternative|radial|radial|Bounded power trace with first two moments matched
rad_pareto|alternative|radial|radial|Replace 15 percent of traces by scaled Lomax with shape 4
rad_gompertz|alternative|radial|radial|Replace 15 percent of traces by scaled Gompertz
rad_linear|alternative|radial|radial|Replace 15 percent of traces by scaled linear hazard law")
    generators <- vapply(.ebner_grid,function(x) x$generator,"")
    desc <- vapply(.ebner_grid,function(x)
        paste(x$generator,paste(names(x)[-1L],unlist(x[-1L]),sep="=",collapse=", ")),"")
    z <- rbind(z,data.frame(model=names(.ebner_grid),family="alternative",tier="ebner",
                            mechanism=sub("^r_","eb_",generators),description=desc,
                            row.names=NULL,stringsAsFactors=FALSE))
    z$null <- z$family == "null"
    z$integer_nu <- startsWith(z$model, "scatter_") | z$model == "ar_dependence"
    z$only2 <- startsWith(z$model,"eb_angle_")
    z$default <- z$model %in% names(.ebner_grid)[1:7]
    stopifnot(!anyDuplicated(z$model))
    z
})
model_catalog <- function() .model_catalog

model_scale <- function(d, scale = "I") {
    stopifnot(length(d) == 1L, d %in% 2:3)
    if (is.matrix(scale)) {
        if (!is.numeric(scale) || any(dim(scale) != d) || !all(is.finite(scale)) ||
            !isSymmetric(unname(scale), tol = 1e-13))
            stop("Expected a finite symmetric d x d scale")
        scale <- (scale + t(scale))/2
        chol(scale)
        return(scale)
    }
    stopifnot(is.character(scale), length(scale) == 1L, !is.na(scale))
    I <- diag(d)
    if (scale == "I") return(I)
    if (scale == "Ebner") return(I/2)
    if (scale %in% c("corr", "AR"))
        return(.85^abs(outer(seq_len(d), seq_len(d), "-")))
    if (scale == "dense") {
        r <- -.8/(d-1)
        return((1-r)*I + r)
    }
    if (scale == "heterogeneous") {
        s <- 10^seq(-1, 1, length.out = d)
        return(tcrossprod(s) * model_scale(d, "corr"))
    }
    D <- diag(10^seq(0, -6, length.out = d))
    if (scale == "diagonal") return(D)
    if (scale %in% c("rotated", "ill")) {
        v <- seq_len(d)
        Q <- I - 2 * tcrossprod(v)/sum(v^2)
        S <- Q %*% D %*% Q
        return((S + t(S))/2)
    }
    stop("Unknown scale: ", scale)
}

.check_model <- function(n, d, nu, model) {
    stopifnot(length(d) == 1L, is.numeric(d), d %in% 2:3,
              length(n) == 1L, is.numeric(n), is.finite(n), n >= 1, n == floor(n),
              length(nu) == 1L, is.numeric(nu), is.finite(nu), nu > 2*d-1,
              length(model) == 1L, is.character(model))
    j <- match(model, .model_catalog$model)
    if (is.na(j)) stop("Unknown model: ", model)
    if (.model_catalog$only2[j] && d!=2L) stop(model," is defined in dimension two only")
    if (.model_catalog$integer_nu[j] && nu != floor(nu))
        stop(model, " requires integer nu")
    if (.model_catalog$family[j] == "local" && n < 4)
        stop("Use n >= 4 for local paths")
}

# Congruence in column-major coordinates. Symmetrize only the round-off
# incurred evaluating mathematically identical upper and lower entries.
.model_map <- function(X, L) {
    y <- array(kronecker(L, L) %*% matrix(X, length(L)), dim(X))
    (y + aperm(y, c(2,1,3)))/2
}
.model_mult <- function(X, z) {
    if (length(z) != dim(X)[3]) stop("Expected one multiplier per observation")
    X * rep(z, each = dim(X)[1]^2)
}
.model_trace <- function(X) {
    d <- dim(X)[1]
    colSums(matrix(X, d*d)[seq.int(1, d*d, by = d+1), , drop = FALSE])
}
.model_logdet <- function(X) {
    # Positive pivots are mandatory. Do not silently project onto the cone.
    u <- X[1,1,]
    if (any(!is.finite(X)) || any(u <= 0)) stop("Invalid SPD sample")
    v <- X[2,2,] - X[1,2,]^2/u
    if (any(!is.finite(v)) || any(v <= 0)) stop("Invalid second pivot")
    ans <- log(u) + log(v)
    if (dim(X)[1] == 3L) {
        y <- X[2,3,] - X[1,2,]*X[1,3,]/u
        w <- X[3,3,] - X[1,3,]^2/u - y^2/v
        if (any(!is.finite(w)) || any(w <= 0)) stop("Invalid third pivot")
        ans <- ans + log(w)
    }
    ans
}

# Independent lower triangular Bartlett entries except possibly L[2,1].
# This also allows real df in (d-1,d), which rWishart does not simulate.
.model_bartlett <- function(n, d, df, z = rnorm(n)) {
    stopifnot(df > d-1, length(z) == n)
    a <- sqrt(rchisq(n, df))
    b <- sqrt(rchisq(n, df-1))
    x <- array(0, c(d,d,n))
    x[1,1,] <- a*a
    x[1,2,] <- x[2,1,] <- a*z
    x[2,2,] <- z*z + b*b
    if (d == 3L) {
        u <- rnorm(n)
        v <- rnorm(n)
        x[1,3,] <- x[3,1,] <- a*u
        x[2,3,] <- x[3,2,] <- z*u + b*v
        x[3,3,] <- u*u + v*v + rchisq(n, df-2)
    }
    x
}
.model_rule <- function(k) {
    if (k == 4L) return(list(x = sqrt(3)*(-1:1), p = c(1,4,1)/6))
    stopifnot(k == 6L)
    b <- sqrt(6)
    v <- sqrt(c(3-b, 3+b))
    list(x = c(-v, v), p = rep(c(3+b, 3-b)/12, 2))
}

# q is the squared relative diagonal energy of the traceless component.
# E(q | eigenvalues) = 2/(d+2), so weighting by .1+.9*q only tilts orientation.
.model_q <- function(x) {
    d <- dim(x)[1]
    y <- matrix(x, d*d)
    i <- seq.int(1, d*d, by = d+1)
    y[i,] <- y[i,,drop=FALSE] - rep(.model_trace(x)/d, each = d)
    den <- colSums(y^2)
    if (any(den == 0)) stop("Undefined orientation for a scalar matrix")
    colSums(y[i,,drop=FALSE]^2)/den
}
.model_tilt <- function(n, d, nu) {
    x <- array(0, c(d,d,n))
    todo <- seq_len(n)
    while (length(todo)) {
        y <- rWishart(length(todo), nu, diag(d))
        accept <- runif(length(todo)) < .1 + .9*.model_q(y)
        if (any(accept)) x[,,todo[accept]] <- y[,,accept,drop=FALSE]
        todo <- todo[!accept]
    }
    x
}
.model_scatter <- function(n, d, nu, model) {
    k <- nu + 1L
    count <- k*n
    if (model == "scatter_uniform") {
        y <- matrix(runif(d*count, -sqrt(3), sqrt(3)), d)
    } else if (model == "scatter_exp") {
        y <- matrix(rexp(d*count) - 1, d)
    } else {
        h <- as.numeric(sub("scatter_t", "", model, fixed=TRUE))
        z <- sqrt((h-2)/rchisq(count, h))
        y <- matrix(rnorm(d*count) * rep(z, each=d), d)
    }
    x <- array(0, c(d,d,n))
    for (i in seq_len(n)) {
        v <- y[, (i-1L)*k + seq_len(k), drop=FALSE]
        x[,,i] <- tcrossprod(v - rowMeans(v))
    }
    x
}
.model_noncentral <- function(n, d, nu, r) {
    # Add r noncentral Gaussian outer products. At the smallest allowed nu,
    # the central residual nu-r can be below d, but is strictly above d-1.
    x <- .model_bartlett(n, d, nu-r)
    for (j in seq_len(r)) {
        z <- matrix(rnorm(d*n), d)
        z[j,] <- z[j,] + sqrt(nu)
        for (a in seq_len(d)) for (b in a:d)
            x[a,b,] <- x[b,a,] <- x[a,b,] + z[a,]*z[b,]
    }
    .model_map(x, diag(c(rep(1/sqrt(2), r), rep(1, d-r))))
}

# Mean-one trace ratios. Parameter selection and normalizations are
# specific to this study. Only the seven scalar families come from
# Betsch & Ebner (2019), section 5.
.model_radial <- function(n, d, nu, model) {
    v <- 2/(d*nu)
    if (model == "rad_ig") {
        # Stable small root of the inverse Gaussian transformation.
        y <- v*rnorm(n)^2/2
        a <- 1/(1 + y + sqrt(y*(2+y)))
        return(ifelse(runif(n) <= 1/(1+a), a, 1/a))
    }
    t <- v + sqrt(v*(v+1))
    switch(model,
      rad_weibull = rweibull(n, 4)/gamma(1.25),
      rad_lognormal = rlnorm(n, -log1p(v)/2, sqrt(log1p(v))),
      rad_power = (1+t)*runif(n)^t,
      rad_pareto = 3*expm1(rexp(n)/4),
      rad_gompertz = log1p(rexp(n))/.5963473623231941,
      rad_linear = {
          e <- rexp(n)
          (2*e/(sqrt(1+2*e)+1))/(sqrt(2*pi)*exp(.5)*pnorm(-1))
      },
      stop("Unknown trace law"))
}

.model_draw_identity <- function(n, d, nu, model) {
    I <- diag(d)
    W <- function(N = n, df = nu) rWishart(N, df, I)
    if (model == "W") return(W())
    if (model == "all_equal") return(array(nu*I, c(d,d,n)))
    if (model == "below_range") {
        df <- if (d == 2) 2.5 else 4
        return((nu/df)*W(df=df))
    }
    if (model == "paired_ties") return(W(ceiling(n/2))[,,ceiling(seq_len(n)/2),drop=FALSE])
    if (model == "ar_dependence") {
        x <- array(0, c(d,d,n))
        for (i in seq_len(n)) {
            noise <- matrix(rnorm(d*nu), d)
            state <- if (i == 1L) noise else .8*state + .6*noise
            x[,,i] <- tcrossprod(state)
        }
        return(x)
    }
    if (startsWith(model, "scatter_")) return(.model_scatter(n, d, nu, model))
    if (startsWith(model, "nc_"))
        return(.model_noncentral(n, d, nu, if (model == "nc_full") d else 1L))
    if (startsWith(model, "sum_")) {
        h <- if (model == "sum_scalar") rep(.65, d) else c(.65, -.65, rep(0, d-2))
        return(.model_map(.model_bartlett(n,d,nu/2), diag(sqrt(1+h))) +
               .model_map(.model_bartlett(n,d,nu/2), diag(sqrt(1-h))))
    }
    if (startsWith(model, "bartlett_")) {
        if (model == "bartlett_skew") {
            z <- (rgamma(n, shape=4) - 4)/2
        } else {
            rule <- .model_rule(if (startsWith(model, "bartlett_m4")) 4L else 6L)
            rho <- if (endsWith(model, "weak")) .8 else .98
            z <- rho*sample(rule$x, n, TRUE, rule$p) + sqrt(1-rho^2)*rnorm(n)
        }
        return(.model_bartlett(n, d, nu, z))
    }
    if (model == "lognormal") {
        x <- array(0, c(d,d,n))
        for (i in seq_len(n)) {
            z <- matrix(rnorm(d*d), d)
            h <- eigen((z + t(z))/4, symmetric = TRUE)
            x[,,i] <- nu*tcrossprod(h$vectors * rep(exp(h$values/2), each=d))
        }
        return(x)
    }
    if (model == "inverse") {
        x <- W(df=nu+d+1)
        for (i in seq_len(n)) x[,,i] <- nu^2 * chol2inv(chol(x[,,i]))
        return(x)
    }
    if (model == "shape_mix") {
        low <- runif(n) < .5
        x <- array(0, c(d,d,n))
        if (any(low)) x[,,low] <- (nu/(2*d))*W(sum(low), 2*d)
        if (any(!low)) x[,,!low] <- .5*W(sum(!low), 2*nu)
        return(x)
    }
    if (model == "directional_tilt") return(.model_tilt(n, d, nu))
    x <- W()
    if (startsWith(model, "rad_")) {
        hit <- if (model %in% c("rad_pareto", "rad_gompertz", "rad_linear"))
            which(runif(n) < .15) else seq_len(n)
        if (length(hit)) {
            y <- x[,,hit,drop=FALSE]
            r <- .model_radial(length(hit), d, nu, model)
            x[,,hit] <- .model_mult(y, nu*d*r/.model_trace(y))
        }
    } else if (model %in% c("matrix_f", "matrix_beta")) {
        beta <- model == "matrix_beta"
        y <- if (beta) x + W() else W(df=nu+d+1)
        for (i in seq_len(n)) {
            h <- eigen(y[,,i], symmetric=TRUE)
            if (any(h$values <= 0)) stop("Nonpositive denominator eigenvalue")
            b <- tcrossprod(h$vectors * rep(h$values^(-.25), each=d))
            u <- b %*% x[,,i] %*% b
            x[,,i] <- (if (beta) nu else nu/2) * (u + t(u))
        }
    } else if (model == "local_tilt") {
        hit <- runif(n) < 2/sqrt(n)
        if (any(hit)) x[,,hit] <- .model_tilt(sum(hit), d, nu)
    } else if (model %in% c("copula_weak", "copula_strong", "local_copula")) {
        p <- switch(model, copula_weak=.1, copula_strong=1, local_copula=2/sqrt(n))
        hit <- which(runif(n) < p)
        if (length(hit)) {
            first <- x[,,hit,drop=FALSE]
            second <- W(length(hit))
            a <- .model_trace(first)
            b <- .model_trace(second)
            dispersion <- function(A, r) colSums(matrix(A, d*d)^2)/r^2
            larger <- dispersion(second,b) > dispersion(first,a)
            swap <- larger == (a > qchisq(.5, d*nu))
            if (any(swap)) x[,,hit[swap]] <-
                .model_mult(second[,,swap,drop=FALSE], a[swap]/b[swap])
        }
    } else if (model %in% c("mixture", "mixture_weak", "local_corr", "change_point")) {
        rho <- switch(model, mixture=.68, mixture_weak=.30, local_corr=.45, change_point=.5)
        side <- if (model == "change_point") ifelse(seq_len(n) <= n/2, 1, -1) else
            sample(c(-1,1), n, TRUE)
        if (model == "local_corr") side[runif(n) > 1/sqrt(n)] <- 0
        for (s in c(-1,1)) {
            hit <- side == s
            C <- I
            C[1,2] <- C[2,1] <- s*rho
            if (any(hit)) x[,,hit] <- .model_map(x[,,hit,drop=FALSE], t(chol(C)))
        }
    } else if (model %in% c("directional", "directional_weak")) {
        hit <- if (model == "directional") seq_len(n) else which(runif(n) < .2)
        for (i in hit) {
            vals <- eigen(x[,,i], symmetric=TRUE, only.values=TRUE)$values
            x[,,i] <- diag(vals[sample.int(d)])
        }
    } else if (model %in% c("contamination", "local_scale", "local_weak", "one_outlier")) {
        if (model == "one_outlier") {
            hit <- sample.int(n, 1L)
            mult <- 6
        } else {
            p <- switch(model, contamination=.08, local_scale=2/sqrt(n), local_weak=.5/sqrt(n))
            hit <- which(runif(n) < p)
            mult <- if (model == "contamination") 4 else 1.55
        }
        if (length(hit)) x[,,hit] <- mult*x[,,hit,drop=FALSE]
    } else if (model %in% c("tail_f16", "tail_f6")) {
        h <- if (model == "tail_f16") 16 else 6
        x <- .model_mult(x, (h-2)/rchisq(n, h))
    } else if (model == "log_scale") {
        x <- .model_mult(x, exp(.30*rnorm(n) - .30^2/2))
    } else if (model == "trace_fixed") {
        x <- .model_mult(x, nu*d/.model_trace(x))
    } else if (model == "det_fixed") {
        x <- .model_mult(x, nu*exp(-.model_logdet(x)/d))
    } else if (model == "rounded") {
        for (i in seq_len(n)) {
            L <- round(4*chol(x[,,i]))/4
            diag(L) <- pmax(diag(L), .25)
            x[,,i] <- crossprod(L)
        }
    } else stop("Unimplemented model: ", model)
    x
}

draw_spd <- function(n, d, nu, model="W", scale="I") {
    .check_model(n, d, nu, model)
    if (startsWith(model, "eb_")) {
        x <- .ebner_draw(n,d,nu,model)
        if (!identical(scale,"Ebner")) x <- 2*x
    } else if (model=="W" && identical(scale,"Ebner")) {
        x <- r_wishart(n,d,nu/2)
    } else {
        x <- .model_draw_identity(n, d, nu, model)
        if (identical(scale,"Ebner")) x <- x/2
    }
    if (!identical(scale, "I") && !identical(scale, "Ebner"))
        x <- .model_map(x, t(chol(model_scale(d, scale))))
    .model_logdet(x)
    x
}

# Optional model diagnostics. mu*S is the mean, D = E log|X| - log|E X|.
# pseudo_alpha solves the unrestricted population score, without applying
# sample-size-dependent safeguards. NA means that a reference is not supplied.
# These calculations use no simulated samples or stream state.
model_target <- function(n, d, nu, model = "W") {
    .check_model(n, d, nu, model)
    j <- seq_len(d) - 1
    gap <- function(df) {
        z <- (df-j)/2
        if (df < 2e4) sum(digamma(z)) - d*log(df/2) else
            sum(log1p(-j/df) - .5/z - 1/(12*z^2) + 1/(120*z^4) - 1/(252*z^6))
    }
    a <- nu/2
    mu <- nu
    D <- gap(nu)
    if (startsWith(model,"eb_")) {
        spec <- .ebner_grid[[model]]
        # The angular, axes and Bartlett alternatives preserve the mean
        # and determinant law. Opposite diagonal regimes change logdet only.
        if (spec$generator=="r_regime") D <- D + log1p(-spec$rho^2)
        if (spec$generator=="r_scale") D <- D - d*spec$sigma^2/2
    } else if (model %in% c("W","directional","directional_weak","directional_tilt","local_tilt",
                     "local_copula","copula_weak","copula_strong") ||
        startsWith(model,"bartlett_")) {
        # Same mean and expected log determinant as the generating Wishart.
    } else if (model %in% c("mixture","mixture_weak","local_corr")) {
        r <- switch(model, mixture=.68, mixture_weak=.30, local_corr=.45)
        p <- if (model == "local_corr") 1/sqrt(n) else 1
        D <- D + p*log1p(-r^2)
    } else if (model %in% c("local_scale","local_weak","contamination")) {
        p <- switch(model, local_scale=2/sqrt(n), local_weak=.5/sqrt(n), contamination=.08)
        b <- if (model == "contamination") 4 else 1.55
        mu <- mu * (1 + p*(b-1))
        D <- D + d*(p*log(b)-log1p(p*(b-1)))
    } else if (model == "shape_mix") {
        D <- (gap(2*d) + gap(2*nu))/2
    } else if (model == "inverse") {
        D <- d*log(a) - sum(digamma((nu+d+1-j)/2))
    } else if (model == "matrix_f") {
        D <- D + d*log(a) - sum(digamma((nu+d+1-j)/2))
    } else if (model == "matrix_beta") {
        D <- D - gap(2*nu)
    } else if (model == "lognormal") {
        t <- 1/sqrt(8)
        z <- if (d == 2) exp(t^2/2)*(1+t*exp(t^2/2)*sqrt(2*pi)*(pnorm(t)-.5)) else
            ((1+4*t^2)*exp(t^2)+2*exp(t^2/2))/3
        mu <- nu*z
        D <- -d*log(z)
    } else if (model == "trace_fixed") {
        D <- D + d*(log(d*a) - digamma(d*a))
    } else if (model == "det_fixed") {
        h <- (nu-j)/2
        q <- log(a-1/d) + sum(lgamma(h-1/d)-lgamma(h))
        mu <- nu*exp(q)
        D <- -d*q
    } else if (model %in% c("tail_f16","tail_f6")) {
        b <- if (model == "tail_f16") 8 else 3
        D <- D + d*(log(b-1)-digamma(b))
    } else if (model == "log_scale") {
        D <- D - d*.30^2/2
    } else if (startsWith(model, "rad_")) {
        v <- 1/(d*a)
        t <- v + sqrt(v*(v+1))
        p <- if (model %in% c("rad_pareto", "rad_linear", "rad_gompertz")) .15 else 1
        int <- function(f) integrate(function(x) f(x)*exp(-x), 0, Inf, rel.tol=1e-10)$value
        # For IG use its reflected log density, integrating over log R.
        h <- switch(model,
            rad_weibull = digamma(1)/4 - lgamma(1.25),
            rad_power = log1p(t) - t,
            rad_lognormal = -log1p(v)/2,
            rad_ig = integrate(function(x) -2*x*sinh(x/2)*exp(-(cosh(x)-1)/v)/
                                  sqrt(2*pi*v), 0, 12, rel.tol=1e-10)$value,
            rad_pareto = log(3) + digamma(1)-digamma(4),
            rad_gompertz = int(function(x) log(log1p(x)/.5963473623231941)),
            rad_linear = int(function(x) log((2*x/(sqrt(1+2*x)+1))/
                                               (sqrt(2*pi)*exp(.5)*pnorm(-1)))))
        D <- D + d*p*(h - digamma(d*a) + log(d*a))
    } else if (startsWith(model,"nc_") || startsWith(model,"sum_") ||
               startsWith(model,"scatter_")) {
        D <- NA_real_
    } else if (model %in% .model_catalog$model[.model_catalog$family=="stress"]) {
        D <- mu <- NA_real_
    } else stop("Missing reference classification: ", model)
    root <- if (is.na(D)) NA_real_ else if (D == gap(nu)) a else
        uniroot(function(b) gap(2*b)-D, c((d-1)/2+1e-8, max(1e6,100*nu)),
                tol=1e-11, check.conv=TRUE)$root
    data.frame(mean_factor=mu, gap=D, pseudo_alpha=root, interior=root>d-.5)
}
