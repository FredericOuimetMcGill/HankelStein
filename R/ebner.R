# Draw n independent m x m matrices. The i-th draw is X[, , i].
r_wishart <- function(n, m = 2, alpha = 5) {
  stopifnot(n >= 1, n == floor(n), m >= 2, m == floor(m), alpha > m - 0.5)
  # W_m(alpha, I) uses 2*alpha degrees of freedom and scale I/2 in R.
  rWishart(n, df = 2 * alpha, Sigma = diag(m) / 2)
}

# 1a. Keep the two Wishart eigenvalues and draw a new eigenvector angle.
r_angular <- function(n, alpha = 5, kappa = 0, epsilon = 0) {
  stopifnot(is.finite(kappa), kappa >= 0, abs(epsilon) <= 1,
            kappa == 0 || epsilon == 0)
  X <- r_wishart(n, 2, alpha)

  for (i in seq_len(n)) {
    lambda <- eigen(X[, , i], symmetric = TRUE, only.values = TRUE)$values

    # Propose a uniform angle on [0, pi) and accept with probability
    # proportional to exp(kappa*cos(4*theta)) or 1 + epsilon*cos(4*theta).
    repeat {
      theta <- runif(1, 0, pi)
      z <- cos(4 * theta)
      p <- if (epsilon == 0) exp(kappa * (z - 1)) else
        (1 + epsilon * z) / (1 + abs(epsilon))
      if (runif(1) < p) break
    }

    # Rotate the diagonal matrix of eigenvalues through theta.
    H <- matrix(c(cos(theta), sin(theta), -sin(theta), cos(theta)), 2, 2)
    X[, , i] <- H %*% diag(lambda) %*% t(H)
  }
  X
}

# 1b. Draw orientations in dimension m with density proportional to
# exp(kappa * sum(H^4)) relative to the uniform law on orthogonal matrices.
r_axes <- function(n, m = 3, alpha = 5, kappa = 1) {
  stopifnot(is.finite(kappa), kappa >= 0)
  X <- r_wishart(n, m, alpha)
  for (i in seq_len(n)) {
    # Accept a Wishart proposal using only its eigenvectors H.
    # Since sum(H^4) <= m, subtracting m gives a valid rejection bound.
    repeat {
      H <- eigen(X[, , i], symmetric = TRUE)$vectors
      if (log(runif(1)) < kappa * (sum(H^4) - m)) break
      X[, , i] <- r_wishart(1, m, alpha)[, , 1]
    }
  }
  X
}

# 2. Draw a lower triangular Bartlett factor and form X = L %*% t(L).
r_bartlett <- function(n, m = 2, alpha = 5, law = c("t", "laplace", "normal"),
                       nu = 5) {
  law <- match.arg(law)
  stopifnot(n >= 1, n == floor(n), m >= 2, m == floor(m), alpha > m - 0.5)
  if (law == "t") stopifnot(is.finite(nu), nu > 2)
  X <- array(0, c(m, m, n))
  shape <- alpha - (seq_len(m) - 1) / 2
  k <- m * (m - 1) / 2

  for (i in seq_len(n)) {
    # Generate independent squared diagonal entries with Gamma(shape, rate 1).
    L <- diag(sqrt(rgamma(m, shape = shape, rate = 1)))

    # Generate k independent entries below the diagonal, each with variance 1/2.
    # The difference of two independent Exp(2) draws is Laplace(0, scale 1/2).
    L[lower.tri(L)] <- switch(law,
      t       = sqrt((nu - 2) / (2 * nu)) * rt(k, df = nu),
      laplace = rexp(k, rate = 2) - rexp(k, rate = 2),
      normal  = rnorm(k, sd = sqrt(1 / 2))
    )
    X[, , i] <- tcrossprod(L)
  }
  X
}

# 3. Choose one of two diagonal scale matrices independently for each draw.
r_regime <- function(n, m = 2, alpha = 5, rho = 0.5) {
  stopifnot(rho >= 0, rho < 1)
  X <- r_wishart(n, m, alpha)
  B <- sample(c(-1, 1), n, replace = TRUE)
  for (i in seq_len(n)) {
    # Multiply the first two rows and matching columns by the scale factors.
    d <- sqrt(c(1 + B[i] * rho, 1 - B[i] * rho, rep(1, m - 2)))
    X[, , i] <- diag(d) %*% X[, , i] %*% diag(d)
  }
  X
}

# 4. Multiply each Wishart matrix by its own independent lognormal draw.
r_scale <- function(n, m = 2, alpha = 5, sigma = 0.4) {
  stopifnot(is.finite(sigma), sigma >= 0)
  X <- r_wishart(n, m, alpha)
  # The shift -sigma^2/2 gives a multiplier with mean one.
  R <- rlnorm(n, meanlog = -sigma^2 / 2, sdlog = sigma)
  sweep(X, 3, R, "*")
}

# Generate samples of 100 matrices using each construction.
# set.seed(123)
# X0 <- r_wishart(100)
# X1 <- r_angular(100, kappa = 2)
# X2 <- r_angular(100, epsilon = 0.8)
# X3 <- r_axes(100, m = 3, kappa = 1)
# X4 <- r_bartlett(100, law = "t", nu = 5)
# X5 <- r_bartlett(100, law = "laplace")
# X6 <- r_regime(100, rho = 0.5)
# X7 <- r_scale(100, sigma = 0.4)
