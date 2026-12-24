# The model of aw_meta() written out in R, with the full covariance matrix of the effects:
# the restricted log-likelihood without its constant, the coefficients, the inverse of X'WX
# and the mean square of the standardised residuals.
meta_plain <- function(y, S, X) {
  W <- solve(S)
  A <- crossprod(X, W %*% X)
  b <- solve(A, crossprod(X, W %*% y))
  r <- y - X %*% b
  Q <- sum(r * (W %*% r))
  half <- function(M) as.numeric(determinant(M)$modulus) / 2
  list(loglik = -half(S) - Q / 2 - half(A), b = as.numeric(b), C = solve(A), scale = Q / (length(y) - ncol(X)), W = W, r = as.numeric(r))
}

# The covariance matrix of effects from several studies.
meta_cov <- function(v, study, rho = 0, tau2 = 0, omega2 = 0) {
  same <- outer(study, study, "==")
  S <- same * (tau2 + rho * sqrt(outer(v, v)))
  diag(S) <- tau2 + omega2 + v
  S
}

# Robust standard errors with the correction CR2, Satterthwaite's degrees of freedom, and the
# p-value of Hotelling's test (HTZ) for the coefficients `joint`, with full matrices (Pustejovsky
# and Tipton, 2018).
meta_cr2 <- function(y, S, X, study, joint = integer()) {
  n <- length(y)
  p <- ncol(X)
  W <- solve(S)
  M <- solve(crossprod(X, W %*% X))
  b <- M %*% crossprod(X, W %*% y)
  e <- y - X %*% b
  rest <- diag(n) - X %*% M %*% t(X) %*% W
  # The n x p matrices whose column l has the weights of a study's adjusted residuals.
  G <- lapply(split(seq_len(n), study), function(i) {
    D <- chol(S[i, i, drop = FALSE])
    o <- eigen(D %*% (rest %*% S %*% t(rest))[i, i, drop = FALSE] %*% t(D), symmetric = TRUE)
    keep <- o$values > 1e-12 * max(o$values)
    half <- o$vectors[, keep, drop = FALSE] %*% (t(o$vectors[, keep, drop = FALSE]) / sqrt(o$values[keep]))
    t(rest[i, , drop = FALSE]) %*% t(D) %*% half %*% D %*% W[i, i, drop = FALSE] %*% X[i, , drop = FALSE] %*% M
  })
  # rest'e = e, because the residuals have no part along X.
  u <- vapply(G, function(g) drop(crossprod(g, y)), numeric(p))
  V <- tcrossprod(matrix(u, p))
  cov <- function(s, t) outer(seq_along(G), seq_along(G), Vectorize(function(i, j) sum(s * crossprod(G[[i]], S %*% G[[j]]) %*% t)))
  unit <- diag(p)
  df <- vapply(seq_len(p), function(l) { Q <- cov(unit[, l], unit[, l]); sum(diag(Q))^2 / sum(Q^2) }, 0)
  out <- list(se = sqrt(diag(V)), df = df)
  if (length(joint)) {
    q <- length(joint)
    o <- eigen(M[joint, joint], symmetric = TRUE)
    T <- unit[, joint] %*% o$vectors %*% (t(o$vectors) / sqrt(o$values))
    var <- 0
    for (s in seq_len(q)) for (t in seq_len(q)) { Q <- cov(T[, s], T[, t]); var <- var + sum(cov(T[, s], T[, s]) * cov(T[, t], T[, t])) + sum(Q * t(Q)) }
    eta <- q * (q + 1) / var
    out$p.joint <- pf((eta - q + 1) / (eta * q) * drop(b[joint] %*% solve(V[joint, joint], b[joint])), q, eta - q + 1, lower.tail = FALSE)
  }
  out
}

# Thirteen trials of a vaccine against tuberculosis (Colditz et al., 1994).
meta_trials <- function() {
  aw_effect("RR", c(4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27), c(123, 306, 231, 13598, 5069, 1541, 2545, 88391, 7499, 1716, 50634, 2498, 16913),
            c(11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29), c(139, 303, 220, 12867, 5808, 1451, 629, 88391, 7277, 1665, 27338, 2341, 17854),
            data = data.frame(latitude = c(44, 55, 42, 52, 13, 44, 19, 13, 27, 42, 18, 33, 33)))
}

# Random studies, one or several effects each.
meta_random <- function(K, most = 1L, tau2 = 0.05, omega2 = 0) {
  m <- if (most > 1L) c(most, sample.int(most, K - 1L, TRUE)) else rep(1L, K)
  id <- rep(seq_len(K), m)
  n <- length(id)
  x <- rnorm(K)[id]
  v <- exp(rnorm(n, -3, 0.7))
  data.frame(effect = 0.2 + 0.1 * x + rnorm(K, 0, sqrt(tau2))[id] + rnorm(n, 0, sqrt(omega2 + v)), variance = v, id = id, x = x, z = rnorm(n), kind = rep(c("a", "b", "c"), length.out = K)[id])
}

# A random strange data set and model as arguments of aw_meta(): few studies, equal effects,
# very different variances, groups with one study, no intercept, missing values.
meta_strange <- function(seed) {
  set.seed(seed)
  pick <- function(...) sample(c(...), 1L)
  K <- sample(2:14, 1L)
  id <- if (runif(1) < 0.45) rep(seq_len(K), sample(4L, K, TRUE, prob = c(3, 2, 1, 1))) else seq_len(K)
  n <- length(id)
  v <- switch(pick("same", "spread", "tiny", "huge"), same = rep(0.05, n), spread = 0.05 * exp(rnorm(n)), tiny = c(1e-5, rep(0.05, n - 1L)), huge = c(50, rep(0.05, n - 1L)))
  y <- switch(pick("random", "random", "random", "equal", "zero", "two values", "outlier"), random = pick(0, 0.3, 1) + rnorm(K, 0, pick(0, 0.5))[id] + rnorm(n, 0, sqrt(v)),
              equal = rep(0.3, n), zero = numeric(n), "two values" = rep(c(0.1, 0.4), length.out = n), outlier = c(5, rep(0.1, n - 1L)))
  at <- if (n > K && runif(1) < 0.3) seq_len(n) else id
  m <- max(at)
  d <- data.frame(effect = y, variance = v, id = id, x = switch(pick("number", "zeros", "years"), number = rnorm(m), zeros = c(1, numeric(m - 1L)), years = 2000 + seq_len(m))[at],
                  g = switch(pick("two", "three", "single"), two = rep(c("a", "b"), length.out = m), three = rep(c("a", "b", "c"), length.out = m), single = c("a", rep("b", m - 1L)))[at])
  if (runif(1) < 0.1) d$effect[sample(n, 1L)] <- NA
  form <- pick("none", "none", "none", "~ x", "~ g", "~ 0 + g", "~ 0 + x", "~ x + g")
  c(list(data = d, moderators = if (form != "none") stats::as.formula(form), measure = switch(pick("none", "none", "OR", "ZCOR", "PLO"), OR = "OR", ZCOR = "ZCOR", PLO = "PLO"), level = pick(0.95, 0.9, 0.99), B = 199L),
    if (n > K) list(study = id))
}
