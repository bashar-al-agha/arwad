# The model of aw_garch() written out in R: residuals, variances, standardised residuals
# and the terms of the log-likelihood for given parameters, by loops over the periods.
# The tests compare the native code with it.
garch_plain <- function(theta, y, X, V, spec, at) {
  n <- length(y)
  type <- spec[1L]
  a <- spec[4L]
  mx <- max(spec[2:5])
  ar <- theta[at$ar]
  ma <- theta[at$ma]
  al <- theta[at$alpha]
  ga <- if (type > 1L) theta[at$gamma] else numeric(length(al))
  be <- theta[at$beta]
  om <- theta[at$omega]
  lam <- if (length(at$lambda)) theta[at$lambda] else 0
  nu <- if (length(at$nu)) theta[at$nu] else Inf
  u <- u0 <- as.numeric(y - theta[1L] - X %*% theta[at$b])
  g <- as.numeric(V %*% theta[at$zeta])
  arma <- function(u, e, t) {
    if (t <= a) return(u[t])
    j <- seq_len(min(length(ma), t - 1L))
    u[t] - sum(ar * u[t - seq_len(a)]) - sum(ma[j] * e[t - j])
  }
  e <- u0
  if (a + spec[5L]) for (t in seq_len(n)) e[t] <- arma(u0, e, t)
  s0 <- mean(e^2)
  kap <- if (is.finite(nu)) 2 * sqrt(nu - 2) * exp(lgamma((nu + 1) / 2) - lgamma(nu / 2)) / ((nu - 1) * sqrt(pi)) else sqrt(2 / pi)
  # Each series with mx values before the first: the averages of the series, and what is
  # expected of z.
  h <- square <- rep(s0, mx + n)
  down <- rep(mean(e^2 * (e < 0)), mx + n)
  z <- numeric(mx + n)
  size <- rep(kap, mx + n)
  p <- seq_along(al)
  q <- seq_along(be)
  for (t in seq_len(n)) {
    i <- mx + t
    if (spec[8L] || t > mx) {
      h[i] <- if (type < 3L) om * exp(g[t]) + sum(al * square[i - p] + ga * down[i - p]) + sum(be * h[i - q])
              else exp(om + g[t] + sum(al * z[i - p] + ga * (size[i - p] - kap)) + sum(be * log(h[i - q])))
    }
    if (lam != 0) {
      u[t] <- u0[t] - lam * h[i]^(spec[6L] / 2)
      e[t] <- arma(u, e, t)
    }
    square[i] <- e[t]^2
    down[i] <- if (e[t] < 0) square[i] else 0
    z[i] <- e[t] / sqrt(h[i])
    size[i] <- abs(z[i])
  }
  h <- h[mx + seq_len(n)]
  z <- z[mx + seq_len(n)]
  dens <- if (is.finite(nu)) stats::dt(z * sqrt(nu / (nu - 2)), nu, log = TRUE) + 0.5 * log(nu / (nu - 2)) else stats::dnorm(z, log = TRUE)
  list(e = e, h = h, z = z, loglik = dens - log(h) / 2)
}

garch_none <- function(n) matrix(0, n, 0L)

# Daily returns of a stock index in percent, and series of a model with given shocks.
garch_returns <- function(index = "DAX") 100 * diff(log(datasets::EuStockMarkets[, index]))
garch_series <- function(theta, shocks, model = "garch", X = NULL, V = NULL, in.mean = "no", mean = c(0, 0)) {
  n <- NROW(shocks)
  spec <- arwad:::aw_garch_spec(model, c(1, 1), mean, in.mean, "normal")
  if (is.null(X)) X <- garch_none(n)
  if (is.null(V)) V <- garch_none(n)
  drop(arwad:::aw_garch_paths(theta, as.matrix(shocks), X, V, spec, arwad:::aw_garch_at(spec, ncol(X), ncol(V)), 1))
}
