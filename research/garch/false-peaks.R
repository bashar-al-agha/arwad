# The highest peak of the likelihood of an EGARCH(1,1) model is not always an estimate.
#
# log h[t] = omega + alpha z[t - 1] + gamma (|z[t - 1]| - E|z|) + beta log h[t - 1], with
# z = e / sqrt(h). A change of log h[t - 1] changes log h[t] by
#   beta - (alpha z[t - 1] + gamma |z[t - 1]|) / 2
# times as much. Where the products of these factors grow, the variances of the model
# depend on the first one for ever, and the likelihood jumps up and down with the smallest
# change of a parameter (Wintenberger, 2013). Its highest peak can lie there.
#
# This script maximises the likelihood as textbooks write it from 40 starting points with
# nlminb(), and counts the series in which the highest peak is of this kind (the influence
# of a variance on a later one grows more than tenfold). aw_garch() keeps to parameters
# where it does not.
# Run from the repository root: Rscript research/garch/false-peaks.R
suppressPackageStartupMessages(library(arwad))
if (!exists("aw_garch_paths")) for (f in c("aw_garch_spec", "aw_garch_at", "aw_garch_paths")) assign(f, getFromNamespace(f, "arwad"))
R <- as.integer(Sys.getenv("SERIES", "150"))

# Minus the mean log-likelihood (normal distribution), and the largest growth of the
# influence of a variance on a later one, as a logarithm.
egarch <- aw_compile(function(mu, omega, alpha, gamma, beta, y) {
  n <- length(y)
  s <- 0
  for (t in seq_len(n)) s <- s + (y[t] - mu) * (y[t] - mu)
  l <- log(s / n)
  z <- 0
  a <- sqrt(2 / 3.14159265358979323846)
  size <- a
  sum <- 0
  now <- 0
  most <- 0
  for (t in seq_len(n)) {
    l <- omega + alpha * z + gamma * (size - a) + beta * l
    if (l > 700) l <- 700
    if (l < -700) l <- -700
    z <- (y[t] - mu) * exp(-0.5 * l)
    if (z > 1e6) z <- 1e6
    if (z < -1e6) z <- -1e6
    size <- abs(z)
    sum <- sum + l + z * z
    now <- now + log(abs(beta - 0.5 * (alpha * z + gamma * size)) + 1e-300)
    if (now < 0) now <- 0
    if (now > most) most <- now
  }
  c(0.5 * (log(2 * 3.14159265358979323846) + sum / n), most)
}, name = "egarch_textbook")

starts <- expand.grid(alpha = c(-0.1, 0, 0.1), gamma = c(-0.3, -0.1, 0.1, 0.25), beta = c(0.5, 0.9, 0.98))
starts <- rbind(starts, data.frame(alpha = 0, gamma = 0.05, beta = c(0, 0.3, 0.7, 0.95)))
highest <- function(y) {
  y <- (y - mean(y)) / sd(y)
  f <- function(p) if (all(is.finite(p))) egarch(p[1L], p[2L], p[3L], p[4L], tanh(p[5L]), y)[1L] else 1e6
  fits <- lapply(seq_len(nrow(starts)), function(i) nlminb(c(0, 0, starts$alpha[i], starts$gamma[i], atanh(starts$beta[i])), f, control = list(iter.max = 300L)))
  p <- fits[[which.min(vapply(fits, `[[`, 0, "objective"))]]$par
  v <- egarch(p[1L], p[2L], p[3L], p[4L], tanh(p[5L]), y)
  c(loglik = -length(y) * v[1L], growth = exp(v[2L]), gamma = p[4L], mu = p[1L], omega = p[2L], alpha = p[3L], beta = tanh(p[5L]))
}

none <- function(n) matrix(0, n, 0)
cases <- list(list("normal", "EGARCH", 500L), list("t5", "GARCH", 500L), list("t5", "EGARCH", 500L), list("skewed", "GARCH", 500L), list("skewed", "EGARCH", 500L), list("t5", "EGARCH", 1000L), list("skewed", "EGARCH", 1000L))
cat("Shocks, model and length of the series; series with a false highest peak; log-likelihood above that of aw_garch() and gamma there (medians); at the estimates of aw_garch(): largest growth, series without a peak\n")
for (case in cases) {
  n <- case[[3L]]
  set.seed(n + match(case[[1L]], c("normal", "t5", "skewed")))
  k <- (n + 300L) * R
  Z <- matrix(switch(case[[1L]], normal = rnorm(k), t5 = rt(k, 5) / sqrt(5 / 3), skewed = (rchisq(k, 4) - 4) / sqrt(8)), ncol = R)
  spec <- aw_garch_spec(tolower(case[[2L]]), c(1, 1), c(0, 0), "no", "normal")
  theta <- if (case[[2L]] == "GARCH") c(0.05, 0.02, 0.08, 0.90) else c(0.05, 0, -0.08, 0.15, 0.97)
  Y <- aw_garch_paths(theta, Z, none(n + 300L), none(n + 300L), spec, aw_garch_at(spec, 0L, 0L), 1)[-(1:300), ]
  P <- vapply(seq_len(R), function(i) {
    y <- Y[, i]
    a <- aw_garch(y, "egarch", B = 0, checks = FALSE)
    cf <- coef(a)
    v <- egarch(cf[["mu"]], cf[["omega"]], cf[["alpha1"]], cf[["gamma1"]], cf[["beta1"]], y)
    h <- highest(y)
    c(h[["loglik"]] - n * log(sd(y)) - a$loglik, h[["growth"]], h[["gamma"]], exp(v[2L]), "no peak" %in% a$model$edge)
  }, numeric(5L))
  false <- P[2L, ] > 10
  cat(sprintf("%-7s %-7s %5d: %3d of %d; %s; growth %.1f, without a peak %d\n", case[[1L]], case[[2L]], n, sum(false), R,
              if (any(false)) sprintf("+%.1f, gamma %.2f", median(P[1L, false]), median(P[3L, false])) else "-", max(P[4L, ]), sum(P[5L, ])))
}
