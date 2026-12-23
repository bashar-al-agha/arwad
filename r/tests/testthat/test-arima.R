# aw_arima(), aw_arima_select(), aw_forecast_check() (ADR-0020). The likelihood and
# the forecasts are checked against the multivariate normal distribution with the
# covariance matrix from R's ARMAacf(), which shares no code with the engine; the
# estimates against stats::arima() where that is exact.

# An ARMA model written out: covariance matrix of n values for innovations of variance 1.
arma_cov <- function(ar, ma, n) {
  r <- as.numeric(stats::ARMAacf(if (length(ar)) ar else 0, if (length(ma)) ma else 0, n))
  sum(c(1, stats::ARMAtoMA(ar, ma, 5000))^2) * stats::toeplitz(r[seq_len(n)])
}

# phi(B) Phi(B^s) and theta(B) Theta(B^s) multiplied out, in R's signs.
arma_full <- function(cf, ord) {
  at <- split(cf, factor(rep(1:4, ord[1:4]), 1:4))
  mul <- function(a, A, sign) {
    z <- 1
    if (length(A)) z <- c(1, as.numeric(rbind(matrix(0, ord[5L] - 1L, length(A)), sign * A)))
    out <- numeric(length(z) + length(a))
    for (i in seq_along(z)) out[i + 0:length(a)] <- out[i + 0:length(a)] + z[i] * c(1, sign * a)
    sign * out[-1L]
  }
  list(ar = mul(at[[1L]], at[[3L]], -1), ma = mul(at[[2L]], at[[4L]], 1))
}

# Profile log-likelihood of y with regressors Z; `restricted` integrates them out.
normal_loglik <- function(y, Z, ar, ma, restricted = FALSE) {
  seen <- !is.na(y)
  V <- arma_cov(ar, ma, length(y))[seen, seen]
  U <- chol(V)
  e <- backsolve(U, y[seen], transpose = TRUE)
  A <- backsolve(U, Z[seen, , drop = FALSE], transpose = TRUE)
  n <- sum(seen) - if (restricted) ncol(Z) else 0
  q <- qr(A)
  s2 <- sum(qr.resid(q, e)^2) / n
  det <- 2 * sum(log(diag(U))) + if (restricted) 2 * sum(log(abs(diag(qr.R(q))))) - determinant(crossprod(Z[seen, , drop = FALSE]))$modulus[[1L]] else 0
  c(loglik = -0.5 * (n * (log(2 * pi * s2) + 1) + det), s2 = s2)
}

arima_test_model <- function(s) {
  set.seed(s)
  ord <- c(sample(0:3, 1L), sample(0:3, 1L), sample(0:1, 1L, prob = c(3, 1)), sample(0:1, 1L, prob = c(3, 1)), 1L)
  if (sum(ord[3:4])) ord[5L] <- sample(c(4L, 7L), 1L)
  d <- sum(ord[1:4])
  k <- sample(0:3, 1L)
  n <- sample((sum(ord[1:2]) + ord[5L] * sum(ord[3:4]) + k + 8L):70, 1L)
  Z <- cbind(rep(1, n), seq_len(n), stats::rnorm(n))[, seq_len(k), drop = FALSE]
  list(ord = as.integer(ord), d = d, n = n, Z = Z, y = 3 * (k > 0) + as.numeric(stats::filter(stats::rnorm(n), 0.6, "recursive")), eta = stats::rnorm(d, 0, 0.7))
}

test_that("the engine gives the same bits as GNU R", {
  skip_if_no_toolchain()
  k <- arwad:::aw_arima_kernel
  g <- arwad:::aw_arima_unit()
  for (s in 1:10) {
    m <- arima_test_model(s)
    X <- if (ncol(m$Z)) unname(qr.Q(qr(m$Z))) else m$Z
    gone <- if (s %% 2L) ncol(X) else 0L
    start <- unname(arwad:::aw_arima_points(3L, max(m$d, 1L)))[, seq_len(m$d), drop = FALSE]
    args <- list(m$y, X, 1L, m$n, 1L, gone, m$ord, start, matrix(0, 0L, m$d), 1L, 3L, 1e-9)
    expect_same_as_r(k, g, args, paste("model", s, "of one series"))
    # Several series of different lengths, evaluated once each.
    len <- as.integer(c(m$n, m$n, m$n - 3L))
    eta <- matrix(stats::rnorm(3L * m$d, 0, 0.8), 3L, m$d)
    args <- list(c(m$y, rev(m$y), m$y), X, c(1L, 1L + m$n, 1L + 2L * m$n), len, c(1L, 1L, 1L), gone, m$ord, matrix(0, 0L, m$d), eta, 1L, 0L, 0)
    expect_same_as_r(k, g, args, paste("model", s, "of three series"))
  }
})

test_that("the likelihood is that of the multivariate normal distribution", {
  worst <- 0
  for (s in 1:60) {
    m <- arima_test_model(s)
    miss <- if (s %% 3L == 0L) sample(m$n, 3L)
    y <- replace(m$y, miss, NA)
    o <- list(d = 0L, D = 0L, s = m$ord[5L], ord = m$ord)
    dat <- arwad:::aw_arima_data(y, m$Z, o)
    f <- arma_full(as.numeric(arwad:::aw_arima_coef(m$eta, m$ord)), m$ord)
    for (restricted in c(FALSE, TRUE)) {
      gone <- if (restricted) dat$k else dat$m
      r <- arwad:::aw_arima_run(dat, m$ord, matrix(m$eta, 1L), 0L, gone)
      got <- -0.5 * ((dat$n - gone) * (log(2 * pi) + r[1L] + 1) + dat$det)
      want <- normal_loglik(y, m$Z, f$ar, f$ma, restricted)
      # The basis of the regressors after the marks differs from Z by a constant.
      if (restricted && ncol(m$Z)) {
        A <- cbind(diag(m$n)[, miss, drop = FALSE], m$Z)
        want[1L] <- want[1L] - 0.5 * (determinant(crossprod(m$Z[!is.na(y), , drop = FALSE]))$modulus[[1L]] - determinant(crossprod(A))$modulus[[1L]])
      }
      worst <- max(worst, abs(got - want[[1L]]) / m$n, abs(r[2L] / want[[2L]] - 1))
    }
  }
  expect_lt(worst, 1e-9)
})

test_that("many autoregressions at once give the values of one at a time", {
  # The first way uses products of lags, the second the filters.
  for (s in 1:8) {
    set.seed(s)
    ord <- as.integer(c(1L + s %% 3L, 0L, s %% 2L, 0L, if (s %% 2L) 4L else 1L))
    d <- sum(ord[1:4])
    n <- 60L
    X <- unname(qr.Q(qr(cbind(1, seq_len(n), stats::rnorm(n)))))
    eta <- matrix(stats::rnorm(12L * d, 0, 0.9), 12L)
    y <- cumsum(stats::rnorm(n))
    one <- rep(1L, 12L)
    f <- arwad:::aw_arima_unit()
    a <- f(y, X, one, rep(n, 12L), one, 3L, ord, matrix(0, 0L, d), eta, 1L, 0L, 0)
    b <- do.call(rbind, lapply(seq_len(12L), function(i) f(y, X, 1L, n, 1L, 3L, ord, matrix(0, 0L, d), eta[i, , drop = FALSE], 1L, 0L, 0)))
    expect_lt(max(abs(a - b) / (1 + abs(b))), 1e-9)
  }
})

test_that("aw_arima() finds the estimates of stats::arima() where that is exact", {
  ct <- list(reltol = 1e-14, maxit = 1000)
  year <- as.numeric(stats::time(LakeHuron)) - 1920
  pairs <- list(
    list(aw_arima(lh, c(1, 0, 0)), stats::arima(lh, c(1, 0, 0), optim.control = ct)),
    list(aw_arima(lh, c(3, 0, 0)), stats::arima(lh, c(3, 0, 0), optim.control = ct)),
    list(aw_arima(LakeHuron, c(2, 0, 0), xreg = year), stats::arima(LakeHuron, c(2, 0, 0), xreg = year, optim.control = ct)),
    list(aw_arima(presidents, c(3, 0, 0)), stats::arima(presidents, c(3, 0, 0), optim.control = ct)))
  for (z in pairs) {
    a <- z[[1L]]
    b <- z[[2L]]
    # Both searches end within a small distance of the same maximum.
    expect_lt(abs(a$loglik - b$loglik), 1e-6)
    expect_gt(a$loglik, b$loglik - 1e-9)
    expect_lt(max(abs(unname(coef(a)) - unname(coef(b))) / sqrt(diag(stats::vcov(b)))), 1e-3)
    expect_lt(max(abs(sqrt(diag(stats::vcov(a)) / diag(stats::vcov(b))) - 1)), 0.01)
    expect_equal(AIC(a), AIC(b), tolerance = 1e-7)
    expect_equal(as.numeric(residuals(a)), as.numeric(residuals(b)), tolerance = 1e-3)
    expect_identical(stats::nobs(a), stats::nobs(b))
  }
})

test_that("the maximum is found where stats::arima() stops below it", {
  a <- aw_arima(log(JohnsonJohnson), c(1, 0, 1), c(1, 0, 1))
  b <- stats::arima(log(JohnsonJohnson), c(1, 0, 1), c(1, 0, 1), method = "ML")
  expect_gt(a$loglik, 77.5)
  expect_gt(a$loglik, b$loglik + 1)
  f <- arma_full(coef(a)[1:4], c(1L, 1L, 1L, 1L, 4L))
  expect_equal(a$loglik, normal_loglik(as.numeric(log(JohnsonJohnson)), matrix(1, 84L), f$ar, f$ma)[[1L]], tolerance = 1e-5)
})

test_that("close to a unit root the likelihood stays exact", {
  # stats::arima() reports 77.03 for these estimates.
  y <- log(UKgas)
  b <- stats::arima(y, c(2, 0, 0), c(1, 0, 0), method = "ML")
  f <- arma_full(coef(b)[1:3], c(2L, 0L, 1L, 0L, 4L))
  z <- as.numeric(y) - coef(b)[["intercept"]]
  exact <- function(z, f, s2) {
    U <- chol(arma_cov(f$ar, f$ma, length(z)))
    -0.5 * (length(z) * log(2 * pi * s2) + 2 * sum(log(diag(U))) + sum(backsolve(U, z, transpose = TRUE)^2) / s2)
  }
  expect_gt(b$loglik - exact(z, f, b$sigma2), 10)
  a <- aw_arima(y, c(2, 0, 0), c(1, 0, 0))
  g <- arma_full(coef(a)[1:3], c(2L, 0L, 1L, 0L, 4L))
  expect_equal(a$loglik, exact(as.numeric(y) - coef(a)[["intercept"]], g, a$sigma2), tolerance = 1e-5)
  expect_gt(a$loglik, exact(z, f, b$sigma2) + 5)
})

test_that("REML is that of nlme::gls()", {
  skip_if_not_installed("nlme")
  d <- data.frame(y = as.numeric(LakeHuron), t = seq_along(LakeHuron) - 49)
  for (p in 1:2) {
    a <- aw_arima(d$y, c(p, 0, 0), xreg = d$t, method = "REML")
    b <- nlme::gls(y ~ t, d, correlation = nlme::corARMA(p = p, q = 0), method = "REML", control = list(tolerance = 1e-10, msTol = 1e-12))
    expect_lt(max(abs(coef(a)[1:p] - coef(b$modelStruct$corStruct, unconstrained = FALSE))), 1e-3)
    expect_lt(max(abs(coef(a)[p + 1:2] - coef(b)) / sqrt(diag(b$varBeta))), 1e-3)
    expect_equal(unname(sqrt(diag(stats::vcov(a))[p + 1:2])), unname(sqrt(diag(b$varBeta))), tolerance = 1e-3)
  }
})

test_that("missing values are estimated by their expectation given the others", {
  a <- aw_arima(presidents, c(1, 0, 0))
  y <- as.numeric(presidents)
  miss <- which(is.na(y))
  V <- arma_cov(coef(a)[["ar1"]], numeric(), length(y))
  m <- coef(a)[["intercept"]]
  want <- m + V[miss, -miss] %*% solve(V[-miss, -miss], y[-miss] - m)
  expect_equal(unname(a$missing), as.numeric(want), tolerance = 1e-8)
  expect_identical(names(a$missing), as.character(miss))
  expect_equal(a$loglik, normal_loglik(y, matrix(1, length(y)), coef(a)[["ar1"]], numeric())[[1L]], tolerance = 1e-9)
})

test_that("forecasts and their standard errors are those of the full covariance matrix", {
  check <- function(a, y, Z, new, ar, ma, h, dif = NULL) {
    # Differences as a linear map; the levels follow from the last values.
    n <- length(y)
    G <- arma_cov(ar, ma, n + h)
    i <- seq_len(n)
    j <- n + seq_len(h)
    Vi <- solve(G[i, i])
    W <- G[j, i]
    S <- solve(t(Z) %*% Vi %*% Z)
    b <- S %*% t(Z) %*% Vi %*% y
    D <- new - W %*% Vi %*% Z
    p <- new %*% b + W %*% Vi %*% (y - Z %*% b)
    E <- a$sigma2 * (G[j, j] - W %*% Vi %*% t(W) + D %*% S %*% t(D))
    if (!is.null(dif)) {
      p <- dif + cumsum(p)
      L <- lower.tri(diag(h), TRUE) * 1
      E <- L %*% E %*% t(L)
    }
    q <- predict(a, h, newxreg = if (is.null(dif) && ncol(Z) > 1L) new[, -1L])
    expect_equal(as.numeric(q$pred), as.numeric(p), tolerance = 1e-8)
    expect_equal(as.numeric(q$se), sqrt(diag(E)), tolerance = 1e-8)
    expect_equal(as.numeric(q$upper - q$pred), stats::qnorm(0.975) * as.numeric(q$se))
  }
  a <- aw_arima(lh, c(2, 0, 1))
  check(a, as.numeric(lh), matrix(1, 48), matrix(1, 10), coef(a)[1:2], coef(a)[[3L]], 10)
  year <- as.numeric(stats::time(LakeHuron)) - 1920
  a <- aw_arima(LakeHuron, c(2, 0, 0), xreg = year)
  check(a, as.numeric(LakeHuron), cbind(1, year), cbind(1, 53:62), coef(a)[1:2], numeric(), 10)
  a <- aw_arima(Nile, c(1, 1, 0), include.drift = TRUE)
  check(a, diff(as.numeric(Nile)), matrix(1, 99), matrix(1, 6), coef(a)[[1L]], numeric(), 6, Nile[100])
  p <- predict(a, 3)
  expect_equal(stats::tsp(p$pred), c(1971, 1973, 1))
  # Without regressors, the forecasts of stats::arima().
  a <- aw_arima(USAccDeaths, c(0, 1, 1), c(0, 1, 1))
  b <- stats::arima(USAccDeaths, c(0, 1, 1), c(0, 1, 1), fixed = coef(a), transform.pars = FALSE, kappa = 1e8)
  expect_equal(as.numeric(predict(a, 24)$pred), as.numeric(predict(b, 24)$pred), tolerance = 1e-6)
})

test_that("differences, missing values and a regressor together keep to the normal distribution", {
  # The missing and the future values are unknown coefficients in a regression for the
  # differences, next to that of the regressor.
  y <- log(as.numeric(AirPassengers))[1:72]
  miss <- c(5L, 20L, 21L, 50L)
  y[miss] <- NA
  x <- sin(1:78 / 5)
  a <- aw_arima(stats::ts(y, frequency = 12), c(1, 1, 1), c(0, 1, 1), xreg = x[1:72])
  f <- arma_full(coef(a)[c("ar1", "ma1", "sma1")], c(1, 1, 0, 1, 12))
  gls <- function(n, unknown) {
    D <- diff(diff(diag(n)), 12L)
    U <- chol(arma_cov(f$ar, f$ma, n - 13L))
    X <- backsolve(U, cbind(-D[, unknown], D %*% x[seq_len(n)]), transpose = TRUE)
    e <- backsolve(U, D %*% replace(numeric(n), setdiff(1:72, miss), y[-miss]), transpose = TRUE)
    S <- solve(crossprod(X))
    b <- drop(S %*% crossprod(X, e))
    list(b = b, S = S, rss = sum((e - X %*% b)^2), det = 2 * sum(log(diag(U))) + determinant(crossprod(X[, seq_along(unknown)]))$modulus[[1L]])
  }
  g <- gls(72L, miss)
  N <- 72L - 13L - 4L
  expect_equal(a$sigma2, g$rss / N, tolerance = 1e-8)
  expect_equal(a$loglik, -0.5 * (N * (log(2 * pi * g$rss / N) + 1) + g$det), tolerance = 1e-8)
  expect_equal(unname(a$missing), g$b[1:4], tolerance = 1e-8)
  expect_equal(coef(a)[[4L]], g$b[5L], tolerance = 1e-7)
  # Six values ahead.
  g <- gls(78L, c(miss, 73:78))
  p <- predict(a, 6, newxreg = x[73:78])
  expect_equal(as.numeric(p$pred), g$b[5:10], tolerance = 1e-8)
  expect_equal(as.numeric(p$se), sqrt(a$sigma2 * diag(g$S)[5:10]), tolerance = 1e-8)
})

test_that("aw_arima_select() returns the best of all models", {
  a <- aw_arima_select(LakeHuron, d = 0, max.p = 2, max.q = 2, max.order = 3)
  one <- function(p, q, m) {
    f <- aw_arima(LakeHuron, c(p, 0, q), include.mean = m)
    k <- length(coef(f)) + 1
    c(aicc = AIC(f) + 2 * k * (k + 1) / (98 - k - 1), edge = max(f$roots) > 1 / 1.01)
  }
  for (i in which(!a$models$edge)[1:4]) {
    m <- a$models[i, ]
    expect_equal(m$aicc, one(m$p, m$q, m$constant)[["aicc"]], tolerance = 1e-6)
  }
  expect_identical(nrow(a$models), 16L)
  expect_false(is.unsorted(a$models$aicc[!a$models$edge]))
  expect_equal(a$loglik, a$models$loglik[1L], tolerance = 1e-8)
  # A larger model never fits worse than one of its parts.
  for (i in seq_len(16L)) for (j in seq_len(16L)) {
    p <- a$models[i, ]
    q <- a$models[j, ]
    if (p$constant == q$constant && p$p <= q$p && p$q <= q$q) expect_gt(q$loglik, p$loglik - 1e-3)
  }
})

test_that("aw_forecast_check() replays the past", {
  a <- aw_arima(Nile, c(1, 0, 0))
  r <- aw_forecast_check(a, h = 2, first = 60)
  expect_identical(r$origins, 39L)
  for (i in c(60L, 77L, 98L)) {
    b <- aw_arima(Nile[seq_len(i)], c(1, 0, 0))
    p <- predict(b, 2)
    f <- r$forecasts[r$forecasts$from == i, ]
    expect_equal(f$model, as.numeric(p$pred), tolerance = 1e-4)
    expect_equal(f$upper, as.numeric(p$upper), tolerance = 1e-4)
    expect_equal(f$actual, as.numeric(Nile)[i + 1:2])
    expect_equal(f$last, rep(Nile[i], 2))
  }
  e <- with(r$forecasts, tapply(abs(model - actual) - abs(last - actual), from, mean))
  expect_equal(r[c("statistic", "p.value")], stats::setNames(arwad:::aw_dm_test(as.numeric(e), 2), c("statistic", "p.value")))
  # The sentence for each result.
  expect_match(r$verdict, "^The model forecasts better than repeating the last value: its errors are 13% smaller \\(p = 0\\.0[0-9]+\\)\\.$")
  say <- function(ratio, p) arwad:::aw_forecast_verdict(utils::modifyList(r, list(ratio = ratio, p.value = p)))
  expect_match(say(0.87, 0.2), "not shown that the model forecasts better than repeating the last value: its errors are 13% smaller, which chance can explain (p = 0.2)", fixed = TRUE)
  expect_match(say(1.1, 0.01), "The model does not forecast better than repeating the last value: its errors are 10% larger (p = 0.01)", fixed = TRUE)
  s <- aw_forecast_check(aw_arima(log(UKgas), c(0, 1, 1), c(0, 1, 1)))
  expect_identical(s$h, 4L)
  expect_equal(s$forecasts$season[1:3], as.numeric(log(UKgas))[s$forecasts$from[1:3] + s$forecasts$ahead[1:3] - 4])
  expect_output(print(s), "Mean absolute errors")
})

test_that("the comparison of forecasts allows for periods that they share", {
  dm <- arwad:::aw_dm_test
  set.seed(1)
  d <- stats::rnorm(30) + 0.5
  # Three waves (30^(1/3)) with a sine and a cosine each.
  w <- 2 * pi * outer(1:30, 1:3) / 30
  v <- sum(crossprod(cbind(cos(w), sin(w)), d)^2) / 3 / 30
  expect_equal(dm(d, 1)$t, mean(d) * sqrt(30) / sqrt(v), tolerance = 1e-10)
  expect_equal(dm(d, 1)$p, 2 * stats::pt(-abs(dm(d, 1)$t), 6), tolerance = 1e-10)
  # Against simulated differences that are means over h periods, also with fewer times
  # than periods.
  for (cs in list(c(2L, 9L), c(3L, 9L), c(12L, 61L), c(12L, 12L), c(52L, 8L))) {
    h <- cs[1L]
    k <- cs[2L]
    mean_h <- function(u) (rbind(0, apply(u, 2L, cumsum))[h + seq_len(k), ] - rbind(0, apply(u, 2L, cumsum))[seq_len(k), ]) / h
    x <- mean_h(matrix(stats::rnorm((k + h - 1L) * 4000L), ncol = 4000L))
    m <- floor(k^(1 / 3) + 1e-9)
    w <- 2 * pi * outer(seq_len(k), seq_len(m)) / k
    t <- abs(colSums(x)) / sqrt(colSums(crossprod(cbind(cos(w), sin(w)), x)^2) / m)
    q <- stats::quantile(t, 0.95, names = FALSE)
    one <- x[, which.min(abs(t - q))]
    expect_lt(abs(dm(one, h)$p - 0.05), 0.015)
    expect_equal(dm(-1000 * one, h)$p, dm(one, h)$p, tolerance = 1e-6)
  }
  # No difference on average.
  expect_identical(dm(rep(c(1, -1, 2, -2), 3), 1)$p, 1)
  expect_equal(dm(rep(c(1, -1, 2, -2), 3), 12)$p, 1, tolerance = 1e-6)
  # Eleven starts for twelve months: the check gives an answer, and does not claim much.
  y <- stats::window(AirPassengers, end = c(1952, 10))
  a <- aw_forecast_check(aw_arima(log(y), c(0, 1, 1), c(0, 1, 1)))
  expect_identical(a$origins, 11L)
  expect_true(is.finite(a$statistic) && a$p.value > 0 && a$p.value < 1)
})

test_that("print() shows the model, and what a reader should know", {
  a <- aw_arima(lh, c(1, 0, 0))
  expect_output(print(a), "ARIMA(1,0,0) of lh, 48 values", fixed = TRUE)
  expect_output(print(a), "log-likelihood -29.38", fixed = TRUE)
  expect_output(print(predict(a, 2)), "Forecasts of lh, ARIMA(1,0,0)", fixed = TRUE)
  expect_error(predict(a, 2, level = 95), "between 0 and 1")
  near <- aw_arima(log(UKgas), c(2, 0, 0), c(1, 0, 0))
  expect_output(print(near), "close to a unit root")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot(predict(a, 5)))
})

test_that("a series every ten years, or in weeks, has a whole period", {
  a <- aw_arima(log(uspop), c(1, 1, 0))
  expect_identical(a$order$s, 1L)
  expect_equal(stats::tsp(predict(a, 2)$pred), c(1980, 1990, 0.1))
  w <- stats::ts(as.numeric(lynx), start = 2020, frequency = 365.25 / 7)
  expect_identical(aw_arima(w, c(1, 0, 0))$order$s, 52L)
})

test_that("wrong arguments are explained", {
  expect_error(aw_arima(letters), "one numeric series")
  expect_error(aw_arima(c(1, Inf, 2), c(1, 0, 0)), "infinite values (at 2)", fixed = TRUE)
  expect_error(aw_arima(lh, c(1, 0)), "three whole numbers")
  expect_error(aw_arima(as.numeric(lh), c(1, 0, 0), c(1, 0, 0)), "time series")
  expect_error(aw_arima(lh, c(1, 0, 0), include.drift = TRUE), "exactly one difference")
  expect_error(aw_arima(lh, c(1, 0, 0), xreg = 1:10), "10 rows instead of 48")
  expect_error(aw_arima(lh, c(1, 0, 0), xreg = cbind(a = 1:48, b = 2 * (1:48))), "linearly dependent: leave out b")
  expect_error(aw_arima(lh, c(0, 1, 1), xreg = rep(2, 48)), "Nothing is left of")
  expect_error(aw_arima(lh[1:4], c(2, 0, 1)), "5 parameters, but only 4 values")
  expect_error(aw_arima(rep(3, 20), c(1, 0, 0)), "does not vary")
  a <- aw_arima(LakeHuron, c(1, 0, 0), xreg = seq_along(LakeHuron))
  expect_error(predict(a, 3), "`newxreg`")
  expect_error(aw_forecast_check(aw_arima(lh[1:20], c(1, 0, 0)), h = 5), "too short for this check")
  # Missing values can leave too few forecasts to compare; a year before needs a whole year.
  y <- c(as.numeric(lh)[1:30], rep(NA, 8), 1, 2, 3)
  expect_error(aw_forecast_check(aw_arima(y, c(1, 0, 0)), h = 2, first = 30), "it needs 8 periods .* there is 1")
  expect_error(aw_forecast_check(aw_arima(ts(rep(1:8, 5) + sin(1:40), frequency = 12), c(1, 0, 0)), h = 4, first = 8), "at least 12")
})
