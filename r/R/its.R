# Interrupted time series with valid tests in short series (ADR-0021).

# ---- Interrupted time series: the calculations ---------------------------------

# The model: a line up to the change; from then on another level and slope. `time`
# is 0 at the first value after the change, where the two lines are compared.
aw_its_design <- function(n, at, slope, harmonics, x, Z) {
  # The exact period, 52.18 for weeks.
  s <- if (stats::is.ts(x)) stats::frequency(x) else 1
  t <- seq_len(n) - at
  X <- cbind(intercept = 1, time = t, level = as.numeric(t >= 0))
  if (slope) X <- cbind(X, slope = pmax(t, 0))
  for (j in seq_len(harmonics)) {
    X <- cbind(X, cos(2 * pi * j * t / s), if (2 * j < s) sin(2 * pi * j * t / s))
    colnames(X)[colnames(X) == ""] <- paste0(c("cos", "sin"), j)[seq_len(sum(colnames(X) == ""))]
  }
  cbind(X, Z)
}

# The effects as weights of the coefficients, for m values after the change.
aw_its_effects <- function(names, m) {
  A <- matrix(0, length(names), 4L, dimnames = list(names, c("level", "slope", "average", "last")))
  A["level", ] <- c(1, 0, 1, 1)
  if (!"slope" %in% names) return(A[, "level", drop = FALSE])
  A["slope", ] <- c(0, 1, (m - 1) / 2, m - 1)
  A
}

# Series, design and effects in the form of the kernel: an orthonormal basis of the
# design after the marks of missing values.
aw_its_data <- function(y, X, A) {
  miss <- which(is.na(y))
  y[miss] <- 0
  q <- qr(X)
  if (q$rank < ncol(X) || qr(X[setdiff(seq_along(y), miss), , drop = FALSE])$rank < ncol(X)) return(NULL)
  Q <- qr.Q(q)
  g <- as.numeric(crossprod(Q, y))
  M <- matrix(0, length(y), length(miss))
  M[cbind(miss, seq_along(miss))] <- 1
  m <- length(miss)
  list(w = as.numeric(y - Q %*% g), X = cbind(M, Q), m = m, k = m + ncol(Q), n = length(y), g = c(numeric(m), g), R = qr.R(q),
       A = rbind(matrix(0, m, ncol(A)), backsolve(qr.R(q), A, transpose = TRUE)))
}

# Restricted maximum likelihood for the columns of W.
aw_its_fit <- function(W, dat, ord, start, tries = 1L, maxit = 60L, tol = 1e-7) {
  N <- ncol(W)
  one <- rep(1L, N)
  aw_arima_unit()(as.numeric(W), dat$X, 1L + dat$n * (seq_len(N) - 1L), rep(dat$n, N), one, as.integer(dat$k), as.integer(ord), unname(start),
                  matrix(0, 0L, ncol(start)), tries, maxit, tol)
}

# Estimates and standard errors of the effects for each row of the kernel's result,
# and the F statistic of the first two together.
aw_its_stats <- function(r, A, d, shift = 0) {
  k <- nrow(A)
  U <- r[, 5L + d + k + seq_len(k^2), drop = FALSE]
  L <- lapply(seq_len(ncol(A)), function(i) {
    y <- matrix(0, nrow(r), k)
    for (j in seq_len(k)) {
      v <- rep(A[j, i], nrow(r))
      for (l in seq_len(j - 1L)) v <- v - U[, (j - 1L) * k + l] * y[, l]
      y[, j] <- v / U[, (j - 1L) * k + j]
    }
    y
  })
  g <- r[, 5L + d + seq_len(k), drop = FALSE]
  est <- sweep(g %*% A, 2L, shift, "+")
  se <- vapply(L, function(y) sqrt(r[, 2L] * rowSums(y^2)), numeric(nrow(r)))
  se <- matrix(se, nrow(r), dimnames = list(NULL, colnames(A)))
  joint <- NULL
  if (ncol(A) > 1L) {
    c12 <- r[, 2L] * rowSums(L[[1L]] * L[[2L]])
    joint <- (est[, 1L]^2 * se[, 2L]^2 - 2 * est[, 1L] * est[, 2L] * c12 + est[, 2L]^2 * se[, 1L]^2) / (se[, 1L]^2 * se[, 2L]^2 - c12^2) / 2
  }
  list(estimate = est, se = se, joint = joint)
}

# The error model with variance one: its autoregressive and moving-average
# coefficients multiplied out, and the standard deviation of its innovations.
aw_its_process <- function(eta, ord) {
  if (!length(eta)) return(list(ar = numeric(), ma = numeric(), sigma = 1))
  cf <- as.numeric(aw_arima_coef(eta, ord))
  at <- split(cf, factor(rep(1:4, ord[1:4]), 1:4))
  mul <- function(a, A) {
    z <- numeric(length(a) + ord[5L] * length(A))
    z[seq_along(a)] <- a
    for (i in seq_along(A)) {
      j <- ord[5L] * i + 0:length(a)
      z[j] <- z[j] + A[i] * c(1, a)
    }
    z
  }
  ar <- -mul(-at[[1L]], -at[[3L]])
  ma <- mul(at[[2L]], at[[4L]])
  p <- length(ar)
  q <- length(ma)
  r <- if (p) stats::ARMAacf(ar, if (q) ma else 0, p)[-1L] else numeric()
  past <- if (q) sum(ma * stats::ARMAtoMA(ar, ma, q)) else 0
  list(ar = ar, ma = ma, sigma = sqrt((1 - sum(ar * r)) / (1 + past)))
}

# Series of the error model with variance one (one per column) from standard normal
# numbers.
aw_its_errors <- function(E, eta, ord) {
  n <- nrow(E)
  if (!length(eta)) return(E)
  z <- aw_its_process(eta, ord)
  ar <- z$ar
  p <- length(ar)
  # A start from the stationary distribution, then the recursion; with moving
  # averages, the whole covariance matrix.
  m <- if (length(z$ma)) n else min(p, n)
  r <- stats::ARMAacf(if (p) ar else 0, if (length(z$ma)) z$ma else 0, m)
  Y <- crossprod(chol(stats::toeplitz(as.numeric(r)[seq_len(m)])), E[seq_len(m), , drop = FALSE])
  if (m == n) return(Y)
  # One value after the other, for all series at once.
  Z <- matrix(0, ncol(E), n)
  Z[, seq_len(m)] <- t(Y)
  for (i in (m + 1L):n) {
    v <- z$sigma * E[i, ]
    for (j in which(ar != 0)) v <- v + ar[j] * Z[, i - j]
    Z[, i] <- v
  }
  t(Z)
}

aw_its_start <- function(eta) {
  d <- length(eta)
  if (d == 0L) return(matrix(0, 1L, 0L))
  rbind(pmin(pmax(eta, -4), 4), 0, diag(0.7, d), diag(-0.7, d), diag(1.5, d))
}

# The estimates, and how the t statistics vary when nothing changed: series from the
# estimated error model, each estimated again.
aw_its_boot <- function(dat, ord, B) {
  d <- sum(ord[1:4])
  fit <- aw_arima_climb(dat, ord, dat$k)$best
  if (!is.finite(fit[1L]) || sqrt(fit[2L]) < 1e-12 * max(abs(dat$g))) stop("The model fits the series perfectly: there is nothing to test.", call. = FALSE)
  eta <- fit[1L, 5L + seq_len(d)]
  now <- aw_its_stats(fit, dat$A, d, as.numeric(crossprod(dat$A, dat$g)))
  out <- list(fit = fit, eta = eta, estimate = now$estimate[1L, ], se = now$se[1L, ], joint = now$joint)
  if (B == 0L) return(out)
  out$draws <- aw_its_draws(dat, ord, eta, B)
  t0 <- abs(out$estimate / out$se)
  out$p.value <- vapply(seq_along(t0), function(i) aw_its_p(out$draws$t[, i], t0[i]), 0)
  if (!is.null(now$joint)) out$p.joint <- aw_its_p(out$draws$joint, now$joint)
  out
}

aw_its_p <- function(draws, value) (1 + sum(draws >= value * (1 - 1e-10))) / (length(draws) + 1)

# The value that a statistic has to exceed for such a p-value below 1 - level; so an
# interval excludes zero exactly when the p-value is smaller.
aw_its_limit <- function(draws, level) {
  B <- length(draws)
  i <- B + 2L - ceiling(aw_its_alpha(level) * (B + 1) - 1e-9)
  if (i > B) Inf else sort(draws)[i]
}

aw_its_alpha <- function(level) round(1 - level, 12)

aw_its_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) stop("`level` must be one number between 0 and 1, for example 0.95.", call. = FALSE)
}

# Too few simulated series give no limits at this level.
aw_its_enough <- function(B, level) {
  aw_its_level(level)
  least <- floor(1 / aw_its_alpha(level) + 1e-9)
  if (B < least) stop("`B` = ", B, " simulated series are too few for the level ", level, ": take at least ", least, ", better ten times as many.", call. = FALSE)
}

aw_its_draws <- function(dat, ord, eta, B) {
  d <- length(eta)
  start <- aw_its_start(eta)
  sizes <- aw_its_parts(B, dat$n)
  parts <- lapply(sizes, function(b) {
    W <- aw_its_errors(matrix(stats::rnorm(dat$n * b), dat$n), eta, ord)
    r <- aw_its_fit(W, dat, ord, start)
    aw_its_stats(r[is.finite(r[, 1L]), , drop = FALSE], dat$A, d)
  })
  out <- lapply(c(estimate = "estimate", se = "se"), function(i) do.call(rbind, lapply(parts, `[[`, i)))
  c(out, list(t = abs(out$estimate / out$se), joint = unlist(lapply(parts, `[[`, "joint"))))
}

# The size of effect j that the analysis finds in about three of four series: an
# effect d is found when |estimate + d| exceeds the critical value times the standard
# error, which is counted in the simulated series.
aw_its_detectable <- function(ord, main, j, crit) {
  z <- main$draws
  need <- crit * z$se[, j]
  unit <- sqrt(main$fit[1L, 2L]) / aw_its_process(main$eta, ord)$sigma
  unit * stats::quantile(c(need - z$estimate[, j], need + z$estimate[, j]), 0.8, names = FALSE)
}

# B draws of n values in parts of at most two million numbers.
aw_its_parts <- function(B, n) {
  size <- max(1L, 2000000L %/% n)
  c(rep(size, B %/% size), if (B %% size) B %% size)
}

# Is the course before the change a line, as the comparison assumes? The largest F
# statistic of a change of level and slope at (up to 12) times before it (Andrews,
# 1993). The errors are estimated anew at each time: with the errors of the line, a
# bend passes for autocorrelation, and the larger it is, the less the test sees of it.
# The simulated series are lines with the errors of the best time, corrected for the
# bias of that estimate.
aw_its_stable <- function(y, X, ord, B) {
  n <- length(y)
  edge <- max(4L, ceiling(0.15 * n))
  if (n < 2L * edge + 2L) return(NULL)
  times <- unique(as.integer(round(seq(edge + 1L, n - edge + 1L, length.out = 12L))))
  X <- X[, apply(X, 2L, function(v) any(v != 0)), drop = FALSE]
  q <- qr(X)
  X <- X[, q$pivot[seq_len(q$rank)], drop = FALSE]
  d <- sum(ord[1:4])
  if (sum(!is.na(y)) - ncol(X) - 2L < d + 3L) return(NULL)
  null <- aw_its_data(y, X, matrix(0, ncol(X), 1L))
  t <- seq_len(n)
  one <- lapply(times, function(at) {
    aw_its_data(y, cbind(X, level = as.numeric(t >= at), slope = pmax(t - at, 0)), rbind(matrix(0, ncol(X), 2L), diag(2)))
  })
  times <- times[!vapply(one, is.null, NA)]
  one <- one[!vapply(one, is.null, NA)]
  D <- length(one)
  if (is.null(null) || D < 3L) return(NULL)
  k <- one[[1L]]$k
  XX <- do.call(rbind, lapply(one, `[[`, "X"))
  # For each column of W the largest statistic, its time and the errors there.
  sup <- function(W, eta) {
    N <- ncol(W)
    r <- aw_arima_unit()(as.numeric(W), XX, rep(1L + n * (seq_len(N) - 1L), D), rep(n, N * D), rep(1L + n * (seq_len(D) - 1L), each = N), k, as.integer(ord),
                         aw_its_start(eta), matrix(0, 0L, d), 1L, 40L, 1e-5)
    stat <- matrix(vapply(seq_len(D), function(j) aw_its_stats(r[N * (j - 1L) + seq_len(N), , drop = FALSE], one[[j]]$A, d)$joint, numeric(N)), N)
    stat[!is.finite(stat)] <- 0
    best <- max.col(stat, "first")
    list(stat = stat[cbind(seq_len(N), best)], best = best, eta = r[N * (best - 1L) + seq_len(N), 5L + seq_len(d), drop = FALSE])
  }
  draw <- function(eta, B) {
    parts <- lapply(aw_its_parts(B, D * max(n, k^2)), function(b) sup(aw_its_errors(matrix(stats::rnorm(n * b), n), eta, ord), eta))
    list(stat = unlist(lapply(parts, `[[`, "stat")), eta = do.call(rbind, lapply(parts, `[[`, "eta")))
  }
  now <- sup(matrix(null$w), numeric(d))
  eta <- pmin(pmax(now$eta[1L, ], -3), 3)
  if (d) eta <- pmin(pmax(2 * eta - apply(draw(eta, 199L)$eta, 2L, stats::median), -3), 3)
  list(p.value = aw_its_p(draw(eta, B)$stat, now$stat), at = times[now$best])
}

# Effect j without each single value: a mark takes the value out. The p-values come
# from the draws for the whole series.
aw_its_without <- function(y, X, A, ord, main, j) {
  d <- sum(ord[1:4])
  start <- aw_its_start(main$eta)
  out <- data.frame(estimate = rep(NA_real_, length(y)), p.value = NA_real_, p.joint = NA_real_)
  for (i in which(!is.na(y))) {
    z <- y
    z[i] <- NA
    dat <- aw_its_data(z, X, A)
    if (is.null(dat)) next
    r <- aw_its_fit(matrix(dat$w), dat, ord, start)
    if (!is.finite(r[1L])) next
    s <- aw_its_stats(r, dat$A, d, as.numeric(crossprod(dat$A, dat$g)))
    out$estimate[i] <- s$estimate[1L, j]
    out$p.value[i] <- aw_its_p(main$draws$t[, j], abs(s$estimate[1L, j] / s$se[1L, j]))
    if (!is.null(s$joint)) out$p.joint[i] <- aw_its_p(main$draws$joint, s$joint)
  }
  out
}

# ---- aw_its() ---------------------------------------------------------------------

#' Did the change have an effect? Interrupted time series
#'
#' Tests whether a series took another course after a change at a known time: a new
#' law, a price increase, a new treatment, a campaign. The model is the usual one of
#' interrupted time series (segmented regression): a line before the change, and
#' from then on another level and another slope. The effect is the difference
#' between the values after the change and the earlier line drawn further.
#'
#' **Why not least squares?** Values that follow each other are alike, and a test
#' that ignores this finds effects that do not exist: with 48 values and an
#' autocorrelation of 0.8, least squares reports a change of level in almost half of
#' all series without any change. The usual remedies, Newey-West standard errors or
#' [stats::arima()], find too many as well in short series. `aw_its()` estimates the
#' autocorrelation by restricted maximum likelihood and takes the p-values and
#' confidence limits from `B` simulated series without a change, each estimated in
#' the same way (a parametric bootstrap of the t statistic). The
#' [design record](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0021-interrupted-time-series.md)
#' shows how often each test is wrong.
#'
#' **The conclusion.** `verdict` puts it in words. It looks at the average effect
#' first. If that is not significant, a change of level and slope together still
#' counts when its p-value is five times smaller than usual (below 0.01 for `level =
#' 0.95`), so that the two tests together are wrong in about 5% of the series without
#' a change.
#'
#' **Does it hold?** With `checks`, the analysis is repeated with every other model of
#' the autocorrelation that fits about as well (an AICc at most 4 above the best), and
#' without each single value. The verdict says whether the conclusion holds, whether
#' only the evidence is weaker while the estimate stays within the confidence
#' interval, or whether the conclusion depends on the choice. Three more questions
#' follow. Does the series itself place the change at this date? The answer is a 95%
#' confidence set of dates (after Hansen, 2000); a date outside it speaks for another
#' cause. Is the earlier course a line at all, since the comparison continues it
#' (after Andrews, 1993)? And is autocorrelation left in the residuals (Ljung and Box,
#' 1978)?
#'
#' No calculation can exclude that something else happened at the same time. The
#' best protection is a series that the change cannot have affected, such as another
#' region, in `xreg`.
#'
#' @param x A series with equal distances between the values, as a vector or a time
#'   series ([ts()]). Missing values are allowed; set the values of a transition
#'   period to `NA`.
#' @param start The first period after the change: its position in a vector, or its
#'   time in a time series, such as `c(2015, 4)` for April 2015 in monthly data.
#' @param xreg Further regressors, with one row for each value of `x`.
#' @param slope Allow another slope after the change. Without it, only the level
#'   changes, which needs fewer values.
#' @param log Analyse the logarithm of `x`; the effects are then changes in percent.
#' @param harmonics The number of sine and cosine pairs for the season of a time
#'   series; six describe any pattern of twelve months. By default six (or all that a
#'   shorter season has) when there are at least four seasons of values, otherwise
#'   two.
#' @param order,seasonal The orders of the error model, as in [aw_arima()], without
#'   differences.
#' @param B The number of simulated series; the checks use at most 999.
#' @param level The probability of the confidence intervals.
#' @param checks Repeat the analysis with other choices, and test the model.
#' @param main,xlab,ylab,... Arguments for [plot()].
#' @return A list of class `"aw_its"`: `effects` has the change of level, the change
#'   of slope per period, the average effect after the change and the effect at the
#'   last value, with confidence limits and p-values; `p.joint` is the p-value for
#'   any change, of level or slope; `detectable` is the size of an average effect
#'   that the analysis finds in about three of four cases; `checks` has the results
#'   with other error models (`aicc` is the distance from the best one; a model more
#'   than 4 away does not count and has no p-value), `without` the average effect
#'   without each value, `dates` the dates around the change, with
#'   twice the log-likelihood that each loses against the best (`supported` up to
#'   7.35), `stable` and `residuals` the tests of the model; `course` has the series,
#'   the fitted values and the expected values without the change; `coefficients` and
#'   `errors` are the estimated model; `verdict` is the conclusion in words, and
#'   `conclusion` has its parts: `change` (`"average"`, `"any"` or `"none"`), `holds`
#'   (`"yes"`, `"weaker"`, `"no"`) and `date` (`"same"`, `"other"`, `"unclear"`).
#' @references
#' Andrews, D. W. K. (1993). Tests for parameter instability and structural change
#' with unknown change point. *Econometrica*, 61(4), 821-856.
#'
#' Hansen, B. E. (2000). Sample splitting and threshold estimation. *Econometrica*,
#' 68(3), 575-603.
#'
#' Ljung, G. M., & Box, G. E. P. (1978). On a measure of lack of fit in time series
#' models. *Biometrika*, 65(2), 297-303.
#'
#' Lopez Bernal, J., Cummins, S., & Gasparrini, A. (2017). Interrupted time series
#' regression for the evaluation of public health interventions: A tutorial.
#' *International Journal of Epidemiology*, 46(1), 348-355.
#'
#' McKnight, S. D., McKean, J. W., & Huitema, B. E. (2000). A double bootstrap
#' method to analyze linear models with autoregressive error terms. *Psychological
#' Methods*, 5(1), 87-101.
#'
#' Turner, S. L., Forbes, A. B., Karahalios, A., Taljaard, M., & McKenzie, J. E.
#' (2021). Evaluation of statistical methods used in the analysis of interrupted
#' time series studies: A simulation study. *BMC Medical Research Methodology*, 21,
#' 181.
#'
#' Wagner, A. K., Soumerai, S. B., Zhang, F., & Ross-Degnan, D. (2002). Segmented
#' regression analysis of interrupted time series studies in medication use
#' research. *Journal of Clinical Pharmacy and Therapeutics*, 27(4), 299-309.
#' @seealso [aw_arima()]; [aw_panel()] and [aw_panel_wild()] for several units, some
#'   with the change and some without
#' @examples
#' # Drivers killed or seriously injured in Great Britain; seat belts became
#' # compulsory in February 1983.
#' set.seed(1)
#' belts <- aw_its(Seatbelts[, "drivers"], c(1983, 2), log = TRUE, B = 499, checks = FALSE)
#' belts
#' plot(belts)
#' @export
aw_its <- function(x, start, xreg = NULL, slope = TRUE, log = FALSE, harmonics = NULL, order = c(1L, 0L, 0L), seasonal = c(0L, 0L, 0L), B = 1999L,
                   level = 0.95, checks = TRUE) {
  call <- match.call()
  series <- deparse1(substitute(x))
  name <- deparse1(substitute(xreg))
  y <- aw_arima_series(x)
  n <- length(y)
  s <- aw_arima_period(x)
  at <- aw_its_when(x, start)
  if (isTRUE(log)) {
    if (any(y <= 0, na.rm = TRUE)) stop("The logarithm needs positive values; `x` has values of zero or less.", call. = FALSE)
    y <- log(y)
  }
  if (is.null(harmonics)) harmonics <- min(if (sum(!is.na(y)) >= 4L * s) 6L else 2L, s %/% 2L)
  if (!is.numeric(harmonics) || length(harmonics) != 1L || !harmonics %in% 0:(s %/% 2L)) {
    stop("`harmonics` must be a whole number from 0 to ", s %/% 2L, if (s < 2L) ", because `x` is no time series with a season", ".", call. = FALSE)
  }
  if (!is.numeric(B) || length(B) != 1L || is.na(B) || B < 99) stop("`B` must be a whole number of at least 99.", call. = FALSE)
  B <- as.integer(B)
  aw_its_enough(B, level)
  o <- aw_arima_order(order, seasonal, s)
  if (o$d + o$D > 0L) stop("The error model must have no differences: the line takes their place.", call. = FALSE)
  Z <- aw_arima_xreg(xreg, n, name)
  sides <- c(sum(!is.na(y[seq_len(at - 1L)])), sum(!is.na(y[at:n])))
  need <- if (slope) 3L else 2L
  if (sides[1L] < 3L || sides[2L] < need) {
    stop("There are ", sides[1L], " values before the change and ", sides[2L], " after it; the model needs at least 3 and ", need, ".", call. = FALSE)
  }
  X <- aw_its_design(n, at, slope, harmonics, x, Z)
  d <- sum(o$ord[1:4])
  if (sum(sides) < ncol(X) + d + 3L) {
    stop("The model has ", ncol(X) + d + 1L, " parameters for ", sum(sides), " values: leave out ", if (harmonics) "harmonics, " else "", "regressors or the change of slope.", call. = FALSE)
  }
  A <- aw_its_effects(colnames(X), n - at + 1L)
  dat <- aw_its_data(y, X, A)
  if (is.null(dat)) stop("The regressors are linearly dependent, or one of them does not vary.", call. = FALSE)
  main <- aw_its_boot(dat, o$ord, B)
  crit <- apply(main$draws$t, 2L, aw_its_limit, level)
  effects <- data.frame(estimate = main$estimate, se = main$se, lower = main$estimate - crit * main$se, upper = main$estimate + crit * main$se,
                        p.value = main$p.value, row.names = colnames(A))
  focus <- if (slope) "average" else "level"
  j <- match(focus, colnames(A))
  out <- list(effects = effects, p.joint = main$p.joint, detectable = aw_its_detectable(o$ord, main, j, crit[j]), focus = focus, slope = slope, log = isTRUE(log),
              level = level, B = B, call = call, series = series, x = x, start = at, n = sum(sides), order = o, harmonics = harmonics)
  # The estimated model, and the course with and without the change.
  k <- dat$k - dat$m
  coef <- backsolve(dat$R, main$fit[1L, 5L + d + dat$m + seq_len(k)] + dat$g[dat$m + seq_len(k)])
  V <- main$fit[1L, 2L] * chol2inv(matrix(main$fit[1L, 5L + d + dat$k + seq_len(dat$k^2)], dat$k))[dat$m + seq_len(k), dat$m + seq_len(k), drop = FALSE]
  Ri <- backsolve(dat$R, diag(k))
  V <- Ri %*% V %*% t(Ri)
  dimnames(V) <- list(colnames(X), colnames(X))
  out$coefficients <- data.frame(estimate = coef, se = sqrt(diag(V)), row.names = colnames(X))
  out$vcov <- V
  out$errors <- list(coef = stats::setNames(as.numeric(aw_arima_coef(main$eta, o$ord)), aw_arima_names(o$ord)), sigma2 = main$fit[1L, 2L])
  X0 <- X
  X0[, intersect(c("level", "slope"), colnames(X))] <- 0
  expected <- as.numeric(X0 %*% coef)
  se <- sqrt(rowSums((X0 %*% V) * X0))
  course <- cbind(observed = y, fitted = as.numeric(X %*% coef), expected = expected, lower = expected - crit[j] * se, upper = expected + crit[j] * se)
  after <- seq_len(n) >= at
  course[!after, c("expected", "lower", "upper")] <- NA
  if (out$log) course <- exp(course)
  out$course <- if (stats::is.ts(x)) stats::ts(course, start = stats::tsp(x)[1L], frequency = stats::frequency(x)) else course
  out$residuals <- aw_its_residuals(y - as.numeric(X %*% coef), main$eta, o)
  if (isTRUE(checks)) out <- aw_its_checks(out, y, X, A, Z, main, j)
  structure(aw_its_verdict(out), class = "aw_its")
}

# The position of the first period after the change.
aw_its_when <- function(x, start) {
  if (!is.numeric(start) || !length(start) %in% 1:2 || anyNA(start)) stop("`start` must be the first period after the change: a position, or a time such as c(2015, 4).", call. = FALSE)
  n <- NROW(x)
  f <- if (stats::is.ts(x)) stats::frequency(x) else 1
  first <- if (stats::is.ts(x)) stats::tsp(x)[1L] else 1
  at <- (if (length(start) == 2L) start[1L] + (start[2L] - 1) / f else start) * f - first * f + 1
  if (abs(at - round(at)) > 0.01) stop("`start` lies between two periods of the series.", call. = FALSE)
  at <- as.integer(round(at))
  if (at < 2L || at > n) stop("`start` must lie within the series, after its first value.", call. = FALSE)
  at
}

# The autocorrelation left in the standardised residuals (Ljung and Box, 1978).
aw_its_residuals <- function(e, eta, o) {
  cf <- as.numeric(aw_arima_coef(pmin(pmax(eta, -7), 7), o$ord))
  z <- stats::arima(e, c(o$p, 0L, o$q), list(order = c(o$P, 0L, o$Q), period = o$s), include.mean = FALSE, transform.pars = FALSE, fixed = cf, method = "ML")$residuals
  d <- length(eta)
  lag <- max(d + 2L, min(if (o$s > 1L) 2L * o$s else 10L, sum(!is.na(e)) %/% 5L))
  list(p.value = stats::Box.test(z, lag, "Ljung-Box", fitdf = d)$p.value, lag = lag)
}

# The analysis with other models of the errors, without each single value, and with the
# change at other dates.
aw_its_checks <- function(out, y, X, A, Z, main, j) {
  o <- out$order
  B <- min(out$B, 999L)
  dat <- aw_its_data(y, X, A)
  m <- dat$n - dat$k
  # From the restricted likelihood: the regressors are the same.
  aicc <- function(fit, k) m * fit[1L] + 2 * (k + 1) * m / (m - k - 2)
  estimate <- function(v, B) {
    if (m >= sum(v) + 3L) tryCatch(aw_its_boot(dat, as.integer(c(v, o$s)), B), error = function(e) NULL)
  }
  models <- list(c(0L, 0L), c(1L, 0L), c(2L, 0L), c(0L, 1L), c(1L, 1L))
  models <- lapply(models[!vapply(models, function(m) all(m == c(o$p, o$q)), NA)], c, o$P, o$Q)
  if (o$s > 1L && o$P + o$Q == 0L) models <- c(models, list(c(o$p, o$q, 1L, 0L)))
  fits <- lapply(models, estimate, 0L)
  models <- models[!vapply(fits, is.null, NA)]
  fits <- fits[!vapply(fits, is.null, NA)]
  own <- aicc(main$fit, sum(o$ord[1:4]))
  crit <- vapply(seq_along(fits), function(i) aicc(fits[[i]]$fit, sum(models[[i]])), 0)
  best <- min(own, crit)
  tab <- do.call(rbind, lapply(seq_along(fits), function(i) {
    v <- models[[i]]
    r <- fits[[i]]
    lim <- p <- p.joint <- NA_real_
    if (crit[i] - best <= 4) {
      r <- estimate(v, B)
      if (is.null(r)) return(NULL)
      lim <- aw_its_limit(r$draws$t[, j], out$level)
      p <- r$p.value[j]
      if (!is.null(r$p.joint)) p.joint <- r$p.joint
    } else {
      # It does not count. The random numbers go by, so that later results do not depend on it.
      stats::rnorm(dat$n * B)
    }
    data.frame(errors = do.call(aw_its_label, as.list(c(v, o$s))), aicc = crit[i] - best, estimate = r$estimate[[j]], lower = r$estimate[[j]] - lim * r$se[[j]],
               upper = r$estimate[[j]] + lim * r$se[[j]], p.value = p, p.joint = p.joint, order = I(list(v)))
  }))
  # A very short series has no room for another error model.
  if (is.null(tab)) tab <- data.frame(errors = character(), aicc = numeric(), estimate = numeric(), lower = numeric(), upper = numeric(), p.value = numeric(), p.joint = numeric(), order = I(list()))
  out$checks <- tab
  out$aicc <- own - best
  out$without <- aw_its_without(y, X, A, o$ord, main, j)
  out$dates <- aw_its_dates(y, Z, out)
  before <- seq_len(out$start - 1L)
  out$stable <- aw_its_stable(y[before], X[before, setdiff(colnames(X), c("level", "slope")), drop = FALSE], o$ord, min(B, 499L))
  out
}

# When did the series change? The likelihood with the change at each time up to a
# quarter of the series (at most 36 periods) before and after the date. Those whose
# doubled logarithm is at most 7.35 below the best are a 95% confidence set (Hansen,
# 2000).
aw_its_dates <- function(y, Z, out) {
  n <- length(y)
  has <- !is.na(y)
  before <- cumsum(has) - has
  after <- sum(has) - before
  here <- out$start
  wide <- min(n %/% 4L, 36L)
  at <- seq_len(n)
  at <- at[abs(at - here) <= wide & before >= min(4L, before[here]) & after >= min(4L, after[here])]
  one <- lapply(at, function(i) {
    X <- aw_its_design(n, i, out$slope, out$harmonics, out$x, Z)
    aw_its_data(y, X, matrix(0, ncol(X), 1L))
  })
  ok <- !vapply(one, is.null, NA)
  at <- at[ok]
  one <- one[ok]
  D <- length(one)
  if (D < 2L || !here %in% at) return(NULL)
  d <- sum(out$order$ord[1:4])
  first <- 1L + n * (seq_len(D) - 1L)
  start <- rbind(numeric(d), if (d) rep(0.5, d), if (d) rep(1.5, d))
  r <- aw_arima_unit()(unlist(lapply(one, `[[`, "w")), do.call(rbind, lapply(one, `[[`, "X")), first, rep(n, D), first, as.integer(one[[1L]]$m),
                       as.integer(out$order$ord), start, matrix(0, 0L, d), 2L, 60L, 1e-7)
  lost <- (n - one[[1L]]$m) * (r[, 1L] - min(r[, 1L]))
  data.frame(at = at, lost = lost, supported = lost <= 7.35)
}

# Periods in words: ranges of neighbours, the first few of them.
aw_its_ranges <- function(x, at, most = 3L) {
  g <- split(at, cumsum(c(1L, diff(at) != 1L)))
  aw_arima_list(vapply(g, function(v) paste(unique(c(aw_its_period(x, v[1L]), aw_its_period(x, v[length(v)]))), collapse = " to "), ""), most)
}

aw_its_label <- function(p, q, P = 0L, Q = 0L, s = 1L) {
  a <- if (p + q == 0L) "independent" else if (q == 0L) paste0("AR(", p, ")") else if (p == 0L) paste0("MA(", q, ")") else paste0("ARMA(", p, ",", q, ")")
  if (P + Q == 0L) return(a)
  paste0(if (p + q) a, "(", P, ",0,", Q, ")[", s, "]")
}

aw_its_period <- function(x, i) {
  if (!stats::is.ts(x)) return(paste("value", i))
  f <- stats::frequency(x)
  t <- stats::time(x)[i]
  year <- floor(t + 1e-6)
  part <- round((t - year) * f) + 1
  if (f == 12) paste(month.name[part], year) else if (f == 4) paste0(year, " Q", part) else format(t, digits = 7)
}

# Writes numbers of the row `e` with as many decimals as its interval deserves.
aw_its_format <- function(e, log) {
  d <- max(aw_arima_decimals((e$upper - e$lower) / 4 * if (log) 100 else 1, 2), log)
  function(v) {
    w <- formatC(if (log) 100 * (exp(v) - 1) else v, format = "f", digits = d)
    paste0(sub("^-(0[.]?0*)$", "\\1", w), if (log) "%")
  }
}

# Two digits, and a third one when two would say 0.05.
aw_its_pvalue <- function(p) if (p < 0.001) "p < 0.001" else paste("p =", format(signif(p, if (signif(p, 2) == 0.05) 3 else 2), scientific = FALSE))

# Which conclusion? There are three: an average effect; a change of level or slope whose
# average is uncertain; no effect. The second look, at level and slope together, needs a
# p-value five times smaller, so that the two tests together are wrong in about 5% of the
# series without a change.
aw_its_kind <- function(x) {
  alpha <- aw_its_alpha(x$level)
  if (x$effects[x$focus, "p.value"] < alpha) "average" else if (!is.null(x$p.joint) && x$p.joint < alpha / 5) "any" else "none"
}

# The conclusion in words, whether it depends on the choices, whether the date fits, and
# whether the model suits the series.
aw_its_verdict <- function(x) {
  e <- x$effects[x$focus, ]
  alpha <- aw_its_alpha(x$level)
  num <- aw_its_format(e, x$log)
  size <- function(e) paste0(sub("^-", "", aw_its_format(e, x$log)(e$estimate)), if (e$estimate > 0) " higher" else " lower")
  range <- function(e, first = "") paste0("(", first, paste(aw_its_format(e, x$log)(c(e$lower, e$upper)), collapse = " to "), ", ", aw_its_pvalue(e$p.value), ")")
  sure <- paste0(format(100 * x$level), "% confidence interval ")
  when <- aw_its_period(x$x, x$start)
  kind <- aw_its_kind(x)
  first <- switch(kind,
    average = paste0("The series changed: from ", when, " on, the values were", if (x$slope) " on average", " ", size(e),
                     " than if the earlier course had gone on ", range(e, sure), "."),
    any = {
      l <- x$effects["level", ]
      m <- length(x$x) - x$start + 1L
      paste0("The series changed at ", when, " (level and slope together: ", aw_its_pvalue(x$p.joint), ").",
             if (l$p.value < alpha) paste0(" At first the values were ", size(l), " than expected ", range(l, sure), "."),
             " The average effect of the whole time after it is uncertain: ", num(e$estimate), " ", range(e, if (l$p.value < alpha) "" else sure),
             if (m > x$start - 1L) paste0(", because the course of ", x$start - 1L, " periods is drawn on over ", m, " more"), ".")
    },
    none = paste0("No effect is shown: from ", when, " on, the values were", if (x$slope) " on average", " ", size(e),
                  " than if the earlier course had gone on, which chance can explain ", range(e, sure), ". ",
                  if (!is.null(x$p.joint) && x$p.joint < alpha) {
                    paste0("Level and slope together hint at a change (", aw_its_pvalue(x$p.joint), "); as a second test this counts from p < ", format(alpha / 5), " on. ")
                  },
                  "The analysis would often miss an effect ", if (x$log) paste0("between ", num(-x$detectable), " and +", num(x$detectable)) else paste("smaller than", num(x$detectable)), "."))
  x$conclusion <- c(change = kind)
  if (!is.null(x$checks)) {
    holds <- aw_its_holds(x, kind)
    dated <- if (kind != "none") aw_its_dated(x)
    x$conclusion <- c(change = kind, holds = names(holds), date = names(dated))
    first <- paste(c(first, holds, dated, aw_its_suits(x)), collapse = " ")
  }
  x$verdict <- first
  x
}

# Does the conclusion hold with the other error models that fit, and without each value?
# When only the p-value crosses the limit, while the estimate stays within the
# confidence interval, the evidence is weaker, but the conclusion is no other one.
aw_its_holds <- function(x, kind) {
  e <- x$effects[x$focus, ]
  alpha <- aw_its_alpha(x$level)
  k <- x$checks[x$checks$aicc <= 4, ]
  w <- x$without[!is.na(x$without$estimate), ]
  z <- rbind(k[c("estimate", "p.value", "p.joint")], w[c("estimate", "p.value", "p.joint")])
  if (!nrow(z)) return(NULL)
  what <- c(k$errors, vapply(as.integer(row.names(w)), function(i) aw_its_period(x$x, i), ""))
  # Which p-value decides, and which of the results lead to another conclusion?
  joint <- if (kind == "none") !is.na(z$p.joint) & 5 * z$p.joint < z$p.value else rep(kind == "any", nrow(z))
  p <- ifelse(joint, z$p.joint, z$p.value)
  bad <- switch(kind, none = p < ifelse(joint, alpha / 5, alpha), any = z$p.joint >= alpha / 5 & z$p.value >= alpha,
                average = z$p.value >= alpha | sign(z$estimate) != sign(e$estimate))
  far <- kind == "average" & (z$estimate < e$lower | z$estimate > e$upper)
  num <- aw_its_format(e, x$log)
  span <- paste("between", num(min(z$estimate)), "and", num(max(z$estimate)))
  # The results `i` with their numbers, the most different first.
  cases <- function(i, estimate) {
    one <- function(i, word) {
      if (!length(i)) return(NULL)
      i <- i[order(if (kind == "none") p[i] else -p[i])]
      paste(word, aw_arima_list(paste0(what[i], " (", if (estimate) paste0(num(z$estimate[i]), ", "), ifelse(joint[i] & kind == "none", "level and slope together: ", ""),
                                       vapply(p[i], aw_its_pvalue, ""), ")"), 3L))
    }
    paste(c(one(i[i <= nrow(k)], "with errors"), one(i[i > nrow(k)], "without")), collapse = ", and ")
  }
  if (!any(bad)) {
    return(c(yes = paste0("The conclusion is the same ", if (nrow(k)) paste0("with the ", if (nrow(k) > 1L) paste(nrow(k), "other error models that fit") else "other error model that fits", " about as well and "),
                          "without any single value", if (any(far)) paste(", but the size of the effect depends on the choices: it is", span), ".")))
  }
  if (kind == "none") return(c(weaker = paste0("But this is close to the limit: the change would count ", cases(which(bad), FALSE), ".")))
  if (any(far & bad)) return(c(no = paste0("But the conclusion depends on the choices: it is another one ", cases(which(far & bad), TRUE), ".")))
  c(weaker = paste0(if (kind == "average") paste0("With other choices the estimate stays ", span, ", but the evidence is not strong: chance can explain the change ")
                    else paste0("The evidence is not strong: as a second test this counts from p < ", format(alpha / 5), " on, but p is larger "),
                    cases(which(bad), FALSE), "."))
}

# Does the series itself place the change at this date?
aw_its_dated <- function(x) {
  d <- x$dates
  if (is.null(d)) return(NULL)
  yes <- d$at[d$supported]
  if (!x$start %in% yes) {
    return(c(other = paste0("But the series itself places the change at another time: ", aw_its_ranges(x$x, yes), if (length(yes) > 1L) " fit" else " fits", ", ",
                            aw_its_period(x$x, x$start), " does not. Something else may be the cause.")))
  }
  if (length(yes) > nrow(d) / 2) return(c(unclear = "When it changed cannot be told from the series itself."))
  c(same = paste0("The series itself places the change at ",
                  if (length(yes) == 1L) "the same time" else paste0(if (any(diff(yes) != 1L)) "one of these times: ", aw_its_ranges(x$x, yes)), "."))
}

# Does the model suit the series?
aw_its_suits <- function(x) {
  o <- x$order
  line <- if (!is.null(x$stable) && x$stable$p.value < 0.05) {
    paste0("The earlier course is not a line (", aw_its_pvalue(x$stable$p.value), "); it changes most around ", aw_its_period(x$x, x$stable$at),
           ". So its continuation is a doubtful yardstick: look for the reason, and put it into `xreg`.")
  }
  errors <- if (x$aicc > 4) {
    v <- x$checks$order[[which.min(x$checks$aicc)]]
    paste0("Errors ", x$checks$errors[which.min(x$checks$aicc)], " fit clearly better: use `order = c(", v[1L], ", 0, ", v[2L], ")`",
           if (v[3L] + v[4L] && o$P + o$Q == 0L) paste0(" with `seasonal = c(", v[3L], ", 0, ", v[4L], ")`"), ".")
  } else if (x$residuals$p.value < 0.05) {
    paste0("Autocorrelation is left in the residuals (", aw_its_pvalue(x$residuals$p.value), "): try a larger `order`",
           if (x$harmonics < o$s %/% 2L) " or more `harmonics`" else if (o$s > 1L && o$P == 0L) " or `seasonal = c(1, 0, 0)`", ".")
  }
  c(line, errors)
}

#' @rdname aw_its
#' @export
print.aw_its <- function(x, ...) {
  o <- x$order
  cat("Interrupted time series: ", x$series, ", ", x$n, " values, change at ", aw_its_period(x$x, x$start), "\n", sep = "")
  cat("Errors ", aw_its_label(o$p, o$q, o$P, o$Q, o$s),
      if (length(x$errors$coef)) paste0(" (", paste(names(x$errors$coef), format(round(x$errors$coef, 2), nsmall = 2, trim = TRUE), collapse = ", "), ")"),
      if (x$harmonics) paste0(", season by ", x$harmonics, if (x$harmonics > 1L) " harmonics" else " harmonic"), ", ", format(x$B, big.mark = ","), " simulated series\n\n", sep = "")
  e <- x$effects
  label <- c(level = "Level", slope = "Slope per period", average = "Average effect", last = "Effect at the last value")
  pv <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", format(signif(p, 2), scientific = FALSE, drop0trailing = TRUE)))
  lim <- paste0(format(100 * c(1 - x$level, 1 + x$level) / 2, trim = TRUE), "%")
  tab <- data.frame(t(vapply(seq_len(nrow(e)), function(i) aw_its_format(e[i, ], x$log)(c(e$estimate[i], e$lower[i], e$upper[i])), character(3))), pv(e$p.value))
  dimnames(tab) <- list(label[rownames(e)], c("Change", lim, "p"))
  print(tab, right = TRUE)
  if (!is.null(x$p.joint)) cat("\nAny change of level or slope: ", aw_its_pvalue(x$p.joint), "\n", sep = "")
  if (!is.null(x$checks)) {
    k <- x$checks
    show <- aw_its_format(e[x$focus, ], x$log)
    cat("\n")
    if (nrow(k)) {
      cat(if (x$slope) "Average effect" else "Change of level", " with other models of the errors\n", sep = "")
      tab <- data.frame(show(k$estimate), pv(k$p.value))
      if (x$slope) tab$any <- pv(k$p.joint)
      tab$fit <- paste0(formatC(k$aicc, format = "f", digits = 1), ifelse(k$aicc > 4, " *", "  "))
      dimnames(tab) <- list(k$errors, c("Change", "p", if (x$slope) "p, any change", "AICc above best"))
      print(tab, right = TRUE)
      if (any(k$aicc > 4)) cat("* fits worse and does not count for the conclusion\n")
    }
    r <- x$without[!is.na(x$without$estimate), ]
    span <- function(v) paste(unique(v), collapse = " to ")
    if (nrow(r)) {
      cat("Without one value: ", span(show(range(r$estimate))), ", p ", span(pv(range(r$p.value))),
          if (x$slope) paste0(", any change p ", span(pv(range(r$p.joint)))), "\n", sep = "")
    }
    if (!is.null(x$dates) && aw_its_kind(x) != "none") cat("\nWhen did it change? Supported by the series (95%): ", aw_its_ranges(x$x, x$dates$at[x$dates$supported]), sep = "")
    if (!is.null(x$stable)) cat("\nIs the earlier course a line? ", aw_its_pvalue(x$stable$p.value), " against another course", sep = "")
    cat("\nAutocorrelation left in the residuals: ", aw_its_pvalue(x$residuals$p.value), "\n", sep = "")
  }
  cat("\n", paste(strwrap(x$verdict, 90L), collapse = "\n"), "\n", sep = "")
  invisible(x)
}

#' @rdname aw_its
#' @export
plot.aw_its <- function(x, main = "", xlab = "", ylab = x$series, ...) {
  z <- x$course
  t <- if (stats::is.ts(z)) as.numeric(stats::time(z)) else seq_len(nrow(z))
  z <- unclass(z)
  after <- which(!is.na(z[, "expected"]))
  graphics::plot(range(t), range(z, na.rm = TRUE), type = "n", xlab = xlab, ylab = ylab, main = main, las = 1, bty = "l", ...)
  graphics::polygon(c(t[after], rev(t[after])), c(z[after, "lower"], rev(z[after, "upper"])), col = "grey88", border = NA)
  graphics::abline(v = mean(t[after[1L] - 1:0]), lty = 3)
  graphics::points(t, z[, "observed"], pch = 21, bg = "grey60", col = "grey30", cex = 0.7)
  graphics::lines(t[-after], z[-after, "fitted"], lwd = 2)
  graphics::lines(t[after], z[after, "fitted"], lwd = 2)
  graphics::lines(t[after], z[after, "expected"], lwd = 2, lty = 2)
  invisible(x)
}
