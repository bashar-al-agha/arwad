# Model the values, or their changes? aw_arima_select() decides by the restricted likelihood
# (ADR-0020). This compares it with a test beforehand, the KPSS test with the lags of the
# help page's rule and with those of auto.arima(), on simulated series: how often each takes
# a difference, and how large the forecast errors 1 to 10 periods ahead are.
#
#   Rscript research/arima/differences.R > research/arima/differences.log    (about 10 minutes)
library(arwad)
R <- 600L
h <- 10L
set.seed(1)
orders <- as.matrix(expand.grid(p = 0:2, q = 0:2, P = 0L, Q = 0L))
orders <- orders[rowSums(orders) <= 3, ]
orders <- orders[order(rowSums(orders)), ]

# The KPSS statistic for a constant level with Bartlett weights (Kwiatkowski et al., 1992).
kpss <- function(y, lags) {
  e <- y - mean(y)
  n <- length(y)
  v <- sum(e^2) + 2 * sum(vapply(seq_len(lags), function(j) (1 - j / (lags + 1)) * sum(e[-seq_len(j)] * e[seq_len(n - j)]), 0))
  sum(cumsum(e)^2) / (n * v)
}

# The best small model with d differences by the smallest AICc, and its forecasts.
best <- function(y, d) {
  n <- length(y)
  o <- arwad:::aw_arima_order(c(0, d, 0), c(0, 0, 0), 1)
  set <- arwad:::aw_arima_setup(y, o, matrix(0, n, 0L), d == 0, FALSE)
  fits <- arwad:::aw_arima_grid(set$dat, orders, 1L, set$dat$k)
  k <- rowSums(orders) + 1
  det <- if (d == 0) log(n) else 0
  ic <- arwad:::aw_arima_ic(-0.5 * ((n - 1) * (log(2 * pi) + vapply(fits, `[`, 0, 1L) + 1) + det), k, n - 1)[, "aicc"]
  i <- which.min(ic)
  o$ord <- c(as.integer(orders[i, ]), 1L)
  eta <- matrix(fits[[i]][5L + seq_len(sum(orders[i, ]))], 1L)
  f <- arwad:::aw_arima_ahead(c(y, rep(NA, h)), matrix(1, n + h, ncol(set$Z)), o, eta, n, h, TRUE)
  list(aicc = min(ic), forecast = f$pred[1L, ])
}

arma <- function(ar = 0, ma = 0) function(m) {
  e <- rnorm(m + 401)
  as.numeric(filter(e[-1] + ma * e[-(m + 401)], ar, "recursive"))[-(1:400)]
}
process <- list("AR 0.5" = arma(0.5), "AR 0.8" = arma(0.8), "AR 0.9" = arma(0.9), "AR 0.95" = arma(0.95), "ARMA 0.9, -0.5" = arma(0.9, -0.5),
                "random walk" = function(m) cumsum(rnorm(m)), "sums of MA -0.4" = function(m) cumsum(arma(0, -0.4)(m)),
                "sums of MA -0.8" = function(m) cumsum(arma(0, -0.8)(m)), "sums of AR 0.5" = function(m) cumsum(arma(0.5)(m)))
cat("Share of series that get a difference in percent, and the mean absolute error of the forecasts 1 to", h, "ahead relative to\nalways taking the right number;", R,
    "series per line. KPSS a: lags 4(n/100)^(1/4); KPSS b: lags 3 sqrt(n)/13, as auto.arima()\n\n")
cat("  n  process           a difference          error\n                       KPSS a  KPSS b  likelihood   KPSS a  KPSS b  likelihood\n")
total <- NULL
for (n in c(40L, 100L, 200L)) for (name in names(process)) {
  z <- t(replicate(R, {
    x <- process[[name]](n + h)
    y <- x[seq_len(n)]
    b <- lapply(0:1, function(d) best(y, d))
    e <- vapply(b, function(f) mean(abs(f$forecast - x[n + seq_len(h)])), 0)
    c(kpss(y, trunc(4 * (n / 100)^0.25)) > 0.463, kpss(y, trunc(3 * sqrt(n) / 13)) > 0.463, b[[2L]]$aicc < b[[1L]]$aicc, e)
  }))
  right <- mean(z[, if (grepl("^sums|walk", name)) 5L else 4L])
  err <- vapply(1:3, function(i) mean(ifelse(z[, i] == 1, z[, 5L], z[, 4L])), 0) / right
  total <- rbind(total, err)
  cat(sprintf("%3d  %-16s %6.0f  %6.0f  %10.0f   %6.3f  %6.3f  %10.3f\n", n, name, 100 * mean(z[, 1L]), 100 * mean(z[, 2L]), 100 * mean(z[, 3L]), err[1L], err[2L], err[3L]))
}
cat(sprintf("\nmean over the lines %50.3f  %6.3f  %10.3f\n", mean(total[, 1L]), mean(total[, 2L]), mean(total[, 3L])))
