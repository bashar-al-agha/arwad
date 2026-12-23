# How often does a test find that one of two equally good forecasts is better (5% level)?
#
# Forecasts for 1 to h periods, made at k times one after the other, share most of these
# periods, so that their errors are alike. Part 1 takes the differences of the errors as
# means over h independent periods with heavy tails (t distribution with 6 degrees of
# freedom); part 2 replays aw_forecast_check() on series of which the truth is known.
# Run from the repository root: Rscript research/arima/forecast-test.R
library(arwad)
new <- arwad:::aw_dm_test

# The usual form: autocovariances up to lag h - 1, Student's t with k - 1 degrees of
# freedom, and the correction of Harvey, Leybourne and Newbold (1997). A negative
# variance is replaced by one with Bartlett weights.
usual <- function(d, h) {
  k <- length(d)
  e <- d - mean(d)
  g <- vapply(0:(h - 1), function(j) if (j < k) sum(e[(j + 1):k] * e[seq_len(k - j)]) / k else 0, 0)
  v <- g[1] + 2 * sum(g[-1])
  if (!(v > 1e-8 * g[1])) v <- g[1] + 2 * sum((1 - seq_len(h - 1) / h) * g[-1])
  c2 <- (k + 1 - 2 * h + h * (h - 1) / k) / k
  if (c2 <= 0) return(1)
  2 * pt(-abs(mean(d) / sqrt(v / k) * sqrt(c2)), k - 1)
}

cat("1. Errors that share h periods; 4,000 simulated comparisons per line\n\n")
cat("    h     k   k / h   usual form   aw_forecast_check()\n")
set.seed(1)
for (h in c(1, 3, 4, 12, 52)) for (f in c(2, 3, 5, 10, 20)) {
  k <- max(8, round(f * h))
  if (k > 260 || (h == 1 && f < 10)) next
  p <- replicate(4000, {
    s <- c(0, cumsum(rt(k + h - 1, 6)))
    d <- (s[h + seq_len(k)] - s[seq_len(k)]) / h
    c(usual(d, h), new(d, h)$p)
  })
  cat(sprintf("%5d %5d %7.1f %10.1f%% %14.1f%%\n", h, k, k / h, 100 * mean(p[1, ] < 0.05), 100 * mean(p[2, ] < 0.05)))
}

cat("\n2. aw_forecast_check() on series without anything to gain; 400 series per line\n\n")
cat("  truth                       model             values   h   'better' usual / new   'worse' usual / new\n")
walk <- function(n) cumsum(rnorm(n))
noise <- function(n) rnorm(n)
for (cs in list(list("random walk", walk, c(1, 0, 0), 60, 3), list("random walk", walk, c(1, 0, 0), 120, 12), list("random walk", walk, c(0, 1, 1), 120, 12),
                list("random walk", walk, c(1, 1, 0), 200, 1))) {
  n <- cs[[4]]
  h <- cs[[5]]
  r <- replicate(400, {
    f <- aw_forecast_check(aw_arima(cs[[2]](n), cs[[3]]), h = h)
    z <- f$forecasts
    p <- usual(as.numeric(tapply(abs(z$model - z$actual) - abs(z$last - z$actual), z$from, mean)), h)
    c(f$ratio < 1 && p < 0.05, f$ratio < 1 && f$p.value < 0.05, f$ratio > 1 && p < 0.05, f$ratio > 1 && f$p.value < 0.05)
  })
  r <- 100 * rowMeans(r)
  cat(sprintf("  %-27s ARIMA(%s) %8d %5d %11.1f%% / %.1f%% %14.1f%% / %.1f%%\n", cs[[1]], paste(cs[[3]], collapse = ","), n, h, r[1], r[2], r[3], r[4]))
}
cat("\nAnd with something to gain: an autoregression with a coefficient of 0.5\n\n")
for (cs in list(c(60, 3), c(120, 12), c(200, 1))) {
  r <- replicate(400, {
    f <- aw_forecast_check(aw_arima(as.numeric(arima.sim(list(ar = 0.5), cs[1])), c(1, 0, 0)), h = cs[2])
    z <- f$forecasts
    p <- usual(as.numeric(tapply(abs(z$model - z$actual) - abs(z$last - z$actual), z$from, mean)), cs[2])
    c(f$ratio < 1 && p < 0.05, f$ratio < 1 && f$p.value < 0.05)
  })
  r <- 100 * rowMeans(r)
  cat(sprintf("  %-27s ARIMA(1,0,0) %8d %5d %11.1f%% / %.1f%%\n", "autoregression", cs[1], cs[2], r[1], r[2]))
}
