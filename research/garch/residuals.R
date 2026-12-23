# How often do the tests of the residuals in aw_garch() reject a model that is right?
#
# Both tests compare the first autocorrelations, of the standardised residuals and of
# their squares, with zero. The estimated parameters make these autocorrelations smaller
# than those of independent values, and with shocks that are not normal their covariances
# are other ones than the likelihood supposes. aw_garch() counts both (after Li and Mak,
# 1994). "Ljung-Box" is Box.test() on the same residuals, with one degree of freedom less
# for each ARMA term, the usual way; for the squares with 5 degrees of freedom.
#
# The last lines are models that are wrong: an autocorrelation of 0.1 that the model
# leaves out, and a variance that follows the shock of two days ago.
# Run from the repository root: Rscript research/garch/residuals.R > research/garch/residuals.log
suppressPackageStartupMessages(library(arwad))
if (!exists("aw_garch_left")) for (f in c("aw_garch_spec", "aw_garch_at", "aw_garch_paths", "aw_garch_model", "aw_garch_series", "aw_garch_left")) assign(f, getFromNamespace(f, "arwad"))
R <- as.integer(Sys.getenv("SERIES", "500"))
none <- function(n) matrix(0, n, 0)
spec <- function(model, mean = c(0, 0), inm = "no", dist = "normal", order = c(1, 1)) aw_garch_spec(model, order, mean, inm, dist)

# The title, the shocks, the model of the series with its parameters, the fitted model.
cases <- list(
  list("GARCH, normal shocks", "normal", spec("garch"), c(0.05, 0.02, 0.08, 0.90)),
  list("GARCH, normal likelihood, t shocks", "t5", spec("garch"), c(0.05, 0.02, 0.08, 0.90)),
  list("GARCH, normal likelihood, skewed shocks", "skewed", spec("garch"), c(0.05, 0.02, 0.08, 0.90)),
  list("GJR with an AR(1) mean, t", "t5", spec("gjr", c(1, 0), dist = "t"), c(0.05, 0.1, 0.02, 0.03, 0.10, 0.90, 5)),
  list("GJR with AR(1) and risk in the mean, t", "t5", spec("gjr", c(1, 0), "sd", "t"), c(0.05, 0.1, 0.10, 0.02, 0.03, 0.10, 0.90, 5)),
  list("EGARCH, t", "t5", spec("egarch", dist = "t"), c(0.05, 0, -0.08, 0.15, 0.97, 5)),
  list("GARCH with an ARMA(2,1) mean", "normal", spec("garch", c(2, 1)), c(0.05, 0.5, 0.2, -0.3, 0.02, 0.08, 0.90)),
  list("wrong: AR(1) term of 0.1 left out", "normal", spec("garch", c(1, 0)), c(0.05, 0.1, 0.02, 0.08, 0.90), spec("garch")),
  list("wrong: only the shock of two days ago counts", "normal", spec("garch", order = c(2, 1)), c(0.05, 0.05, 0, 0.30, 0.65), spec("garch")))

cat("Rejections at the 5% level in percent,", R, "series for each case\n\n")
cat(sprintf("%-47s%10s%14s%12s%14s%12s\n", "", "", "autocorrela-", "", "clusters of", ""))
cat(sprintf("%-47s%10s%14s%12s%14s%12s%10s\n", "", "values", "tion, ours", "Ljung-Box", "volat., ours", "Ljung-Box", "missing"))
for (i in seq_along(cases)) for (n in c(500L, 2000L)) {
  case <- cases[[i]]
  set.seed(1000L * i + n)
  k <- (n + 300L) * R
  Z <- matrix(switch(case[[2L]], normal = rnorm(k), t5 = rt(k, 5) / sqrt(5 / 3), skewed = (rchisq(k, 4) - 4) / sqrt(8)), ncol = R)
  true <- case[[3L]]
  theta <- case[[4L]]
  fit <- if (length(case) > 4L) case[[5L]] else true
  Y <- aw_garch_paths(theta, Z, none(n + 300L), none(n + 300L), true, aw_garch_at(true, 0L, 0L), 1)[-(1:300), ]
  P <- vapply(seq_len(R), function(j) {
    m <- aw_garch_model(Y[, j], none(n), none(n), fit, searches = 2L)
    r <- aw_garch_series(m$data, fit, m$free)
    terms <- sum(fit[4:5])
    z <- r[, 1L] / sqrt(r[, 2L])
    c(aw_garch_left(r, m$spread, m$t[m$at$nu], 5L + c(terms, 0L)),
      Box.test(z, 5L + terms, "Ljung-Box", terms)$p.value, Box.test(z^2, 5L, "Ljung-Box")$p.value)
  }, numeric(4L))
  share <- 100 * rowMeans(P < 0.05, na.rm = TRUE)
  cat(sprintf("%-47s%10d%14.1f%12.1f%14.1f%12.1f%10d\n", if (n == 500L) case[[1L]] else "", n, share[1L], share[3L], share[2L], share[4L], sum(is.na(P))))
}
