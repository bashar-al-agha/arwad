# How often do tests of an interrupted time series find a change that does not exist?
# aw_its() against the usual methods, with wrong error models, with a change late or early
# in the series, and with a real change of the size that aw_its() calls detectable (ADR-0021).
#
#   Rscript research/arima/its-level.R > research/arima/its-level.log    (about 45 minutes)
#
# Numbers after the file name run only these of its five parts.
library(arwad)
suppressPackageStartupMessages(library(sandwich))
parts <- suppressWarnings(as.integer(commandArgs(TRUE)))
parts <- if (all(is.na(parts))) 1:5 else parts[!is.na(parts)]
R <- 1000L
share <- function(p) sprintf("%5.1f", 100 * mean(p < 0.05))

# n values of an autoregression after 300 others.
ar <- function(n, a, e = rnorm(n + 300)) as.numeric(filter(e, a, "recursive"))[-(1:300)]

# The p-values for the change of level, the average effect and any change.
wald <- function(b, V, df, w) {
  t <- function(w) 2 * pt(-abs(sum(w * b) / sqrt(drop(w %*% V %*% w))), df)
  c(t(c(0, 0, 1, 0)), t(w), pf(drop(b[3:4] %*% solve(V[3:4, 3:4], b[3:4])) / 2, 2, df, lower.tail = FALSE))
}
ours <- function(y, at) {
  a <- aw_its(y, at, B = 199, checks = FALSE)
  list(p = c(a$effects["level", "p.value"], a$effects["average", "p.value"], a$p.joint), a = a)
}

if (1 %in% parts) {
cat("1. No change, errors AR(1), the supposed change in the middle: share of p < 0.05 in percent,", R, "series per line\n\n")
cat("                 aw_its()            least squares       Newey-West, lag 1   Newey-West, auto    arima()             REML, t test\n")
cat("  n  autocorr.   level  mean   any   level  mean   any   level  mean   any   level  mean   any   level  mean   any   level  mean   any\n")
set.seed(1)
for (n in c(24L, 48L, 100L)) for (rho in c(0, 0.4, 0.8)) {
  at <- n %/% 2L + 1L
  t <- seq_len(n) - at
  L <- as.numeric(t >= 0)
  S <- pmax(t, 0)
  w <- c(0, 0, 1, (n - at) / 2)
  p <- replicate(R, {
    y <- ar(n, rho)
    a <- ours(y, at)
    f <- lm(y ~ t + L + S)
    m <- arima(y, c(1, 0, 0), xreg = cbind(t, L, S))
    c(a$p, wald(coef(f), vcov(f), n - 4, w), wald(coef(f), NeweyWest(f, lag = 1, prewhite = FALSE, adjust = TRUE), n - 4, w),
      wald(coef(f), NeweyWest(f, prewhite = FALSE, adjust = TRUE), n - 4, w), wald(coef(m)[-1], vcov(m)[-1, -1], Inf, w),
      wald(a$a$coefficients$estimate, a$a$vcov, n - 4, w))
  })
  cat(sprintf("%3d  %9.1f  %s\n", n, rho, paste(apply(p, 1L, share), collapse = " ")))
}
}

if (2 %in% parts) {
set.seed(2)
cat("\n2. The same for aw_its(), 48 values, when the errors are not AR(1), as it assumes\n\n                                level  mean   any\n")
k <- 349L
errors <- list("AR(2), 0.5 and 0.3" = function() ar(48, c(0.5, 0.3)), "MA(1), 0.6" = function() { e <- rnorm(k); ar(48, 0, e[-1] + 0.6 * e[-k]) },
               "ARMA(1,1), 0.8 and -0.4" = function() { e <- rnorm(k); ar(48, 0.8, e[-1] - 0.4 * e[-k]) }, "random walk" = function() cumsum(rnorm(48)),
               "AR(1), t with 3 df" = function() ar(48, 0.4, rt(348, 3)), "AR(1), exponential" = function() ar(48, 0.4, rexp(348)),
               "AR(1), variance doubles" = function() ar(48, 0.4, rnorm(348) * rep(c(1, sqrt(2)), c(324, 24))))
for (name in names(errors)) cat(sprintf("%-29s %s\n", name, paste(apply(replicate(R, ours(errors[[name]](), 25L)$p), 1L, share), collapse = " ")))
}

if (3 %in% parts) {
set.seed(3)
cat("\n3. The same, 48 values, a change that is not in the middle\n\n  after value  autocorr.   level  mean   any\n")
for (at in c(13L, 37L)) for (rho in c(0.4, 0.8)) cat(sprintf("  %11d  %9.1f  %s\n", at - 1L, rho, paste(apply(replicate(R, ours(ar(48, rho), at)$p), 1L, share), collapse = " ")))
}

if (4 %in% parts) {
set.seed(4)
cat("\n4. A change of level of the size that aw_its() calls detectable (median of 200 series): how often is the average effect found?\n\n  n  autocorr.   size   found\n")
for (n in c(24L, 48L, 100L)) for (rho in c(0, 0.4, 0.8)) {
  at <- n %/% 2L + 1L
  size <- median(replicate(200, ours(ar(n, rho), at)$a$detectable))
  cat(sprintf("%3d  %9.1f  %5.2f   %s\n", n, rho, size, share(replicate(R, ours(ar(n, rho) + size * (seq_len(n) >= at), at)$p[2L]))))
}
}

if (5 %in% parts) {
set.seed(5)
cat("\n5. Is the earlier course a line? Share of p < 0.05 when it is one (600 series), and when it bends in the middle\n   by 4 and by 8 standard deviations of the innovations (300 series)\n\n")
cat("  values  autocorr.   line  bend 4  bend 8\n")
for (n in c(24L, 48L, 100L)) for (rho in c(0, 0.4, 0.8)) {
  X <- cbind(1, seq_len(n))
  p <- function(bend, R) replicate(R, arwad:::aw_its_stable(ar(n, rho) + bend * abs(seq_len(n) - n / 2) / (n / 2), X, c(1L, 0L, 0L, 0L, 1L), 199L)$p.value)
  cat(sprintf("  %6d  %9.1f  %s   %s   %s\n", n, rho, share(p(0, 600L)), share(p(4, 300L)), share(p(8, 300L))))
}
}
