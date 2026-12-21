# SIMULATED. Simultaneous lower-bound stress test using Gaussian sufficient
# statistics. Quantize directed r DOWN by at most 0.001 before inversion.
library(arwad)
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1L] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(67114)
n <- 1200L
B <- 2000L
alpha <- 0.05
limit <- getFromNamespace("aw_mr_gaussian", "arwad")
cycle <- getFromNamespace("aw_lr_cycle", "arwad")
grid <- (-1000:999) / 1000
lo <- c(-1, vapply(grid[-1L], limit, numeric(1), n = n, alpha = alpha / 28))
stopifnot(all(diff(lo) > 0))

# Batch product over paths for independent replicates in the first dimension.
# Use two-step transitions on the smaller block instead of full paths.
multiply <- function(x, y) {
  nx <- dim(x)[2L]
  ny <- dim(y)[3L]
  ans <- array(-Inf, c(B, nx, ny))
  for (i in seq_len(nx)) for (k in seq_len(ny)) {
    for (j in seq_len(dim(x)[3L])) {
      ans[, i, k] <- pmax(ans[, i, k], x[, i, j] + y[, j, k])
    }
  }
  ans
}
batch <- function(bound, remove, d) {
  a <- setdiff(1:4, remove)
  b <- setdiff(5:8, remove)
  if (length(b) < length(a)) {
    swap <- b
    b <- a
    a <- swap
  }
  u <- pmin(bound[, a, a] + d, 1)
  v <- pmin(bound[, b, b] + d, 1)
  x <- bound[, a, b] - d
  conflict <- apply(u <= 0, 1, any) | apply(v <= 0, 1, any)
  u[u <= 0] <- v[v <= 0] <- 1
  x[x <= 0] <- 0
  direct <- apply(x, 1, max)
  direct[direct <= 0] <- -1
  f <- multiply(-log(u), log(x))
  g <- multiply(-log(v), log(aperm(x, c(1, 3, 2))))
  step <- multiply(f, g)
  path <- step
  best <- rep(-Inf, B)
  for (k in seq_along(a)) {
    if (k > 1L) path <- multiply(path, step)
    for (j in seq_along(a)) best <- pmax(best, path[, j, j] / (2 * k))
  }
  result <- ifelse(is.finite(best), max_zero(exp(best) - 1e-12), -1)
  bad <- conflict | best > 1e-10
  result[bad] <- direct[bad] <- Inf
  # Compare with the actual package solver for the first two draws of
  # every invalid set and condition, including contradictory candidates.
  for (i in 1:2) {
    keep <- setdiff(1:8, remove)
    small <- bound[i, keep, keep]
    dimnames(small) <- list(letters[keep], letters[keep])
    ref <- cycle(small, rep(1:2, each = 4L)[keep], d)$lower
    if (is.na(ref)) stopifnot(is.infinite(result[i])) else {
      stopifnot(abs(result[i] - ref) < 1e-10)
    }
  }
  list(value = result, direct = direct)
}
max_zero <- function(x) pmax(0, x)
cell <- function(phi, invalid, residual, d, label) {
  load <- c(0.65, 0.70, 0.74, 0.18, 0.64, 0.68, 0.73, 0.22)
  group <- rep(1:2, each = 4)
  if (invalid) {
    group[8] <- 1
    load[8] <- 0.90
  }
  sigma <- outer(load, load) * ifelse(outer(group, group, "=="), 1, phi) +
    residual * outer(sqrt(1 - load^2), sqrt(1 - load^2))
  diag(sigma) <- 1
  s <- stats::rWishart(B, n - 1L, sigma)
  bound <- array(1, c(B, 8L, 8L))
  for (i in 1:7) for (j in (i + 1L):8) {
    sign <- if (i <= 4L && j > 4L) 1 else -1
    r <- sign * s[i, j, ] / sqrt(s[i, i, ] * s[j, j, ])
    bounded <- sign * lo[findInterval(r, grid)]
    bound[, i, j] <- bound[, j, i] <- bounded
  }
  full <- batch(bound, integer(), d)
  union <- full
  for (k in 1:8) {
    one <- batch(bound, k, d)
    union$value <- pmin(union$value, one$value)
    union$direct <- pmin(union$direct, one$direct)
  }
  summary_row <- function(z, budget) {
    ok <- is.finite(z$value)
    count <- sum(ok & z$value > phi)
    ci <- stats::binom.test(count, B)$conf.int
    stopifnot(all(z$value[ok] + 1e-9 >= z$direct[ok]))
    data.frame(design = label, n = n, reps = B, phi = phi, invalid = as.integer(invalid),
               residual = residual, allowance = d, budget = budget,
               assumptions_cover_design = budget >= as.integer(invalid) && d >= residual,
               indeterminate = sum(!ok), above_truth = count, rate = count / B,
               lo95 = ci[1L], hi95 = ci[2L],
               clears_030 = mean(ok & z$value > 0.30),
               direct_clears_030 = mean(ok & z$direct > 0.30))
  }
  rbind(summary_row(full, 0L), summary_row(union, 1L))
}
results <- rbind(cell(0.30, FALSE, 0, 0, "clean_boundary"),
                 cell(0.30, TRUE, 0, 0, "one_invalid_boundary"),
                 cell(0.65, FALSE, 0, 0, "clean_signal"),
                 cell(0.65, TRUE, 0, 0, "one_invalid_signal"),
                 cell(0, FALSE, 0.30, 0, "residuals_ignored"),
                 cell(0, FALSE, 0.30, 0.30, "residuals_allowed"))
utils::write.csv(results, file.path(out, "SIMULATED_latent_calibration.csv"), row.names = FALSE)
print(results, row.names = FALSE, digits = 5)
