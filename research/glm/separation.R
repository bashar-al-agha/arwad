# Coefficients without a finite estimate: how often glm() says nothing, whether the answer of
# aw_glm_check() is right, and which p-values hold.
# Run from the repository root: Rscript research/glm/separation.R > research/glm/separation.log
library(arwad)
cat(R.version.string, "\n\n")
cores <- if (.Platform$OS.type == "windows") 1L else parallel::detectCores()
# mclapply() gives an error back as a result; here it ends the run.
each <- function(x, f) {
  r <- suppressWarnings(parallel::mclapply(x, f, mc.cores = cores))
  failed <- vapply(r, function(a) is.null(a) || inherits(a, "try-error"), TRUE)
  if (any(failed)) stop(sum(failed), " of ", length(r), " parts failed, the first with: ", r[[which(failed)[1L]]])
  r
}

# Linear programming: is there a direction along which no case loses and one gains, and where can
# each coefficient go?
programme <- function(X, side) {
  p <- ncol(X)
  end <- side != 0
  A <- rbind(cbind(side * X, -side * X)[end, , drop = FALSE], cbind(X, -X)[!end, , drop = FALSE], diag(2 * p))
  dir <- c(rep(">=", sum(end)), rep("=", sum(!end)), rep("<=", 2 * p))
  rhs <- c(rep(0, length(side)), rep(1, 2 * p))
  most <- function(o) lpSolve::lp("max", o, A, dir, rhs)$objval > 1e-7
  gain <- any(end) && most(colSums(cbind(side * X, -side * X)[end, , drop = FALSE]))
  where <- vapply(seq_len(p), function(j) {
    o <- numeric(2 * p)
    o[c(j, p + j)] <- c(1, -1)
    up <- gain && most(o)
    down <- gain && most(-o)
    if (up && down) "any value" else if (up) "Inf" else if (down) "-Inf" else "finite"
  }, "")
  list(gain = gain, where = where)
}

# 1. Small random data sets with yes or no as the outcome.
set.seed(20261229)
res <- list()
for (r in 1:4000) {
  n <- sample(6:40, 1)
  p <- sample(1:3, 1)
  X <- cbind(1, matrix(switch(sample(3, 1), sample(-20:20, n * p, TRUE) / 4, sample(0:1, n * p, TRUE), sample(-3:3, n * p, TRUE)), n))
  if (qr(X)$rank < ncol(X)) next
  y <- sample(0:1, n, TRUE)
  warned <- FALSE
  f <- withCallingHandlers(glm.fit(X, y, family = binomial()), warning = function(e) {
    warned <<- TRUE
    invokeRestart("muffleWarning")
  })
  a <- aw_glm_check(X, y, B = 0)
  b <- programme(X, 2 * y - 1)
  e <- a$coefficients$estimate
  e <- ifelse(is.nan(e), "any value", ifelse(is.infinite(e), as.character(e), "finite"))
  res[[length(res) + 1L]] <- data.frame(none = b$gain, warned, said = !a$finite, same = identical(e, b$where), largest = max(abs(f$coefficients)))
}
d <- do.call(rbind, res)
cat("1. ", nrow(d), " random data sets with 6 to 40 cases and 1 to 3 predictors\n", sep = "")
cat("   without finite estimates:", sum(d$none), " of these, glm() gives no warning:", sum(d$none & !d$warned), "\n")
cat("   largest coefficient that glm() reports for them without a warning:", paste(signif(range(d$largest[d$none & !d$warned]), 3), collapse = " to "), "\n")
cat("   aw_glm_check() and linear programming disagree:", sum(d$none != d$said), " about a coefficient:", sum(!d$same), "\n\n")

# 2. Two groups without a difference: how often does each p-value find one? All possible outcomes
# are counted, so there is no simulation error.
counted <- function(n) {
  g <- expand.grid(a = 0:n, b = 0:n)
  ll <- function(x, m) ifelse(x > 0, x * log(x / m), 0) + ifelse(x < m, (m - x) * log(1 - x / m), 0)
  LR <- 2 * (ll(g$a, n) + ll(g$b, n) - ll(g$a + g$b, 2 * n))
  x <- c(0, 1)
  g$usual <- pchisq(LR, 1, lower.tail = FALSE)
  g$fisher <- mapply(function(a, b) fisher.test(matrix(c(a, n - a, b, n - b), 2))$p.value, g$a, g$b)
  g$empty <- xor(g$a %in% c(0, n), g$b %in% c(0, n))
  k <- lapply(which(g$empty), function(i) aw_glm_check(cbind(1, x), c(g$a[i], g$b[i]) / n, weights = c(n, n))$coefficients)
  g$ours <- g$limit <- NA_real_
  g$ours[g$empty] <- vapply(k, function(x) x$p[is.infinite(x$estimate)][1L], 0)
  g$limit[g$empty] <- vapply(k, function(x) x$limit[2L], 0)
  g$up <- NA
  g$up[g$empty] <- vapply(k, function(x) x$estimate[2L] > 0, TRUE)
  # The p-value belongs to the difference only where that is the coefficient without an estimate.
  g$ours[g$empty] <- vapply(k, function(x) x$p[2L], 0)
  g
}
cat("2. Two groups of n cases without a difference, one of them without variation: how often is p < 0.05?\n")
cat("     n  share   such data    chi-squared   Fisher   aw_glm_check()\n")
sizes <- c(8, 12, 20, 40)
tables <- each(sizes, counted)
for (i in seq_along(sizes)) for (q in c(0.05, 0.1, 0.2)) {
  n <- sizes[i]
  g <- tables[[i]]
  w <- dbinom(g$a, n, q) * dbinom(g$b, n, q)
  rate <- function(p) 100 * sum(w[g$empty & p < 0.05], na.rm = TRUE)
  cat(sprintf("   %3d  %5.2f  %9.1f%%  %12.1f%%  %6.1f%%  %8.1f%%\n", n, q, 100 * sum(w[g$empty]), rate(g$usual), rate(g$fisher), rate(g$ours)))
}
cat("   the largest rate among the shares 0.005, 0.01, 0.015 ... 0.5:\n")
for (i in seq_along(sizes)) {
  n <- sizes[i]
  g <- tables[[i]]
  rates <- vapply(seq(0.005, 0.5, 0.005), function(q) {
    w <- dbinom(g$a, n, q) * dbinom(g$b, n, q)
    vapply(list(g$usual, g$fisher, g$ours), function(p) 100 * sum(w[g$empty & p < 0.05], na.rm = TRUE), 0)
  }, numeric(3L))
  cat(sprintf("   %3d                     %12.1f%%  %6.1f%%  %8.1f%%\n", n, max(rates[1L, ]), max(rates[2L, ]), max(rates[3L, ])))
}
# The true difference b is outside the interval of these outcomes:
outside <- function(g, b) ifelse(g$up, b < g$limit, b > g$limit)
chance <- function(g, n, q, b) dbinom(g$a, n, q) * dbinom(g$b, n, plogis(qlogis(q) + b))
cat("\n3. Two groups with a difference: how often is it outside the 95% interval, in data where one group has no variation?\n")
cat("     n  share in group 1   log odds ratio   such data    outside\n")
for (i in seq_along(sizes)) for (b in c(-1, -2, -3)) {
  n <- sizes[i]
  g <- tables[[i]][tables[[i]]$empty, ]
  w <- chance(g, n, 0.4, b)
  cat(sprintf("   %3d  %16.2f  %15.0f  %9.1f%%  %8.1f%%\n", n, 0.4, b, 100 * sum(w), 100 * sum(w[outside(g, b)])))
}
cat("   the largest rate among the shares 0.01, 0.02 ... 0.99 in group 1 and the log odds ratios -6, -5.95 ... 6 and close to 0,\n")
cat("   and the outcomes for which p and the interval contradict each other about a difference of 0:\n")
for (i in seq_along(sizes)) {
  n <- sizes[i]
  g <- tables[[i]][tables[[i]]$empty, ]
  rates <- vapply(c(-120:120 / 20, -0.001, 0.001), function(b) {
    o <- g[outside(g, b), ]
    max(vapply(1:99 / 100, function(q) 100 * sum(chance(o, n, q, b)), 0))
  }, 0)
  cat(sprintf("   %3d                                                       %8.1f%%   %d of %d\n", n, max(rates), sum(outside(g, 0) != (g$ours <= 0.05)), nrow(g)))
}

# 4. With a second predictor that matters: the difference between the groups is zero.
cat("\n4. Two groups of 12 and 20 cases and the age, without a difference between the groups: how often is p < 0.05?\n")
RNGkind("L'Ecuyer-CMRG")
for (n in c(12, 20)) {
  set.seed(n)
  one <- function(i) {
    group <- rep(0:1, each = n)
    age <- round(rnorm(2 * n, 50, 10))
    y <- as.double(runif(2 * n) < plogis(-2 + 0.05 * (age - 50)))
    k <- aw_glm_check(cbind(1, group, age), y)
    if (is.na(k$finite)) return(c(NA, NA, NA))
    e <- k$coefficients$estimate[2L]
    if (is.finite(e) || is.nan(e)) return(c(0, NA, NA))
    lr <- glm.fit(cbind(1, age), y, family = binomial())$deviance - glm.fit(cbind(1, group, age), y, family = binomial())$deviance
    c(1, k$coefficients$p[2L], pchisq(max(lr, 0), 1, lower.tail = FALSE))
  }
  r <- suppressWarnings(do.call(rbind, each(1:4000, one)))
  cat(sprintf("   n = %d per group: 4,000 data sets, %d in which the group has no finite coefficient, no proof in %d; p < 0.05 in %.1f%% (aw_glm_check) and %.1f%% (chi-squared) of all data sets\n",
              n, sum(r[, 1L], na.rm = TRUE), sum(is.na(r[, 1L])), 100 * mean(r[, 2L] < 0.05 & !is.na(r[, 2L])), 100 * mean(r[, 3L] < 0.05 & !is.na(r[, 3L]))))
}
