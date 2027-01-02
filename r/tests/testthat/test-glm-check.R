# aw_glm_check(): law GLM-3 of spec/methods/glm in R. Everything is compared with calculations
# that do not use arwad: linear programming, complete counting, glm.fit().

# Small data sets in which finite estimates are often missing.
glm_sparse <- function() {
  n <- sample(4:30, 1)
  p <- sample(0:4, 1)
  most <- sample(6, 1)
  X <- cbind(rep(1, n), matrix(sample(-most:most, n * p, TRUE) / 2, n))
  if (p > 0 && runif(1) < 0.1) X <- cbind(X, X[, sample(ncol(X), 1)] * 2 + 1)
  binary <- runif(1) < 0.5
  w <- if (binary) sample(c(1, 1, 1, 2, 4), n, TRUE) else rep(1, n)
  e <- drop(X %*% rnorm(ncol(X)))
  e <- e - median(e)
  clear <- runif(n) < sample(c(0, 0.5, 0.8, 1), 1)
  y <- if (binary) ifelse(clear, e > 0, rbinom(n, w, 0.5) / w) else ifelse(clear & e <= 0, 0, rpois(n, 1))
  list(X = X, y = as.double(y), w = as.double(w), family = if (binary) binomial() else poisson())
}

# Where each coefficient can go, by linear programming: 0, Inf, -Inf, NaN for both; NA for a
# predictor that is a combination of those before it.
glm_where <- function(X, side) {
  q <- qr(X, tol = 1e-9)
  keep <- sort(q$pivot[seq_len(q$rank)])
  Z <- X[, keep, drop = FALSE]
  k <- length(keep)
  end <- side != 0
  A <- rbind(cbind(side * Z, -side * Z)[end, , drop = FALSE], cbind(Z, -Z)[!end, , drop = FALSE], diag(2 * k))
  dir <- c(rep(">=", sum(end)), rep("=", sum(!end)), rep("<=", 2 * k))
  most <- function(o) lpSolve::lp("max", o, A, dir, c(rep(0, length(side)), rep(1, 2 * k)))$objval > 1e-7
  out <- rep(NA_real_, ncol(X))
  out[keep] <- vapply(seq_len(k), function(j) {
    o <- numeric(2 * k)
    o[c(j, k + j)] <- c(1, -1)
    c(0, Inf, -Inf, NaN)[1L + most(o) + 2L * most(-o)]
  }, 0)
  out
}

test_that("GLM-3 the verdict, the direction of every coefficient and the proof are right on 400 random data sets", {
  skip_if_not_installed("lpSolve")
  set.seed(1)
  none <- 0L
  for (i in 1:400) {
    d <- glm_sparse()
    side <- if (d$family$family == "binomial") (d$y == 1) - (d$y == 0) else -(d$y == 0)
    k <- aw_glm_check(d$X, d$y, d$family, d$w, B = 0)
    e <- k$coefficients$estimate
    want <- glm_where(d$X, side)
    expect_identical(ifelse(is.finite(e), 0, e), want, label = paste("data set", i))
    expect_identical(k$finite, !any(is.nan(want) | is.infinite(want)))
    # The proof, with nothing but the data.
    if (k$finite) {
      m <- unname(k$proof$m)
      expect_true(all(m[side == 1] > 0) && all(m[side == -1] < 0))
      expect_lte(max(abs(colSums(d$X * m)) / pmax(apply(abs(d$X), 2, max), 1e-300)), 1e-9 * sum(abs(m)))
    } else {
      none <- none + 1L
      e <- drop(d$X %*% k$proof$d)
      zero <- 1e-9 * sum(apply(abs(d$X), 2, max) * abs(k$proof$d))
      expect_true(all(side * e >= -zero) && all(abs(e[side == 0]) <= zero))
      expect_identical(unname(k$told), which(abs(e) > zero))
    }
  }
  expect_gt(none, 80L)
})

test_that("both engines run as native code and give the numbers of GNU R", {
  skip_if_no_engines()
  set.seed(2)
  worst <- 0
  for (i in 1:60) {
    d <- glm_sparse()
    side <- as.double(if (d$family$family == "binomial") (d$y == 1) - (d$y == 0) else -(d$y == 0))
    expect_same_as_r(arwad:::aw_exists_kernel, arwad:::aw_exists_unit(), list(d$X, side), "aw_exists_kernel")
    Y <- cbind(d$y, rev(d$y), 1 - (d$y > 0))
    args <- list(d$X, Y, d$w, rnorm(length(d$y)) * c(1, 30)[1L + i %% 2], if (d$family$family == "binomial") 1L else 2L)
    want <- do.call(arwad:::aw_glm_least_kernel, args)
    got <- do.call(arwad:::aw_glm_least_unit(), args)
    expect_identical(is.na(got), is.na(want))
    at <- seq_len(ncol(Y)) # the linear predictor after them has no limit where nothing ends
    worst <- max(worst, abs(got - want)[at] / (abs(want[at]) + 1), na.rm = TRUE)
  }
  expect_lt(worst, 1e-9)
  expect_true(all(aw_stats(arwad:::aw_exists_unit())$native))
  expect_true(all(aw_stats(arwad:::aw_glm_least_unit())$native))
})

test_that("the smallest deviance is that of glm.fit(), also where no finite estimates exist", {
  set.seed(3)
  xlogx <- function(a) ifelse(a > 0, a * log(a), 0)
  for (i in 1:60) {
    d <- glm_sparse()
    off <- rnorm(length(d$y)) * (i %% 2)
    q <- qr(d$X, tol = 1e-11)
    Q <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
    f <- tryCatch(suppressWarnings(glm.fit(d$X, d$y, weights = d$w, offset = off, family = d$family, control = glm.control(1e-11, 60))), error = function(e) NULL)
    if (is.null(f)) next
    binary <- d$family$family == "binomial"
    own <- if (binary) -sum(d$w * (xlogx(d$y) + xlogx(1 - d$y))) else sum(d$w * (d$y - xlogx(d$y)))
    got <- arwad:::aw_glm_least_unit()(Q, matrix(d$y), d$w, as.double(off), if (binary) 1L else 2L)
    expect_lt(abs(2 * (got[1L] - own) - f$deviance), 1e-6)
  }
})

# The same by halving, for one coefficient b and the given part `off` of the linear predictor: the
# slope of a convex function only rises, so this finds the smallest value whatever the numbers are.
glm_halving <- function(x, y, w, off, binary) {
  mean_at <- function(e) if (binary) plogis(e) else exp(pmin(e, 600))
  slope <- function(b) sum(w * x * (mean_at(off + b * x) - y))
  lo <- -1
  hi <- 1
  while (slope(lo) > 0 && lo > -1e6) lo <- 2 * lo
  while (slope(hi) < 0 && hi < 1e6) hi <- 2 * hi
  for (i in 1:120) {
    mid <- (lo + hi) / 2
    if (slope(mid) > 0) hi <- mid else lo <- mid
  }
  glm_loss(off + (lo + hi) / 2 * x, y, w, binary)
}
glm_loss <- function(e, y, w, binary) sum(w * ((if (binary) pmax(e, 0) + log1p(exp(-abs(e))) else exp(pmin(e, 600))) - y * e))

test_that("GLM-10 the smallest deviance is right however extreme the value is that a coefficient is held at", {
  skip_if_no_engines()
  unit <- arwad:::aw_glm_least_unit()
  set.seed(4)
  for (i in 1:300) {
    n <- sample(4:30, 1)
    binary <- i %% 3 > 0
    size <- if (binary) c(0, 1, 10, 100, 1000)[1L + i %% 5] else c(0, 1, 10)[1L + i %% 2]
    w <- as.double(sample(c(1, 1, 2, 5), n, TRUE))
    x <- if (i %% 2) rep(1, n) else sample(c(-3, -1, 0, 1, 2), n, TRUE) + 0.5
    off <- size * (if (i %% 7 > 2) rnorm(n) else sample(0:1, n, TRUE))
    y <- if (binary) rbinom(n, w, runif(1)) / w else as.double(rpois(n, 2))
    got <- unit(matrix(x), matrix(y), w, off, if (binary) 1L else 2L)
    want <- glm_halving(x, y, w, off, binary)
    expect_lt(abs(got[1L] - want), 1e-7 * (1 + abs(want)), label = paste("problem", i))
    # The linear predictor that comes with it has this value, and differs from `off` by b * x.
    e <- got[-1L]
    expect_lt(abs(glm_loss(e, y, w, binary) - got[1L]), 1e-7 * (1 + abs(want)))
    expect_lt(max(abs(e - off - sum((e - off) * x) / sum(x^2) * x)), 1e-9 * (1 + max(abs(e))))
  }
})

test_that("GLM-10 a search that weights or values of very different sizes would end too early goes on", {
  skip_if_no_engines()
  least <- function(...) arwad:::aw_glm_least_unit()(...)[1L]
  # Found by a reviewer. The smallest values follow from the definition: in the first the means can
  # be 1 and 0, in the second the two cases can be told, in the third one case stands alone.
  X <- cbind(c(1, 1), c(-1, 1))
  expect_lt(abs(least(X, matrix(c(1, 0)), c(1, 1e25), c(0, 0), 2L) - 1), 1e-9)
  expect_lt(abs(least(cbind(1, c(1, 1 + 1e-7)), matrix(c(0, 1)), c(1, 1), c(0, 0), 1L)), 1e-9)
  want <- 1e10 - 0.1 * log(0.1) - 0.9 * log(0.9)
  expect_lt(abs(least(matrix(c(1, 0)), matrix(c(0.1, 0)), c(1, 1), c(0, 1e10), 1L) - want), 1e-5)
  # Where numbers of this kind leave no answer there is none, and not a wrong one: the smallest is
  # about 2 exp(-10), and without any step the value would be log(2).
  v <- least(matrix(c(1, 1)), matrix(c(0, 1)), c(1e26, 1), c(-80, 0), 1L)
  expect_true(is.na(v) || v < 1e-4)
  # The search for a limit ends where numbers have no finer steps, and where no count can be drawn.
  limit <- function(X, y, offset, family, B, j = 2L) arwad:::aw_glm_limit(X, y, rep(1, length(y)), offset, family, j, -Inf, 0.95, B)
  expect_equal(limit(cbind(1, 0:1), c(1, 0), c(0, -1e13), binomial(), 0L)[["limit"]], 1e13, tolerance = 1e-10)
  expect_identical(unname(limit(cbind(c(1, -1, 0), c(0, 0, 1)), c(1, 1, 0), c(710, 710, 0), poisson(), 99L)), c(NA_real_, NA_real_))
  expect_false(anyNA(limit(cbind(1, collapse = 0:1), c(1, 0), c(0, 0), binomial(), 0L)))
})

# Two bounds for the smallest value, from nothing but the data. Above: the predictor is off + X b,
# with X in its own units, so that a zero is a zero, and the value of that can be reached. Below:
# for all means m with the same totals as the outcomes no b leads to less than the sum `low`,
# because log(1 + exp(e)) is the largest m e - m log(m) - (1 - m) log(1 - m) of all m, and exp(e)
# the largest m e + m - m log(m). Cases without a value below 0 may be left out: those not in `k`.
glm_bounds <- function(X, y, w, off, binary, e, k) {
  xlogx <- function(a) ifelse(a > 0, a * log(a), 0)
  b <- qr.coef(qr(X, tol = 1e-11), e - off)
  at <- off + drop(X %*% b)
  Z <- X[k, , drop = FALSE]
  m <- if (binary) plogis(at[k]) else exp(at[k])
  v <- if (binary) m * (1 - m) else m
  s <- eigen(crossprod(Z, w[k] * v * Z), symmetric = TRUE)
  use <- s$values > 1e-14 * max(s$values)
  U <- s$vectors[, use, drop = FALSE]
  m <- m + v * drop(Z %*% U %*% (crossprod(U, colSums(w[k] * Z * (y[k] - m))) / s$values[use]))
  ok <- all(m >= 0 & (!binary | m <= 1)) && max(abs(colSums(w[k] * Z * (y[k] - m)))) < 1e-10 * sum(w)
  low <- sum(w[k] * ((m - y[k]) * off[k] - xlogx(m) + (if (binary) -xlogx(1 - m) else m)))
  c(below = if (ok) low else NA, above = glm_loss(at, y, w, binary))
}

test_that("GLM-10 the smallest deviance lies between two bounds that follow from the data", {
  skip_if_no_engines()
  unit <- arwad:::aw_glm_least_unit()
  set.seed(7)
  none <- 0L
  for (i in 1:600) {
    d <- glm_sparse()
    binary <- d$family$family == "binomial"
    size <- c(0, 1, 5, if (binary) c(20, 100))
    size <- size[1L + i %% length(size)]
    # One coefficient held at a value, or a given part for each case.
    j <- sample(ncol(d$X), 1)
    off <- if (i %% 2) size * rnorm(1) * d$X[, j] else size * rnorm(length(d$y))
    X <- if (i %% 2) d$X[, -j, drop = FALSE] else d$X
    q <- qr(X, tol = 1e-11)
    if (q$rank == 0L || q$rank < ncol(X)) next
    got <- unit(qr.Q(q) * sqrt(nrow(X)), matrix(d$y), d$w, off, if (binary) 1L else 2L)
    a <- arwad:::aw_exists(X, if (binary) (d$y == 1) - (d$y == 0) else -as.double(d$y == 0))
    k <- which(!isFALSE(a$finite) | a$cases == 0)
    if (!length(k)) {
      expect_lt(got[1L], 1e-9, label = paste("problem", i)) # all cases are told
      next
    }
    to <- glm_bounds(X, d$y, d$w, off, binary, got[-1L], k)
    expect_lt(abs(got[1L] - to[["above"]]), 1e-9 * (1 + abs(got[1L])), label = paste("problem", i))
    if (is.na(to[["below"]])) none <- none + 1L else expect_lt(got[1L] - to[["below"]], 1e-9 * (1 + abs(got[1L])), label = paste("problem", i))
  }
  expect_lt(none, 20L)
})

# Two groups of n cases with yes or no: all outcomes, and their probabilities if the log odds
# differ by b and the share in the first group is estimated from the data (a, k).
glm_two_groups <- function(a, k, n, b) {
  part <- function(x, e) x * plogis(e, log.p = TRUE) + (n - x) * plogis(-e, log.p = TRUE)
  own <- function(x) ifelse(x %in% c(0, n), 0, x * log(x / n) + (n - x) * log(1 - x / n))
  best <- function(x, z) if (x + z == 0 || x + z == 2 * n) list(objective = 0) else optimize(function(i) part(x, i) + part(z, i + b), c(-40, 40), maximum = TRUE, tol = 1e-12)
  g <- expand.grid(x = 0:n, z = 0:n)
  ratio <- mapply(function(x, z) 2 * (own(x) + own(z) - best(x, z)$objective), g$x, g$z)
  i <- best(a, k)$maximum
  sum((dbinom(g$x, n, plogis(i)) * dbinom(g$z, n, plogis(i + b)))[ratio >= ratio[g$x == a & g$z == k] - 1e-6])
}

test_that("GLM-10 p and the limit are those of a complete count of all outcomes", {
  d <- data.frame(event = rep(c(1, 0), c(5, 19)), new = rep(0:1, each = 12))
  set.seed(1)
  before <- .Random.seed
  k <- aw_glm_check(glm(event ~ new, family = binomial, data = d))
  expect_identical(.Random.seed, before) # nothing was drawn
  cf <- k$coefficients["new", ]
  expect_identical(cf$estimate, -Inf)
  expect_equal(cf$p, glm_two_groups(5, 0, 12, 0), tolerance = 1e-6)
  expect_gt(glm_two_groups(5, 0, 12, cf$limit - 0.01), 0.05)
  expect_lt(glm_two_groups(5, 0, 12, cf$limit + 0.01), 0.05)
  expect_identical(k$told, setNames(13:24, 13:24))
  # The same data as two shares, with the groups exchanged: the mirror image.
  m <- aw_glm_check(cbind(a = 1, old = c(1, 0)), c(5, 0) / 12, weights = c(12, 12))
  expect_identical(m$coefficients$estimate, c(-Inf, Inf))
  expect_equal(m$coefficients["old", "limit"], -cf$limit, tolerance = 0.01)
  expect_equal(m$coefficients["old", "p"], cf$p, tolerance = 1e-6)
  # Without data sets to compare with: the chi-squared distribution.
  z <- aw_glm_check(glm(event ~ new, family = binomial, data = d), B = 0)$coefficients["new", ]
  lr <- anova(glm(event ~ 1, binomial, d), glm(event ~ new, binomial, d), test = "Chisq")
  expect_equal(z$p, lr[["Pr(>Chi)"]][2L], tolerance = 1e-5)
  at <- glm.fit(cbind(rep(1, 24)), d$event, offset = z$limit * d$new, family = binomial())$deviance - glm(event ~ new, binomial, d)$deviance
  expect_equal(at, qchisq(0.95, 1), tolerance = 1e-3)
})

test_that("GLM-10 groups with their totals have the p and the limit of the same cases one by one", {
  # 49 * (1 / 49) is not exactly 1, and 6,257 of the 80,200 shares out of up to 400 are like that.
  expect_false(49 * (1 / 49) == 1)
  for (s in list(c(1, 49, 50), c(15, 22, 20), c(13, 23, 9), c(7, 25, 300))) {
    n <- s[2:3]
    k <- aw_glm_check(cbind(1, 0:1), c(s[1L] / s[2L], 0), weights = n, B = 199)
    expect_identical(k$coefficients$estimate[2L], -Inf)
    y <- rep(c(1, 0), c(s[1L], sum(n) - s[1L]))
    one <- aw_glm_check(cbind(1, rep(0:1, n)), y, B = 199)
    expect_equal(k$coefficients[2L, c("limit", "p")], one$coefficients[2L, c("limit", "p")], tolerance = 1e-9, label = paste(s, collapse = " "))
    expect_false(anyNA(k$coefficients[2L, c("limit", "p")]))
  }
})

test_that("GLM-10 zero lies in the interval exactly if its p-value is above 1 - level", {
  agree <- function(k, level, label) {
    cf <- k$coefficients[is.infinite(k$coefficients$estimate), ]
    expect_identical(ifelse(cf$estimate > 0, cf$limit <= 0, cf$limit >= 0), cf$p > round(1 - level, 10), label = label)
  }
  # 8 of 8 against 5 of 8: just above zero the mirrored outcome, 5 of 8 against 8 of 8, no longer
  # counts as equally unusual, and p jumps from 0.07 to 0.03. So the interval ends at zero itself.
  cf <- aw_glm_check(cbind(1, 0:1), c(8, 5) / 8, weights = c(8, 8))$coefficients[2L, ]
  expect_equal(cf$p, glm_two_groups(8, 5, 8, 0), tolerance = 1e-6)
  expect_gt(cf$p, 0.05)
  expect_identical(cf$limit, 0)
  expect_lt(glm_two_groups(8, 5, 8, 0.001), 0.05)
  for (a in 0:8) for (b in 0:8) if (xor(a %in% c(0, 8), b %in% c(0, 8))) {
    agree(aw_glm_check(cbind(1, 0:1), c(a, b) / 8, weights = c(8, 8)), 0.95, paste(a, "against", b))
  }
  # Also where data sets are drawn, and for other levels.
  set.seed(8)
  for (i in 1:40) {
    d <- glm_sparse()
    level <- sample(c(0.8, 0.9, 0.95), 1)
    agree(aw_glm_check(d$X, d$y, d$family, d$w, level = level, B = 99), level, paste("data set", i))
  }
})

test_that("GLM-10 for counts p agrees with the sum over all totals", {
  y <- c(2, 5, 3, 4, 0, 0, 0, 0)
  g <- rep(0:1, each = 4)
  set.seed(5)
  k <- aw_glm_check(cbind(one = 1, g = g), y, family = poisson(), B = 20000)
  # Only the totals of the two groups matter.
  s <- expand.grid(a = 0:80, b = 0:80)
  xl <- function(a, m) ifelse(a > 0, a * log(a / m), 0)
  lr <- 2 * (xl(s$a, (s$a + s$b) / 2) + xl(s$b, (s$a + s$b) / 2))
  p <- sum((dpois(s$a, 7) * dpois(s$b, 7))[lr >= 2 * 14 * log(2) - 1e-9])
  expect_lt(abs(k$coefficients["g", "p"] - p), 4 * sqrt(p / 20000))
  expect_identical(k$coefficients["g", "estimate"], -Inf)
  # The same random numbers give the same answer, and the next ones are new.
  set.seed(6)
  a <- aw_glm_check(cbind(1, g), y, family = poisson(), B = 199)
  after <- runif(1)
  set.seed(6)
  b <- aw_glm_check(cbind(1, g), y, family = poisson(), B = 199)
  expect_identical(a, b)
  expect_identical(runif(1), after)
  set.seed(6)
  expect_false(runif(1) == after)
})

test_that("models fitted by glm() are read completely", {
  d <- mtcars
  d$type <- factor(ifelse(d$am == 1, "manual", "automatic"))
  f <- glm(type ~ wt, binomial, d, subset = hp < 300)
  k <- aw_glm_check(f)
  expect_true(k$finite)
  expect_identical(k$n, 31L)
  expect_identical(names(k$proof$m), rownames(d)[d$hp < 300])
  expect_lt(k$distance, 1e-5)
  # Cases with the weight 0 say nothing: without them this group has no event.
  z <- data.frame(y = c(1, 0, 1, 0, 0, 0, 1), g = c(0, 0, 0, 1, 1, 1, 1), w = c(1, 1, 1, 1, 1, 1, 0))
  k <- aw_glm_check(glm(y ~ g, binomial, z, weights = w))
  expect_identical(k$coefficients["g", "estimate"], -Inf)
  expect_identical(k$told, c("4" = 4L, "5" = 5L, "6" = 6L))
  # Successes and failures, and an offset.
  s <- data.frame(yes = c(3, 0), no = c(9, 12), g = 0:1, o = c(0.5, 0))
  k <- aw_glm_check(glm(cbind(yes, no) ~ g + offset(o), binomial, s))
  expect_identical(k$coefficients["g", "estimate"], -Inf)
  expect_gt(k$coefficients["g", "limit"], aw_glm_check(glm(cbind(yes, no) ~ g, binomial, s))$coefficients["g", "limit"])
  # The other links and the quasi families have the same verdict, but no p.
  for (l in c("probit", "cauchit", "cloglog")) {
    k <- suppressWarnings(aw_glm_check(glm(cbind(yes, no) ~ g, binomial(l), s)))
    expect_identical(k$coefficients["g", "estimate"], -Inf, label = l)
    expect_true(is.na(k$coefficients["g", "p"]))
    expect_match(k$verdict, "calculated only for binomial models with the logit link and for Poisson models with the log link")
  }
  # Weights that are no numbers of cases: the verdict, and why there is no limit.
  k <- suppressWarnings(aw_glm_check(glm(c(1, 0, 1, 0, 0, 0) ~ rep(0:1, each = 3), binomial, weights = c(1.5, 1, 1, 1, 1, 1))))
  expect_identical(k$coefficients$estimate[2L], -Inf)
  expect_true(is.na(k$coefficients$limit[2L]) && is.na(k$coefficients$p[2L]))
  expect_match(k$verdict, "no limit and no p-value, because with these weights the numbers of cases or events are not whole")
  expect_no_match(aw_glm_check(glm(cbind(yes, no) ~ g, binomial, s))$verdict, "limit")
  expect_false(aw_glm_check(suppressWarnings(glm(c(1, 4, 0, 0) ~ c(0, 0, 1, 1), quasipoisson)))$finite)
  # Families that are not covered.
  k <- aw_glm_check(glm(mpg ~ wt, Gamma, mtcars))
  expect_identical(k$finite, NA)
  expect_match(k$verdict, "is not checked for the family Gamma with the link inverse")
  expect_lt(k$distance, 1e-3)
})

test_that("GLM-1 and GLM-9 the distance from the maximum and redundant predictors are reported", {
  f <- suppressWarnings(glm(vs ~ wt + hp, binomial, mtcars, control = glm.control(maxit = 3)))
  k <- aw_glm_check(f)
  expect_true(k$finite)
  full <- glm(vs ~ wt + hp, binomial, mtcars, control = glm.control(1e-14, 100))
  se <- sqrt(diag(vcov(full)))
  expect_gt(k$distance, 0.5 * max(abs(coef(f) - coef(full)) / se))
  expect_match(k$verdict, "stopped too early")
  # One coefficient moved by a tenth of its standard error.
  y <- c(3, 5, 2, 8, 6, 4)
  X <- matrix(1, 6, 1)
  b <- log(mean(y))
  expect_equal(arwad:::aw_glm_distance(X, y, rep(1, 6), b + 1e-3 / sqrt(sum(y)), numeric(6), poisson()), 1e-3, tolerance = 1e-3)
  expect_lt(arwad:::aw_glm_distance(X, y, rep(1, 6), mean(y), numeric(6), gaussian()), 1e-12)
  d <- transform(mtcars, both = wt + 2 * hp, none = 0)
  k <- aw_glm_check(glm(vs ~ wt + hp + both + none, binomial, d))
  expect_true(k$finite)
  expect_identical(k$redundant, list(both = c("wt", "hp"), none = character()))
  expect_identical(is.na(k$coefficients$estimate), c(FALSE, FALSE, FALSE, TRUE, TRUE))
  expect_match(k$verdict, "both is a combination of wt and hp and has no coefficient of its own. none is zero for all cases")
})

test_that("the answer is printed in words", {
  d <- data.frame(event = rep(c(1, 0), c(5, 19)), new = rep(0:1, each = 12))
  out <- capture.output(print(aw_glm_check(glm(event ~ new, family = binomial, data = d))))
  expect_match(out[1L], "binomial model, logit link: 24 cases, 2 coefficients")
  text <- paste(out, collapse = " ")
  expect_match(text, "No finite estimate exists for new. The predictors tell the outcome of 12 of 24 cases with certainty")
  expect_match(text, "new +-Inf below -0.78[0-9]* 0.011 +-19.23")
  expect_match(text, "Cases told with certainty: 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24.", fixed = TRUE)
  long <- capture.output(print(aw_glm_check(cbind(1, rep(0:1, each = 20)), rep(c(1, 0), c(5, 35)))))
  expect_match(paste(long, collapse = " "), "Cases told with certainty: 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, and 10 more.", fixed = TRUE)
  expect_output(print(aw_glm_check(glm(vs ~ wt, binomial, mtcars))), "Finite estimates exist; the proof is in the result")
  expect_error(aw_glm_check(mtcars), "must be a model fitted by glm\\(\\)")
  expect_error(aw_glm_check(cbind(1, mtcars$wt)), "outcome 'y' is needed")
  expect_error(aw_glm_check(glm(vs ~ wt, binomial, mtcars, y = FALSE)), "y = TRUE")
  expect_error(aw_glm_check(glm(vs ~ wt, binomial, mtcars), level = 95), "between 0 and 1")
  expect_error(aw_glm_check(glm(vs ~ wt, binomial, mtcars), B = -1), "number of simulated data sets")
  # No p-value is below 1 / (B + 1).
  expect_error(aw_glm_check(glm(vs ~ wt, binomial, mtcars), B = 18), "'B' must be at least 19, or 0")
  expect_error(aw_glm_check(glm(vs ~ wt, binomial, mtcars), level = 0.9995), "'B' must be at least 1999, or 0")
  few <- data.frame(y = rep(c(1, 0), c(9, 31)), g = rep(0:1, each = 20), x = (1:40)^0.5)
  set.seed(1)
  few <- aw_glm_check(glm(y ~ g + x, binomial, few), level = 0.9, B = 9)$coefficients["g", ]
  expect_identical(few$p, 0.1)
  expect_lt(few$limit, 0)
})

# The reference cases of the specification: spec/ is in the repository, not in the package.
glm_cases <- Sys.getenv("ARWAD_SPEC", testthat::test_path("..", "..", "..", "spec"))
glm_cases <- file.path(glm_cases, "methods", "glm", "cases")

test_that("GLM-1, GLM-2 and GLM-3 hold for the reference cases of the specification", {
  skip_if_not(dir.exists(glm_cases), "the specification is not part of the package")
  cases <- utils::read.csv(file.path(glm_cases, "cases.csv"))
  number <- function(x) if (is.character(x)) vapply(strsplit(x, "/"), function(a) if (length(a) == 2L) as.numeric(a[1L]) / as.numeric(a[2L]) else as.numeric(a), 0) else as.numeric(x)
  expect_gt(nrow(cases), 5L)
  for (i in seq_len(nrow(cases))) {
    name <- cases$case[i]
    d <- utils::read.csv(file.path(glm_cases, paste0(name, ".csv")))
    X <- as.matrix(d[-(1:2)])
    family <- get(cases$family[i], envir = asNamespace("stats"))()
    y <- number(d$y)
    k <- aw_glm_check(X, y, family, number(d$w))
    result <- file.path(glm_cases, paste0(name, ".result.csv"))
    expect_identical(k$finite, file.exists(result), label = name)
    if (!file.exists(result)) next
    want <- utils::read.csv(result)
    value <- setNames(want$estimate, want$quantity)
    fit <- aw_glm_fit(X, y, family = family, weights = number(d$w))
    expect_lt(abs(fit$deviance - value[["deviance"]]) / (value[["deviance"]] + 1), 1e-9, label = paste(name, "deviance"))
    b <- value[colnames(X)]
    mu <- family$linkinv(drop(X %*% b))
    info <- crossprod(X * sqrt(number(d$w) * family$variance(mu)))
    if (cases$family[i] == "gaussian") info <- info / (value[["deviance"]] / (nrow(X) - ncol(X)))
    delta <- fit$coefficients - b
    expect_lt(sqrt(drop(delta %*% info %*% delta)), 1e-5, label = paste(name, "coefficients"))
  }
})
