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
    args <- list(d$X, Y, d$w, rnorm(length(d$y)), if (d$family$family == "binomial") 1L else 2L)
    want <- do.call(arwad:::aw_glm_least_kernel, args)
    got <- do.call(arwad:::aw_glm_least_unit(), args)
    expect_identical(is.na(got), is.na(want))
    worst <- max(worst, abs(got - want) / (abs(want) + 1), na.rm = TRUE)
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
    expect_lt(abs(2 * (got - own) - f$deviance), 1e-6)
  }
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
  }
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
