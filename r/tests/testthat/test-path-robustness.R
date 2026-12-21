test_that("two-sided cycles recover signed correlations with unequal loadings", {
  group <- rep(c("X", "M"), each = 3)
  a <- c(0.4, 0.5, 0.9, 0.6, 0.75, 0.8)
  for (rho in c(-0.85, -0.03, 0, 0.42, 0.83)) {
    p <- outer(a, a) * ifelse(outer(group, group, "=="), 1, rho)
    dimnames(p) <- list(letters[1:6], letters[1:6])
    diag(p) <- 1
    box <- arwad:::aw_path_pair(p, p, group)
    expect_true(box[1L] <= rho && box[2L] >= rho)
    expect_lt(diff(box), 3e-12)
    wide <- arwad:::aw_path_pair(p - 0.15, p + 0.15, group)
    expect_true(wide[1L] <= box[1L] && wide[2L] >= box[2L])
  }
})

test_that("correlation geometry rejects impossible triangles", {
  bad <- rbind(c(0.8, 0.9), c(-0.9, -0.8), c(0.8, 0.9))
  expect_null(arwad:::aw_path_psd(bad))
  narrowed <- arwad:::aw_path_psd(rbind(c(0.8, 0.9), c(0.8, 0.9), c(-1, 1)))
  expect_lt(abs(narrowed[3L, 1L] - 0.28), 2e-11)
})

test_that("path ranges include interior extrema and do not invent finite precision", {
  # For a in [0, .8], u=.4 and t=.5, the product peaks at a=.5.
  result <- arwad:::aw_path_effects(rbind(c(0, 0.8), c(0.5, 0.5), c(0.4, 0.4)))
  expect_lt(abs(result["indirect", "upper"] - 0.1), 1e-14)
  expect_lt(abs(result["direct", "lower"] - 0.4), 1e-14)
  singular <- arwad:::aw_path_effects(rbind(c(-1, 0.5), c(0, 0.5), c(-0.6, 0.1)))
  expect_identical(unname(singular["direct", ]), c(-Inf, Inf))
  expect_identical(unname(singular["total", ]), c(0, 0.5))
})

test_that("one invalid set is shared by all paths, even after permuting blocks", {
  set.seed(207)
  x <- rnorm(650)
  m <- -0.5 * x + sqrt(0.75) * rnorm(650)
  y <- 0.7 * m + sqrt(0.51) * rnorm(650)
  items <- function(z) replicate(3, z + rnorm(650, sd = 0.35))
  d <- as.data.frame(cbind(items(x), items(m), items(y)))
  b <- list(X = names(d)[1:3], M = names(d)[4:6], Y = names(d)[7:9])
  seed <- get(".Random.seed", envir = globalenv())
  fit <- aw_path_robustness(d, b[c("Y", "X", "M")], "gaussian")
  expect_identical(get(".Random.seed", envir = globalenv()), seed)
  expect_identical(names(fit$settings$blocks), c("X", "M", "Y"))
  expect_identical(fit$settings$tail_alpha, 0.05 / 72)
  expect_identical(nrow(fit$candidates), 10L)
  expect_identical(fit$candidates$invalid[[6L]], b$M[2L])
  expect_identical(fit$correlations["XY", , 6L], fit$correlations["XY", , 1L])
  ints <- fit$intervals
  expect_true(all(ints$lower[1:5] >= ints$lower[6:10]))
  expect_true(all(ints$upper[1:5] <= ints$upper[6:10]))
  expect_true(all(ints$sign[ints$effect == "indirect"] == "negative"))
  expect_output(print(fit), "standardized")
  expect_error(aw_path_robustness(d, b[1:2], "bounded"), "X, M and Y")
  expect_error(aw_path_robustness(d, b, "gaussian", 2), "max_invalid")
  expect_error(aw_path_robustness(d, b, "bounded"), "bounds")
})

test_that("weak bounded measurements and incompatible models remain explicit", {
  b <- list(X = c("a", "b"), M = c("c", "d"), Y = c("e", "f"))
  d <- as.data.frame(matrix(1, 20, 6))
  names(d) <- letters[1:6]
  weak <- aw_path_robustness(d, b, "bounded", 0, bounds = c(1, 5))
  expect_identical(weak$intervals$sign[2:4], rep("unbounded", 3L))
  expect_identical(weak$candidates$status, "singular_range")
  z <- rep(c(1, 5), 500)
  bad <- data.frame(a = z, b = 6 - z, c = z, d = z, e = z, f = z)
  fit <- aw_path_robustness(bad, b, "bounded", 0, bounds = c(1, 5))
  expect_true(all(fit$intervals$sign == "indeterminate"))
  expect_true(all(is.na(fit$intervals$lower_id)))
})

test_that("bounded ratings with information resolve signs, inside the Gaussian scale", {
  set.seed(311)
  n <- 3000
  x <- rnorm(n)
  m <- 0.6 * x + 0.8 * rnorm(n)
  y <- 0.6 * m + 0.8 * rnorm(n)
  rate <- function(z) pmin(7, pmax(1, round(4 + 1.2 * z)))
  items <- function(z) replicate(3, rate(0.95 * z + sqrt(1 - 0.95^2) * rnorm(n)))
  d <- as.data.frame(cbind(items(x), items(m), items(y)))
  b <- list(X = names(d)[1:3], M = names(d)[4:6], Y = names(d)[7:9])
  fit <- aw_path_robustness(d, b, "bounded", 0, bounds = c(1, 7))
  ints <- fit$intervals
  expect_identical(ints$sign[ints$effect %in% c("first", "total")], c("positive", "positive"))
  expect_true(all(is.finite(ints$lower) & is.finite(ints$upper)))
  expect_true(all(ints$lower >= -1 - 1e-12 & ints$upper <= 1 + 1e-12 | !ints$effect %in% c("first", "total")))
  expect_identical(fit$settings$method, "bounded")
})

test_that("a residual correlation allowance can only widen the envelopes", {
  set.seed(207)
  x <- rnorm(650)
  m <- -0.5 * x + sqrt(0.75) * rnorm(650)
  y <- 0.7 * m + sqrt(0.51) * rnorm(650)
  items <- function(z) replicate(3, z + rnorm(650, sd = 0.35))
  d <- as.data.frame(cbind(items(x), items(m), items(y)))
  b <- list(X = names(d)[1:3], M = names(d)[4:6], Y = names(d)[7:9])
  f0 <- aw_path_robustness(d, b, "gaussian", 1, error_cor = 0)
  f1 <- aw_path_robustness(d, b, "gaussian", 1, error_cor = 0.05)
  expect_identical(f1$settings$error_cor, 0.05)
  expect_true(all(f1$intervals$lower <= f0$intervals$lower + 1e-12))
  expect_true(all(f1$intervals$upper >= f0$intervals$upper - 1e-12))
  expect_true(any(f1$intervals$upper - f1$intervals$lower > f0$intervals$upper - f0$intervals$lower + 1e-6))
})
