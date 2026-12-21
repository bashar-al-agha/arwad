test_that("unequal population loadings cancel with one invalid item", {
  group <- rep(1:2, each = 4L)
  a <- c(0.65, 0.75, 0.85, 0.4, 0.5, 0.6, 0.62, 0.77)
  p <- outer(a, a) * ifelse(outer(group, group, "=="), 1, 0.48)
  dimnames(p) <- list(letters[1:8], letters[1:8])
  diag(p) <- 1
  fit <- arwad:::aw_lr_cycle(p, group, 0)
  expect_lt(abs(fit$lower - 0.48), 2e-12)
  expect_gt(fit$lower, max(p[1:4, 5:8]))
  p[1L, 5:8] <- p[5:8, 1L] <- 0.9
  clean <- arwad:::aw_lr_cycle(p[-1L, -1L], group[-1L], 0)
  expect_lt(abs(clean$lower - 0.48), 2e-12)
  expect_identical(arwad:::aw_lr_cycle(p, group, 0)$status, "cycle_conflict")
  p[2L, 3L] <- p[3L, 2L] <- -0.1
  expect_identical(arwad:::aw_lr_cycle(p, group, 0)$status, "within_conflict")
})

test_that("bounded inference is invariant to row order and item keys", {
  set.seed(210)
  x <- sample(1:5, 501, replace = TRUE)
  d <- as.data.frame(replicate(6, ifelse(runif(501) < 0.9, x,
                                         sample(1:5, 501, replace = TRUE))))
  b <- list(X = names(d)[1:3], Y = names(d)[4:6])
  run <- function(dat, direction = 1, error = 0) {
    aw_latent_robustness(dat, b, "bounded", direction = direction,
                         error_cor = error, bounds = c(1, 5))
  }
  before <- get(".Random.seed", envir = globalenv())
  a <- run(d)
  expect_identical(get(".Random.seed", envir = globalenv()), before)
  expect_identical(a, run(d[501:1, ]))
  expect_identical(a$frontier$candidates, c(1L, 7L))
  expect_true(all(a$frontier$supported))
  expect_true(all(diff(a$frontier$lower) <= 0))
  expect_true(all(run(d, error = 0.10)$frontier$lower <= a$frontier$lower))
  d[b$Y] <- 6 - d[b$Y]
  # Reversed keys centre 6 - x instead of x, so a sum can round differently in
  # the last bit; macOS arm64 has no long double and shows it (1 ulp, Dec 2026).
  # This is a symmetry check, not a bit-for-bit equivalence (ADR-0004/0008).
  expect_equal(a$limits, run(d, -1)$limits, tolerance = 1e-12)
  expect_false(any(run(d)$frontier$supported))
  expect_output(print(a), "directed factor correlation")
})

test_that("no evidence and model contradiction are distinguishable", {
  d <- as.data.frame(matrix(rep(1, 6L * 10L), ncol = 6L))
  b <- list(X = names(d)[1:3], Y = names(d)[4:6])
  a <- aw_latent_robustness(d, b, "gaussian")
  expect_identical(a$frontier$lower, c(-1, -1))
  expect_false(any(a$frontier$supported))
  expect_true(all(a$candidates$status == "uninformative"))
  expect_identical(length(a$witness), 7L)
  x <- rep(c(1, 5), 500L)
  neg <- data.frame(a = x, b = 6 - x, c = x, d = 6 - x)
  b2 <- list(X = c("a", "b"), Y = c("c", "d"))
  f <- aw_latent_robustness(neg, b2, "bounded", 0, bounds = c(1, 5))
  expect_true(is.na(f$frontier$supported))
  expect_true(is.na(f$frontier$limiting))
  expect_identical(f$frontier$conflicts, 1L)
  expect_error(aw_latent_robustness(d, b, "bounded"), "bounds")
  expect_error(aw_latent_robustness(d, b, "gaussian", 2), "max_invalid")
  expect_error(aw_latent_robustness(d, b, "gaussian", direction = 0), "direction")
  expect_error(aw_latent_robustness(d, b, "gaussian", error_cor = -1), "error_cor")
  expect_error(aw_latent_robustness(d, b, "gaussian", target = 1), "target")
  expect_error(aw_latent_robustness(d, b[1], "gaussian"), "two blocks")
  expect_error(aw_latent_robustness(d, c("V1", "V4"), "gaussian"), "character vector of item names")
  expect_error(aw_latent_robustness(d, list(X = names(d)[1:3], Y = c("V4", NA, "V6")), "gaussian"),
               "character vector of item names")
})

test_that("the cycle bound equals an independent linear program (lpSolve)", {
  skip_if_not_installed("lpSolve")
  # x_i = -log(loading_i), z = -log(q), all nonnegative; maximise z
  # (research/measurement/check-latent.R, at a smaller size).
  reference <- function(mat, g, d) {
    m <- length(g)
    ij <- which(upper.tri(mat), arr.ind = TRUE)
    cross <- g[ij[, 1L]] != g[ij[, 2L]]
    rhs <- ifelse(cross, mat[ij] - d, pmin(1, mat[ij] + d))
    if (any(!cross & rhs <= 0)) return(NA_real_)
    if (!any(cross & rhs > 0)) return(-1)
    design <- cbind(diag(m)[ij[, 1L], ] + diag(m)[ij[, 2L], ], as.numeric(cross))
    select <- !cross | rhs > 0
    model <- lpSolve::lp("max", c(rep(0, m), 1), design[select, , drop = FALSE],
                         ifelse(cross[select], "<=", ">="), -log(rhs[select]))
    if (model$status == 2L) return(NA_real_)
    expect_identical(model$status, 0L)
    exp(-model$objval)
  }
  set.seed(67112)
  for (i in seq_len(150L)) {
    m <- sample(4:12, 1)
    g <- rep(1:2, length.out = m)
    a <- stats::runif(m, 0.2, 0.95)
    phi <- stats::runif(1, 0.08, 0.90)
    cross <- outer(g, g, "!=")
    p <- outer(a, a)
    p[cross] <- p[cross] * phi
    noise <- matrix(stats::runif(m * m, 0, 0.22), m)
    noise[lower.tri(noise)] <- t(noise)[lower.tri(noise)]
    p <- p + ifelse(cross, -noise, noise)
    d <- stats::runif(1, 0, 0.1)
    if (i %% 3L == 0L) {
      p <- matrix(stats::runif(m * m, -0.1, 1), m)
      p[lower.tri(p)] <- t(p)[lower.tri(p)]
    }
    diag(p) <- 1
    dimnames(p) <- list(paste0("i", seq_len(m)), paste0("i", seq_len(m)))
    fit <- arwad:::aw_lr_cycle(p, g, d)
    want <- reference(p, g, d)
    expect_identical(is.na(fit$lower), is.na(want), label = paste("case", i, "defined"))
    if (!is.na(want)) expect_lt(abs(fit$lower - want), 1e-8, label = paste("case", i, "bound"))
    if (i %% 3L != 0L) expect_lte(fit$lower, phi, label = paste("case", i, "below the true value"))
    if (fit$status == "bounded") {
      w <- fit$witness
      expect_identical(w$to, c(w$from[-1L], w$from[1L]))
      expect_lt(abs(exp(mean(log(w$numerator / w$denominator))) - want), 1e-8)
    }
  }
})

test_that("the bounded evidence equals exhaustive enumeration of the matchings", {
  all_matches <- function(v) {
    if (!length(v)) return(list(matrix(integer(), 0, 2)))
    result <- list()
    for (i in seq_along(v)[-1L]) {
      for (tail in all_matches(v[-c(1L, i)])) result[[length(result) + 1L]] <- rbind(v[c(1L, i)], tail)
    }
    result
  }
  for (m in 5:8) {
    x <- c(0, 0, 1, 0.25, 0.25, 0.5, 1, 0.75)[seq_len(m)]
    y <- c(1, 1, 0, 0.5, 1, 0.25, 0, 0.5)[seq_len(m)]
    matchings <- all_matches(seq_len(m + m %% 2L))
    for (h in c(-0.6, 0, 0.25, 0.9)) {
      products <- vapply(matchings, function(mat) {
        mat <- mat[mat[, 2] <= m, , drop = FALSE]
        w <- (x[mat[, 1]] - x[mat[, 2]]) * (y[mat[, 1]] - y[mat[, 2]])
        vapply(c(0.1, 0.25, 0.5, 0.75, 0.95), function(b) prod(1 + b * (w - h / 2) / (1 + h / 2)), numeric(1))
      }, numeric(5))
      ref <- log(mean(exp(rowMeans(log(products)))))
      expect_lt(abs(arwad:::aw_lr_evidence(h, arwad:::aw_lr_pairs(x, y)) - ref), 1e-12, label = paste("m", m, "h", h))
    }
  }
})

test_that("a Gaussian call is reproducible, leaves the random-number state alone and bounds below the truth", {
  set.seed(4711)
  n <- 400L
  f1 <- stats::rnorm(n)
  f2 <- 0.5 * f1 + sqrt(0.75) * stats::rnorm(n)
  noise <- function() stats::rnorm(n, sd = 0.6)
  d <- data.frame(x1 = f1 + noise(), x2 = f1 + noise(), x3 = f1 + noise(),
                  y1 = f2 + noise(), y2 = f2 + noise(), y3 = f2 + noise())
  b <- list(X = c("x1", "x2", "x3"), Y = c("y1", "y2", "y3"))
  before <- .Random.seed
  a <- aw_latent_robustness(d, b, "gaussian")
  expect_identical(.Random.seed, before)
  expect_identical(aw_latent_robustness(d, b, "gaussian"), a)
  expect_true(all(diff(a$frontier$lower) <= 0))
  # The factor correlation is 0.5; the lower limit is positive and below it.
  expect_gt(a$frontier$lower[1L], 0)
  expect_lt(a$frontier$lower[1L], 0.5)
  # Too many candidate sets: the function's own message, not the measurement one.
  big <- as.data.frame(matrix(stats::rnorm(60L * 24L), 60L, 24L))
  bb <- list(X = names(big)[1:12], Y = names(big)[13:24])
  expect_error(aw_latent_robustness(big, bb, "gaussian", max_invalid = 10), "Too many items or candidate sets")
})

test_that("a bounded cycle never returns a correlation bound above one", {
  # Cross-group correlations a rounding error above one put the best cycle in
  # (1e-12, 1e-10], where the bound used to exceed one.
  g <- c(1L, 2L, 1L, 2L)
  p <- matrix(1, 4, 4, dimnames = list(paste0("i", 1:4), paste0("i", 1:4)))
  p[g[row(p)] != g[col(p)]] <- 1 + 5e-11
  fit <- arwad:::aw_lr_cycle(p, g, 0)
  expect_identical(fit$status, "bounded")
  expect_lte(fit$lower, 1)
})
