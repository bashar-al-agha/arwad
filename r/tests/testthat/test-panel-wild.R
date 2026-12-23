# aw_panel_wild() (ADR-0018) against its definition, with every draw refitted and
# every cluster left out by lm.fit(), and against the output of
# fwildclusterboot 0.13.0 and summclust 0.7.2, which CRAN has archived. The
# brute-force versions are in helper-panel.R.

wild_models <- function(d) {
  ix <- c("unit", "yr")
  list(within = aw_panel(y ~ x1 + x2 + reform, d, index = ix), dummies = aw_panel(y ~ x1 + factor(yr) + reform, d, index = ix),
       twoways = aw_panel(y ~ x1 + x2 + reform, d, "twoways", index = ix), time = aw_panel(y ~ x1 + x2, d, "time", index = ix),
       pooling = aw_panel(y ~ x1 + x2, d, model = "pooling", index = ix), random = aw_panel(y ~ x1 + x2, d, model = "random", index = ix),
       between = aw_panel(y ~ x1 + x2, d, model = "between", index = ix), one = aw_panel(y ~ x1 + first, d, index = ix))
}

test_that("every draw of the wild cluster bootstrap is a refit of the model", {
  d <- wild_data()
  models <- wild_models(d)
  worst <- 0
  for (n in names(models)) {
    x <- models[[n]]
    m <- wild_plain(x, d)
    for (clusters in if (n %in% c("within", "random", "pooling")) c("unit", "state") else "unit") {
      g <- if (clusters == "unit") m$u else d$state
      G <- length(unique(g))
      for (term in setdiff(m$names, "(Intercept)")) {
        j <- match(term, m$names)
        for (type in c("WCR-S", "WCR-C")) {
          for (h in c(0, 0.7)) {
            set.seed(5)
            w <- aw_panel_wild(x, term, h, if (clusters == "state") d$state, B = 99, type = type, weights = "webb")
            set.seed(5)
            points <- arwad:::aw_panel_wild_points("webb")
            W <- matrix(points[sample.int(6L, 99L * G, TRUE)], 99L, G, byrow = TRUE)
            slow <- wild_slow(m, j, h, g, W, type)
            expect_identical(w$coefficients$p.value, (1 + sum(slow >= 1 - 1e-9)) / 100, label = paste(n, clusters, term, type, h))
            # The t values themselves, from the helpers.
            f <- arwad:::aw_panel_wild_design(x)
            k <- match(g, unique(g))
            s <- unname(rowsum(f$Q * f$e, k))
            S <- lapply(split(seq_along(k), k), function(i) crossprod(f$Q[i, , drop = FALSE]))
            q <- arwad:::aw_panel_wild_scores(S, s, f$Ri[match(term, f$names), ], type)
            fast <- arwad:::aw_panel_wild_ratio(arwad:::aw_panel_wild_draws(W, q), (coef(x)[[term]] - h) / q$unit)
            worst <- max(worst, abs(fast / slow - 1))
          }
        }
      }
    }
  }
  expect_lt(worst, 1e-9)
})

test_that("p-values with all sign patterns are fwildclusterboot's", {
  # Number of the 512 patterns with |t*| > |t| in boottest() of
  # fwildclusterboot 0.13.0, for the hypotheses 0, 0.7 and -2. It leaves the
  # sample itself out, which aw_panel_wild() counts, so that it can report 0.
  ref <- list(pooling = list("WCR-S" = c(70, 502, 8, 302, 124, 0), "WCR-C" = c(76, 508, 4, 276, 104, 2)),
              within = list("WCR-S" = c(460, 28, 4, 252, 8, 0), "WCR-C" = c(456, 28, 0, 244, 14, 0)))
  d <- wild_data()
  for (model in names(ref)) {
    x <- aw_panel(y ~ x1 + x2, d, model = model, index = c("unit", "yr"))
    m <- wild_plain(x, d)
    for (type in names(ref[[model]])) {
      own <- NULL
      for (term in c("x1", "x2")) {
        for (h in c(0, 0.7, -2)) {
          w <- aw_panel_wild(x, term, h, type = type, weights = "rademacher")
          expect_identical(w$all, 512L)
          # With WCR-S the pattern without any change does not give the sample's
          # t value; the reference counts it like any other.
          same <- wild_slow(m, match(term, m$names), h, m$u, matrix(1, 1L, 9L), type)
          own <- c(own, 512 * w$coefficients$p.value - 2 * (type == "WCR-C" || same < 1))
        }
      }
      expect_equal(own, ref[[model]][[type]], label = paste(model, type))
    }
  }
})

test_that("the interval holds the hypotheses that the test does not reject", {
  d <- wild_data()
  for (x in wild_models(d)[c("within", "random", "one")]) {
    for (type in c("WCR-S", "WCR-C")) {
      p <- function(h) {
        set.seed(8)
        aw_panel_wild(x, "x1", h, B = 499, type = type)$coefficients$p.value
      }
      set.seed(8)
      w <- aw_panel_wild(x, "x1", B = 499, type = type, level = 0.9)$coefficients
      step <- 1e-4 * w$se.clustered
      # The test at the 10% level rejects when p <= 0.1.
      expect_gt(p(w$lower + step), 0.1 + 1e-9)
      expect_lt(p(w$lower - step), 0.1 + 1e-9)
      expect_gt(p(w$upper - step), 0.1 + 1e-9)
      expect_lt(p(w$upper + step), 0.1 + 1e-9)
    }
  }
  # Three clusters and signs: only four patterns, so no hypothesis is rejected.
  few <- d[d$unit %in% c("H01", "H04", "H07"), ]
  w <- aw_panel_wild(aw_panel(y ~ x1, few, index = c("unit", "yr")), weights = "rademacher")
  expect_identical(w$all, 8L)
  expect_identical(c(w$coefficients$lower, w$coefficients$upper), c(-Inf, Inf))
  expect_gte(w$coefficients$p.value, 0.25)
})

test_that("no hypothesis beyond the limits is accepted, and the bound that shortens the search holds", {
  set.seed(9)
  steps <- c(seq(0.25, 20, by = 0.25), 20 * 2^(1:12))
  for (i in 1:12) {
    # The columns of aw_panel_wild_draws(): the last three belong to a sum of
    # squares of numbers that are linear in the hypothesis.
    a <- matrix(stats::rnorm(199 * 3), 199)
    b <- matrix(stats::rnorm(199 * 3, 0, c(0, 0.1, 1)[i %% 3 + 1]), 199)
    q <- cbind(stats::rnorm(199), stats::rnorm(199, 0, 0.5), rowSums(a^2), rowSums(a * b), rowSums(b^2))
    for (side in c(-1, 1)) {
      limit <- side * arwad:::aw_panel_wild_limit(q, 0.1, side)
      p <- vapply(steps, function(k) arwad:::aw_panel_wild_p(q, side * k), 0)
      expect_true(all(p[steps > limit] <= 0.1 + 1e-12))
      expect_true(is.infinite(limit) || arwad:::aw_panel_wild_p(q, side * limit) > 0.1)
      for (k in c(0.5, 2, 9)) {
        bound <- arwad:::aw_panel_wild_beyond(q, k, side)
        for (h in k * c(1, 1.1, 1.7, 4, 50, 1e4)) expect_true(all(arwad:::aw_panel_wild_ratio(q, side * h) <= bound * (1 + 1e-12)))
      }
    }
  }
})

test_that("the jackknife leaves clusters out, and the shares are the regressors' own", {
  d <- wild_data()
  models <- wild_models(d)
  for (n in names(models)) {
    x <- models[[n]]
    m <- wild_plain(x, d)
    for (clusters in if (n %in% c("within", "random")) c("unit", "state") else "unit") {
      g <- if (clusters == "unit") m$u else d$state
      w <- aw_panel_wild(x, cluster = if (clusters == "state") d$state, B = 99)
      j <- match(rownames(w$coefficients), m$names)
      for (i in rownames(w$without)) {
        o <- g != i
        # The between model with nine units still has a solution without one.
        b <- stats::lm.fit(m$X[o, ], m$y[o])$coefficients[j]
        expect_equal(unname(w$without[i, ]), unname(b), tolerance = 1e-9, label = paste(n, clusters, i))
      }
      share <- vapply(j, function(k) {
        r <- stats::lm.fit(m$X[, -k, drop = FALSE], m$X[, k])$residuals
        c(tapply(r^2, g, sum)[rownames(w$leverage)]) / sum(r^2)
      }, numeric(nrow(w$leverage)))
      expect_equal(unname(w$leverage), unname(share), tolerance = 1e-9)
      expect_equal(w$coefficients$effective, 1 / colSums(share^2), tolerance = 1e-9)
      G <- nrow(w$without)
      expect_equal(w$coefficients$se.jackknife, unname(sqrt((G - 1) / G * colSums(sweep(w$without, 2L, w$coefficients$estimate)^2))), tolerance = 1e-12)
    }
  }
  # summclust 0.7.2 with the same models.
  a <- aw_panel_wild(aw_panel(y ~ x1 + x2, d, index = c("unit", "yr")), B = 99)$coefficients
  expect_equal(a$se.jackknife, c(0.391999434688020, 0.258980180978858), tolerance = 1e-12)
  a <- aw_panel_wild(models$pooling, B = 99)$coefficients
  expect_equal(a$se.jackknife, c(0.518220565097985, 0.456109782460445), tolerance = 1e-12)
  expect_equal(a$effective, c(4.97101886967791, 5.94835290920243), tolerance = 1e-12)
  expect_equal(a$se.clustered, unname(sqrt(diag(aw_panel_vcov(models$pooling))))[-1L], tolerance = 1e-12)
  expect_equal(a$p.clustered, 2 * stats::pt(-abs(a$estimate / a$se.clustered), 8), tolerance = 1e-12)
})

test_that("a regressor of one unit has no estimate without it, and the output says so", {
  d <- wild_data()
  w <- aw_panel_wild(aw_panel(y ~ x1 + first, d, index = c("unit", "yr")), B = 99)
  expect_true(is.na(w$without["H01", "first"]))
  expect_false(anyNA(w$without[-match("H01", rownames(w$without)), ]))
  expect_true(is.na(w$coefficients["first", "se.jackknife"]))
  expect_output(print(w), "first has no estimate without H01")
  expect_output(print(w), "no estimate")
  w <- aw_panel_wild(aw_panel(y ~ x1 + reform, d[!d$unit %in% c("H02", "H03"), ][-1, ], index = c("unit", "yr"), effect = "twoways"), "reform", B = 99)
  expect_true(is.na(w$without["H01", "reform"]))
})

test_that("dummy variables of one cluster do not change the other clusters' corrections", {
  # Clusters that cross units, and a dummy variable for each of them: without a
  # cluster its dummy variable has no estimate, but every other one has.
  d <- wild_data()
  ix <- c("unit", "yr")
  points <- arwad:::aw_panel_wild_points("webb")
  set.seed(6)
  W <- matrix(points[sample.int(6L, 99L * 6L, TRUE)], 99L, 6L, byrow = TRUE)
  run <- function(x, term, cluster = NULL, ...) {
    set.seed(6)
    aw_panel_wild(x, term, cluster = cluster, B = 99, weights = "webb", ...)
  }
  dummies <- aw_panel(y ~ x1 + x2 + factor(yr), d, model = "pooling", index = ix)
  effects <- aw_panel(y ~ x1 + x2, d, "time", index = ix)
  # Deviations from the periods' means: the same regression without dummies.
  dev <- function(v) v - stats::ave(v, d$yr)
  m <- list(X = cbind(dev(d$x1), dev(d$x2)), y = dev(d$y))
  for (type in c("WCR-S", "WCR-C")) {
    slow <- wild_slow(m, 1L, 0, d$yr, W, type)
    a <- run(dummies, "x1", d$yr, type = type)
    b <- run(effects, "x1", d$yr, type = type)
    expect_identical(a$coefficients$p.value, (1 + sum(slow >= 1 - 1e-9)) / 100, label = type)
    expect_equal(b$coefficients, a$coefficients, tolerance = 1e-9, label = type)
    expect_equal(b$without, a$without, tolerance = 1e-9, label = type)
  }
  expect_false(anyNA(a$without))
  # A regressor of one unit beside others, in a fixed-effects model.
  x <- aw_panel(y ~ x1 + x2 + first + factor(yr), d, index = ix)
  m <- wild_plain(x, d)
  set.seed(6)
  W <- matrix(points[sample.int(6L, 99L * 9L, TRUE)], 99L, 9L, byrow = TRUE)
  own <- run(x, "x1")$coefficients$p.value
  expect_identical(own, (1 + sum(wild_slow(m, match("x1", m$names), 0, m$u, W, "WCR-S") >= 1 - 1e-9)) / 100)
})

test_that("large values that all units share cost no digits, and no number overflows", {
  set.seed(1)
  d <- expand.grid(yr = 1:6, unit = 1:10)
  e1 <- stats::rnorm(60)
  e2 <- stats::rnorm(60)
  noise <- stats::rnorm(10)[d$unit] + stats::rnorm(60)
  run <- function(size, effect) {
    d$x1 <- size * cos(d$yr) + e1
    d$x2 <- 2 * d$x1 + e2
    d$y <- d$x1 + d$x2 + noise
    set.seed(2)
    aw_panel_wild(aw_panel(y ~ x1 + x2, d, effect, index = c("unit", "yr")), c("x1", "x2"), B = 199)$coefficients
  }
  for (effect in c("twoways", "time")) expect_equal(run(1e8, effect), run(1, effect), tolerance = 1e-6, label = effect)
  d$x1 <- e1
  d$y <- e1 + noise
  fe <- aw_panel(y ~ x1, d, index = c("unit", "yr"))
  expect_identical(aw_panel_wild(fe, null = 1e160, B = 199)$coefficients$p.value, 1 / 200)
  set.seed(3)
  a <- aw_panel_wild(fe, B = 199)$coefficients
  d$x1 <- 1e-80 * d$x1
  set.seed(3)
  b <- aw_panel_wild(aw_panel(y ~ x1, d, index = c("unit", "yr")), B = 199)$coefficients
  expect_identical(b$p.value, a$p.value)
  expect_equal(c(b$lower, b$upper) * 1e-80, c(a$lower, a$upper), tolerance = 1e-9)
})

test_that("period effects give the same result as dummy variables or as an effect", {
  d <- wild_data()
  run <- function(...) {
    set.seed(3)
    aw_panel_wild(aw_panel(..., index = c("unit", "yr")), c("x1", "reform"), B = 999)
  }
  a <- run(y ~ x1 + reform + factor(yr), d)
  b <- run(y ~ x1 + reform, d, effect = "twoways")
  expect_equal(a$coefficients, b$coefficients, tolerance = 1e-9)
  expect_identical(a$coefficients$p.value, b$coefficients$p.value)
  expect_equal(a$without, b$without, tolerance = 1e-9)
  a <- run(y ~ x1 + reform + factor(yr), d, model = "pooling")
  b <- run(y ~ x1 + reform, d, effect = "time")
  expect_equal(a$coefficients, b$coefficients, tolerance = 1e-9)
  # The year dummies are not among the default terms.
  expect_identical(rownames(aw_panel_wild(aw_panel(y ~ x1 + reform + factor(yr), d, index = c("unit", "yr")), B = 99)$coefficients), c("x1", "reform"))
})

test_that("the result does not depend on units of measurement, on the other terms or on blocks", {
  d <- wild_data()
  ix <- c("unit", "yr")
  run <- function(d, terms = c("x1", "x2"), null = 0) {
    set.seed(4)
    aw_panel_wild(aw_panel(y ~ x1 + x2, d, model = "random", index = ix), terms, null, B = 499)$coefficients
  }
  a <- run(d)
  expect_equal(run(d, "x2"), a["x2", ], tolerance = 1e-12)
  e <- d
  e$x1 <- 1e6 * e$x1 + 3e7
  b <- run(e)
  expect_identical(b$p.value, a$p.value)
  expect_equal(unlist(b["x1", c("estimate", "lower", "upper")]) * 1e6, unlist(a["x1", c("estimate", "lower", "upper")]), tolerance = 1e-7)
  # Adding 2 x1 to the response moves the coefficient and nothing else.
  e <- d
  fe <- function(d, null) {
    set.seed(4)
    aw_panel_wild(aw_panel(y ~ x1 + x2, d, index = ix), "x1", null, B = 499)$coefficients
  }
  e$y <- e$y + 2 * e$x1
  expect_identical(fe(e, 2)$p.value, fe(d, 0)$p.value)
  expect_equal(fe(e, 2)$upper, fe(d, 0)$upper + 2, tolerance = 1e-9)
  # 200 units take two blocks of draws; the numbers are those of one block.
  set.seed(9)
  big <- data.frame(i = rep(1:200, each = 3), t = 1:3, x = stats::rnorm(600))
  big$y <- 0.05 * big$x + stats::rnorm(600)
  x <- aw_panel(y ~ x, big)
  set.seed(10)
  w <- aw_panel_wild(x)
  expect_identical(c(w$B, w$all, w$clusters), c(9999L, 0L, 200L))
  f <- arwad:::aw_panel_wild_design(x)
  s <- unname(rowsum(f$Q * f$e, big$i))
  S <- lapply(split(1:600, big$i), function(i) crossprod(f$Q[i, , drop = FALSE]))
  q <- arwad:::aw_panel_wild_scores(S, s, f$Ri[1L, ], "WCR-S")
  set.seed(10)
  W <- matrix(c(-1, 1)[sample.int(2L, 9999L * 200L, TRUE)], 9999L, 200L, byrow = TRUE)
  expect_identical(w$coefficients$p.value, arwad:::aw_panel_wild_p(arwad:::aw_panel_wild_draws(W, q), coef(x)[["x"]] / q$unit))
  # A second call with the same seed gives the same result.
  set.seed(10)
  expect_identical(aw_panel_wild(x), w)
})

test_that("clusters of units, missing rows and wrong input", {
  d <- wild_data()
  ix <- c("unit", "yr")
  d$x1[4] <- NA
  x <- aw_panel(y ~ x1 + x2, d, index = ix)
  a <- aw_panel_wild(x, cluster = d$state)
  b <- aw_panel_wild(aw_panel(y ~ x1 + x2, d[-4, ], index = ix), cluster = factor(d$state[-4]))
  expect_equal(a$coefficients, b$coefficients)
  # Five clusters and Webb's weights: all 6^5 patterns, half of them, without the sample.
  expect_identical(c(a$all, a$B, a$clusters), c(7776L, 3887L, 5L))
  expect_identical(sort(rownames(a$without)), c("a", "b", "c", "d", "e"))
  expect_identical(sum(a$size), 45L)
  expect_error(aw_panel_wild(x, cluster = d$state[-(1:3)]), "one value for each row")
  expect_error(aw_panel_wild(x, cluster = d$yr), "all be in one cluster")
  expect_error(aw_panel_wild(x, cluster = replace(d$state, 2, NA)), "missing values")
  expect_error(aw_panel_wild(x, cluster = rep(c("a", "b"), length.out = 46)[match(d$unit, unique(d$unit))]), "at least three clusters")
  expect_error(aw_panel_wild(x, "x9"), "x1, x2")
  expect_error(aw_panel_wild(x, null = NA), "null must be a number")
  expect_error(aw_panel_wild(x, level = 95), "between 0 and 1")
  expect_error(aw_panel_wild(x, B = 50), "B must be")
  expect_error(aw_panel_wild(lm(y ~ x1, d)), "aw_panel")
  expect_error(aw_panel_wild(aw_panel(y ~ x1 + x2, d, "time", "random", ix)), "factor\\(yr\\)")
  expect_error(aw_panel_wild(aw_panel(y ~ factor(yr), wild_data(), model = "pooling", index = ix)), "name the coefficients")
  exact <- transform(d[-4, ], y = 2 * x1 + as.integer(factor(unit)))
  expect_error(aw_panel_wild(aw_panel(y ~ x1, exact, index = ix)), "without error")
  # A pooled model, or one with time effects only, may have clusters that cross units.
  w <- aw_panel_wild(aw_panel(y ~ x1 + x2, d, model = "pooling", index = ix), "x1", cluster = d$yr)
  expect_identical(w$clusters, 6L)
  expect_output(print(w), "6 clusters \\(cluster\\)")
  expect_output(print(a), "all 7,776 patterns")
  expect_output(print(aw_panel_wild(x, B = 199, type = "WCR-C", weights = "rademacher", null = 0.1)), "random signs, 199 draws\nHypothesis: the coefficient is 0.1")
})
