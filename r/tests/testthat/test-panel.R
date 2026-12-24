# aw_panel(), aw_panel_vcov(), aw_hausman(), aw_panel_tests(), aw_boot_panel()
# against plm (ADR-0017: relative error at most 1e-9) and against lm() with
# dummy variables.

gap <- function(a, b) max(abs(as.numeric(a) - as.numeric(b)) / pmax(abs(as.numeric(b)), 1e-12))

# Panel number `s` of `n` units by `p` periods; odd numbers are unbalanced.
panel_data <- function(s, n = 8L + s %% 23L, p = 4L + s %% 7L, k = 1L + s %% 3L) {
  set.seed(s)
  d <- data.frame(id = rep(paste0("u", seq_len(n)), each = p), yr = rep(2000L + seq_len(p), n))
  g <- rep(seq_len(n), each = p)
  for (j in seq_len(k)) d[[paste0("x", j)]] <- 10^(j - 2) * (stats::rnorm(n * p) + stats::rnorm(n)[g] + stats::rnorm(p)[d$yr - 2000L])
  d$y <- 5 + rowSums(scale(d[paste0("x", seq_len(k))])) + stats::rnorm(n)[g] * (s %% 5L) / 2 + stats::rnorm(n * p)
  if (s %% 2L) d <- d[sort(sample.int(n * p, round(0.8 * n * p))), ]
  d
}
panel_formula <- function(d) stats::reformulate(grep("^x", names(d), value = TRUE), "y")
ix <- c("id", "yr")

test_that("aw_panel() gives plm's estimates on 60 panels, balanced and unbalanced", {
  skip_if_not_installed("plm")
  specs <- list(c("individual", "within"), c("individual", "random"), c("individual", "between"), c("individual", "pooling"),
                c("time", "within"), c("time", "random"), c("twoways", "within"))
  n <- 0L
  worst <- 0
  for (s in 1:60) {
    d <- panel_data(s)
    f <- panel_formula(d)
    for (m in specs) {
      # (plm warns when a model with few rows fits almost exactly.)
      p <- tryCatch(suppressWarnings(plm::plm(f, d, effect = m[1L], model = m[2L], index = ix)), error = function(e) NULL)
      if (is.null(p) || length(stats::coef(p)) != length(all.vars(f)) - (m[2L] == "within")) next
      a <- aw_panel(f, d, m[1L], m[2L], ix)
      lab <- paste("panel", s, m[1L], m[2L])
      expect_identical(names(coef(a)), names(stats::coef(p)), label = lab)
      expect_equal(a$df.residual, p$df.residual, label = lab)
      sp <- suppressWarnings(summary(p))
      worst <- max(worst, gap(coef(a), stats::coef(p)), gap(vcov(a), stats::vcov(p)), gap(a$statistic$value, sp$fstatistic$statistic),
                   if (m[2L] != "random" || a$balanced) gap(a$r.squared, sp$r.squared[[1L]]),
                   if (m[2L] == "random") max(abs(a$ercomp - plm::ercomp(p)$sigma2)) / max(a$ercomp),
                   if (m[2L] == "within" && m[1L] != "twoways") {
                     fx <- plm::fixef(p)
                     gap(a$fixef[names(fx)], fx)
                   })
      n <- n + 1L
    }
  }
  expect_gt(n, 400L)
  expect_lt(worst, 1e-9)
})

test_that("clustered, two-way clustered and Driscoll-Kraay covariances are plm's", {
  skip_if_not_installed("plm")
  worst <- 0
  for (s in 1:16) {
    d <- panel_data(s, n = 15L + s, p = 6L)
    f <- panel_formula(d)
    for (m in list(c("individual", "within"), c("individual", "random"), c("individual", "pooling"), c("twoways", "within"))) {
      p <- plm::plm(f, d, effect = m[1L], model = m[2L], index = ix)
      a <- aw_panel(f, d, m[1L], m[2L], ix)
      for (ty in c("HC0", "sss", "HC1", "HC2", "HC3", "HC4")) {
        for (cl in c("group", "time")) worst <- max(worst, gap(aw_panel_vcov(a, cl, ty), plm::vcovHC(p, type = ty, cluster = cl)))
      }
      # (With six periods some of these variances are negative; aw_panel_vcov()
      # then warns.)
      worst <- max(worst, gap(suppressWarnings(aw_panel_vcov(a, "both", "HC1")), plm::vcovDC(p, type = "HC1")),
                   gap(suppressWarnings(aw_panel_vcov(a, "both")), plm::vcovDC(p, type = "sss")),
                   gap(aw_panel_vcov(a, "time", "HC0", maxlag = 2), plm::vcovSCC(p, type = "HC0", maxlag = 2)))
    }
  }
  expect_lt(worst, 1e-9)
  # The summary uses the number of clusters.
  V <- aw_panel_vcov(a, "group")
  s <- summary(a, vcov = V)
  expect_equal(s$df, a$units - 1)
  expect_equal(unname(s$coefficients[, 2L]), unname(sqrt(diag(V))))
  expect_identical(summary(a, vcov = aw_panel_vcov)$coefficients, s$coefficients)
  expect_equal(confint(a, "x1", vcov = V)[1L, ], s$coefficients["x1", 5:6])
  expect_output(print(s), "clustered by id \\(sss, 31 clusters\\); t distribution with 30 degrees")
  expect_error(aw_panel_vcov(a, "group", maxlag = 2), "cluster = \"time\"")
})

test_that("clustered covariances of the between model, with few clusters, and those that are not positive", {
  d <- panel_data(4L, n = 20L, p = 5L)
  b <- aw_panel(y ~ x1 + x2, d, model = "between", index = ix)
  M <- stats::aggregate(d[c("x1", "x2", "y")], d["id"], mean)
  M <- M[match(unique(d$id), M$id), ]
  X <- cbind(1, M$x1, M$x2)
  A <- solve(crossprod(X))
  V <- A %*% crossprod(X * stats::lm.fit(X, M$y)$residuals) %*% A
  expect_lt(gap(aw_panel_vcov(b, type = "HC0"), V), 1e-9)
  expect_lt(gap(aw_panel_vcov(b), 20 / 17 * V), 1e-9)
  expect_equal(summary(b, vcov = aw_panel_vcov)$df, 19)
  expect_match(attr(aw_panel_vcov(aw_panel(y ~ x1, d, "time", "between", ix)), "label"), "clustered by yr \\(sss, 5 clusters\\)")
  expect_error(aw_panel_vcov(b, "time"), "one row per unit")
  # Scores that cancel within every unit and every period.
  e <- expand.grid(t = 1:4, u = 1:4)
  e$x <- c(1, -1, 1, -1)[e$u] * c(1, -1, 1, -1)[e$t]
  e$y <- c(1, 1, -1, -1)[e$u] * c(1, 1, -1, -1)[e$t]
  a <- aw_panel(y ~ x, e, "twoways", index = c("u", "t"))
  expect_warning(V <- aw_panel_vcov(a, "both"), "no standard error for x")
  expect_true(is.na(summary(a, vcov = V)$coefficients[1L, 2L]))
  expect_error(aw_panel_vcov(aw_panel(y ~ x1, d[d$yr == 2001L, ], model = "pooling", index = ix), "time"), "at least two clusters")
})

test_that("Hausman, F and Breusch-Pagan tests are plm's", {
  skip_if_not_installed("plm")
  worst <- 0
  for (s in 1:30) {
    d <- panel_data(s, n = 20L + s)
    f <- panel_formula(d)
    fe <- plm::plm(f, d, index = ix)
    po <- plm::plm(f, d, index = ix, model = "pooling")
    ph <- plm::phtest(fe, plm::plm(f, d, index = ix, model = "random"))
    a <- aw_panel(f, d, index = ix)
    h <- suppressWarnings(aw_hausman(a))
    # plm gives the absolute value of a negative statistic.
    worst <- max(worst, gap(abs(h$statistic), ph$statistic), if (!is.na(h$p.value)) gap(h$p.value, ph$p.value))
    tests <- aw_panel_tests(a)
    worst <- max(worst, gap(tests["F test", "statistic"], plm::pFtest(fe, po)$statistic),
                 gap(tests["Breusch-Pagan", "statistic"], plm::plmtest(po, type = "bp")$statistic))
    # The regression form is plm's in balanced panels only: see the next test.
    if (a$balanced) {
      worst <- max(worst, gap(aw_hausman(a, "aux", "classical")$statistic, plm::phtest(f, data = d, index = ix, method = "aux")$statistic),
                   gap(aw_hausman(a, "aux", "HC0")$statistic, plm::phtest(f, data = d, index = ix, method = "aux", vcov = plm::vcovHC)$statistic))
    }
  }
  expect_lt(worst, 1e-9)
})

test_that("results do not depend on the origin of the response", {
  # In unbalanced panels plm 2.6-7's regression form of the Hausman test and
  # its R-squared for random effects do (ADR-0017).
  d <- panel_data(7L, n = 40L)
  f <- panel_formula(d)
  e <- transform(d, y = y + 1000)
  for (m in c("within", "random")) {
    a <- aw_panel(f, d, model = m, index = ix)
    b <- aw_panel(f, e, model = m, index = ix)
    expect_lt(gap(b$r.squared, a$r.squared), 1e-9)
    slopes <- setdiff(names(coef(a)), "(Intercept)")
    expect_lt(gap(coef(b)[slopes], coef(a)[slopes]), 1e-9)
    expect_lt(gap(vcov(b)[slopes, slopes], vcov(a)[slopes, slopes]), 1e-9)
  }
  expect_lt(gap(aw_panel_tests(b)$statistic, aw_panel_tests(a)$statistic), 1e-9)
  # The share explained: least squares on the quasi-demeaned data, against its
  # intercept alone.
  a <- aw_panel(f, d, model = "random", index = ix)
  g <- match(d$id, names(a$theta))
  star <- function(v) v - a$theta[g] * stats::ave(v, g)
  one <- 1 - a$theta[g]
  x <- vapply(d[grep("^x", names(d))], star, numeric(nrow(d)))
  expect_equal(a$r.squared, 1 - sum(stats::lm.fit(cbind(one, x), star(d$y))$residuals^2) / sum(stats::lm.fit(cbind(one), star(d$y))$residuals^2))
})

test_that("a Hausman statistic without a distribution gives no p-value", {
  set.seed(17)
  d <- data.frame(i = rep(1:12, each = 4), t = rep(1:4, 12), x = stats::rnorm(48), z = stats::rnorm(48))
  d$y <- d$x + 0.6 * stats::rnorm(12)[d$i] + stats::rnorm(48)
  a <- aw_panel(y ~ x + z, d)
  expect_warning(h <- aw_hausman(a), "not positive definite")
  expect_lt(h$statistic, 0)
  expect_true(is.na(h$p.value))
  expect_silent(tests <- aw_panel_tests(a))
  expect_true(is.na(tests["Hausman, classical", "p.value"]))
  expect_false(is.na(tests["Hausman, clustered", "p.value"]))
  expect_output(print(tests), "undefined")
  # A regressor without differences between the units, and too few units: the
  # table keeps the other tests and says why there is no Hausman test.
  tests <- aw_panel_tests(aw_panel(y ~ x, transform(d, x = x - stats::ave(x, i))))
  expect_identical(is.na(tests$p.value), c(FALSE, FALSE, TRUE, TRUE))
  expect_output(print(tests), "No Hausman test: no regressor differs between the units")
  expect_output(print(aw_panel_tests(aw_panel(y ~ x + z, d[d$i <= 3, ]))), "need more units")
  tests <- aw_panel_tests(aw_panel(y ~ x + factor(i), d))
  expect_true(all(is.na(tests$statistic)))
  expect_output(print(tests), "No F and no Breusch-Pagan test")
  # Errors that sum to zero within every unit: a small p-value, but not for
  # random effects.
  e <- transform(d, y = x + 0.01 * stats::ave(x, i) + c(1, -1, 1, -1) * abs(z))
  tests <- aw_panel_tests(aw_panel(y ~ x, e))
  expect_lt(tests["Breusch-Pagan", "p.value"], 0.1)
  expect_output(print(tests), "negatively related")
  expect_error(aw_panel_tests(aw_panel(y ~ x, d[d$i == 1, ])), "only one")
})

test_that("the Hausman tests compare only the regressors that differ between units", {
  # ADR-0017, decision 6. plm::phtest() compares them too, so the reference is
  # its statistic for the other coefficients, from plm's estimates.
  skip_if_not_installed("plm")
  worst <- 0
  for (s in 1:12) {
    d <- panel_data(s, n = 25L + s, p = 6L, k = 2L)
    d$year <- factor(d$yr)
    d$trend <- d$yr - 2003
    d$gdp <- cos(d$yr)
    f <- if (s %% 3L) y ~ x1 + year + x2 else y ~ trend + x1 + x2 + gdp
    a <- aw_panel(f, d, index = ix)
    h <- suppressWarnings(aw_hausman(a))
    k <- c("x1", "x2")
    expect_identical(rownames(h$estimates), k)
    expect_identical(h$left.out, setdiff(names(coef(a)), k))
    expect_equal(unname(h$parameter), 2)
    fe <- plm::plm(f, d, index = ix)
    re <- plm::plm(f, d, index = ix, model = "random")
    D <- stats::coef(fe)[k] - stats::coef(re)[k]
    worst <- max(worst, gap(h$statistic, sum(D * solve(stats::vcov(fe)[k, k] - stats::vcov(re)[k, k], D))))
    # The regression form: Wooldridge's, from its definition.
    g <- match(d$id, names(aw_panel(f, d, model = "random", index = ix)$theta))
    th <- aw_panel(f, d, model = "random", index = ix)$theta[g]
    X <- apply(a$data$X, 2L, function(v) v - th * stats::ave(v, g))
    W <- apply(d[k], 2L, function(v) v - stats::ave(v, g))
    y <- d$y - th * stats::ave(d$y, g)
    M <- cbind(scale(X, FALSE, apply(abs(X), 2L, max)), W)
    l <- stats::lm.fit(M, y)
    A <- solve(crossprod(M))
    V <- A %*% crossprod(rowsum(M * l$residuals, g)) %*% A
    at <- ncol(M) - 1:0
    worst <- max(worst, gap(aw_hausman(a, "aux", "HC0")$statistic, sum(l$coefficients[at] * solve(V[at, at], l$coefficients[at]))))
  }
  expect_lt(worst, 1e-9)
  set.seed(1)
  expect_equal(unname(aw_hausman(a, "boot", B = 50L)$parameter), 2)
  expect_output(print(aw_panel_tests(a)), "differ between units: 2 of 4")
  tests <- aw_panel_tests(aw_panel(y ~ year, d, index = ix))
  expect_true(all(is.na(tests$statistic[3:4])))
  expect_output(print(tests), "No Hausman test: no regressor differs between the units")
  expect_error(aw_hausman(aw_panel(y ~ year, d, index = ix), "boot", B = 20L), "no regressor differs between the units")
  # An interaction with the year differs, and so does a policy that only some
  # units had, in the last year.
  d$policy <- as.numeric(d$yr == 2006L & cos(as.integer(factor(d$id))) > 0)
  h <- aw_hausman(aw_panel(y ~ x1 * year + policy, d, index = ix), "aux")
  expect_identical(rownames(h$estimates), c("x1", "policy", paste0("x1:year", 2002:2006)))
  expect_identical(h$left.out, paste0("year", 2002:2006))
  # Large values are no difference between units, and small differences are one.
  d$big <- 1e11 + cos(d$yr)
  d$own <- 1e11 + round(d$x1, 2)
  expect_identical(aw_hausman(aw_panel(y ~ own + big, d, index = ix), "aux")$left.out, "big")
  # For effects of the periods the roles change.
  d$region <- cos(as.integer(factor(d$id)))
  expect_identical(aw_hausman(aw_panel(y ~ x1 + x2 + region, d, "time", index = ix), "aux")$left.out, "region")
  # The within-between model: both models give the deviations from the units'
  # means the same estimate, so they are no part of the test.
  d$mean1 <- stats::ave(d$x1, d$id)
  d$dev1 <- d$x1 - d$mean1
  a <- aw_panel(y ~ dev1 + mean1 + x2, d, index = ix)
  re <- aw_panel(y ~ dev1 + mean1 + x2, d, model = "random", index = ix)
  for (m in c("aux", "boot")) expect_identical(aw_hausman(a, m, B = 50L)$left.out, "dev1")
  h <- aw_hausman(a)
  expect_identical(h$left.out, "dev1")
  expect_equal(unname(h$statistic), unname((coef(a)["x2"] - coef(re)["x2"])^2 / (vcov(a)["x2", "x2"] - vcov(re)["x2", "x2"])))
  # Random effects without a regressor that fixed effects have.
  d$near <- 1e8 * stats::ave(d$x2, d$id) + d$x2
  d$twice <- 2 * d$near + d$x1
  for (m in c("chisq", "aux", "boot")) expect_error(aw_hausman(aw_panel(y ~ near + twice, d, index = ix), m, B = 20L), "random effects leave out twice")
  # Two dummy variables for single rows leave their units no residual, and so
  # the clustered covariance no inverse; the classical form still works.
  e <- data.frame(i = c(1, 1, 2, 2, rep(3:4, each = 5)), t = c(1, 2, 1, 2, rep(1:5, 2)))
  e$p1 <- as.numeric(e$i == 1 & e$t == 1)
  e$p2 <- as.numeric(e$i == 2 & e$t == 1)
  e$post <- as.numeric(e$t >= 3)
  e$y <- c(1, 2, 3, 1, rep(c(5, -5), each = 5)) + cos(seq_len(14))
  a <- aw_panel(y ~ p1 + p2 + post, e, index = c("i", "t"))
  expect_error(aw_hausman(a, "aux"), "too few units carry these regressors")
  expect_output(print(suppressWarnings(aw_panel_tests(a))), "No clustered Hausman test: too few units.*differ between units: 2 of 3")
  # Dates of visits: hardly a day with two units, so nothing is left out.
  d$day <- order(order(cos(seq_len(nrow(d)))))
  h <- suppressWarnings(aw_hausman(aw_panel(y ~ x1 + day, d, index = c("id", "day"))))
  expect_identical(rownames(h$estimates), c("x1", "day"))
})

test_that("fixed effects are lm() with dummy variables, also in a panel that falls into parts", {
  d <- data.frame(i = rep(1:8, each = 4), t = c(rep(1:4, 4), rep(5:8, 4)))
  set.seed(3)
  d$x <- stats::rnorm(32)
  d$y <- d$x + stats::rnorm(32)
  for (k in list(seq_len(32), -c(2, 9, 30))) {
    for (e in c("individual", "time", "twoways")) {
      a <- aw_panel(y ~ x, d[k, ], e, index = c("i", "t"))
      l <- stats::lm(switch(e, individual = y ~ x + factor(i), time = y ~ x + factor(t), y ~ x + factor(i) + factor(t)), d[k, ])
      expect_equal(a$df.residual, l$df.residual)
      expect_lt(gap(coef(a), stats::coef(l)["x"]), 1e-9)
      expect_lt(gap(vcov(a), stats::vcov(l)["x", "x"]), 1e-9)
    }
  }
  # More periods than units, unbalanced: the units' effects are solved for.
  d <- panel_data(9L, n = 5L, p = 30L)
  a <- aw_panel(panel_formula(d), d, "twoways", index = ix)
  l <- stats::lm(stats::update(panel_formula(d), . ~ . + id + factor(yr)), d)
  expect_lt(gap(coef(a), stats::coef(l)[names(coef(a))]), 1e-9)
  expect_equal(a$df.residual, l$df.residual)
})

test_that("regressors without an estimate are left out and named", {
  d <- panel_data(4L, n = 30L)
  d$twice <- 2 * d$x1
  d$region <- as.integer(factor(d$id)) %% 3
  for (m in c("within", "random", "between", "pooling")) {
    a <- aw_panel(y ~ x1 + twice + x2 + region, d, model = m, index = ix)
    b <- aw_panel(if (m == "within") y ~ x1 + x2 else y ~ x1 + x2 + region, d, model = m, index = ix)
    expect_identical(a$dropped, if (m == "within") c("twice", "region") else "twice")
    expect_lt(gap(coef(a), coef(b)), 1e-9)
    expect_equal(a$df.residual, b$df.residual)
  }
  # A large value is no reason to leave a regressor out.
  d$far <- round(d$x1, 3) + 1e11
  d$near <- d$far - 1e11
  for (m in list(c("individual", "within"), c("twoways", "within"), c("individual", "random"), c("individual", "between"), c("individual", "pooling"))) {
    a <- aw_panel(y ~ far, d, m[1L], m[2L], ix)
    b <- aw_panel(y ~ near, d, m[1L], m[2L], ix)
    expect_lt(gap(coef(a)["far"], coef(b)["near"]), 1e-9)
    expect_lt(gap(vcov(a)["far", "far"], vcov(b)["near", "near"]), 1e-9)
  }
  # Unbalanced and two-way: a constant regressor leaves rounding, not zeros.
  for (s in 1:8) {
    set.seed(s)
    e <- data.frame(i = rep(1:25, each = 7), t = rep(1:7, 25), x = stats::rnorm(175))
    e$region <- round(3 * stats::runif(25), 1)[e$i]
    e$y <- e$x + stats::rnorm(175)
    expect_identical(aw_panel(y ~ x + region, e[sort(sample.int(175, 140)), ], "twoways", index = c("i", "t"))$dropped, "region")
  }
})

test_that("lag(), lead() and diff() work within units and across gaps", {
  d <- data.frame(i = rep(1:3, each = 5), t = rep(1:5, 3), x = 1:15 + 0.5)[-c(3, 9), ]
  env <- arwad:::aw_panel_shift_env(globalenv(), d$i, d$t)
  expect_equal(env$lag(d$x), c(NA, 1.5, NA, 4.5, NA, 6.5, 7.5, NA, NA, 11.5, 12.5, 13.5, 14.5))
  expect_equal(env$lead(d$x), c(2.5, NA, 5.5, NA, 7.5, 8.5, NA, NA, 12.5, 13.5, 14.5, 15.5, NA))
  expect_equal(env$diff(d$x), c(NA, 1, NA, 1, NA, 1, 1, NA, NA, 1, 1, 1, 1))
  expect_equal(unname(env$lag(d$x, 1:2)[, 2L]), c(NA, NA, 2.5, NA, NA, NA, 6.5, 8.5, NA, NA, 11.5, 12.5, 13.5))
  skip_if_not_installed("plm")
  d <- panel_data(5L, n = 30L, p = 9L)
  f <- y ~ lag(x1, 1:2) + diff(x2) + lead(x2)
  a <- aw_panel(f, d, index = ix)
  g <- f
  environment(g) <- list2env(list(lead = plm::lead), parent = globalenv())
  p <- plm::plm(g, d, index = ix)
  expect_identical(names(coef(a)), names(stats::coef(p)))
  expect_lt(gap(coef(a), stats::coef(p)), 1e-9)
  # The order of the rows does not matter; a pdata.frame brings its own index.
  expect_lt(gap(coef(aw_panel(f, d[sample.int(nrow(d)), ], index = ix)), coef(a)), 1e-9)
  expect_lt(gap(coef(aw_panel(f, plm::pdata.frame(d, index = ix))), coef(a)), 1e-9)
  expect_error(aw_panel(y ~ diff(factor(x1 > 0)), d, index = ix), "numeric variable")
  # zoo's months are twelfths of a year, and lag() goes back by one of them.
  e <- d
  e$yr <- structure(2020 + (d$yr - 2001L) / 12, class = "yearmon")
  expect_lt(gap(coef(aw_panel(f, e, index = ix)), coef(a)), 1e-9)
  # Months: steps of the periods found in the data.
  d$month <- seq(as.Date("2020-01-01"), by = "month", length.out = 9)[d$yr - 2000L]
  expect_lt(gap(coef(aw_panel(f, d, index = c("id", "month"))), coef(a)), 1e-9)
})

# The same resamples, estimated one by one from their rows.
panel_loop <- function(fit, B, estimate) {
  d <- fit$data
  G <- length(d$units)
  rows <- split(seq_along(d$u), d$u)
  t(vapply(seq_len(B), function(b) {
    i <- sample.int(G, replace = TRUE)
    estimate(unlist(rows[i], use.names = FALSE), rep(seq_along(i), lengths(rows[i])))
  }, numeric(length(coef(fit)))))
}

test_that("the bootstrap gives plm's estimates on every resample", {
  skip_if_not_installed("plm")
  worst <- 0
  for (s in c(2L, 5L, 8L, 11L)) {
    d <- panel_data(s, n = 18L)
    f <- panel_formula(d)
    for (m in list(c("individual", "within"), c("individual", "random"), c("individual", "between"), c("individual", "pooling"),
                   c("time", "within"), c("twoways", "within"))) {
      a <- aw_panel(f, d, m[1L], m[2L], ix)
      set.seed(s)
      r <- aw_boot_panel(a, 12L)
      after <- .Random.seed
      set.seed(s)
      want <- panel_loop(a, 12L, function(at, u) {
        e <- d[at, ]
        e$id <- u
        stats::coef(plm::plm(f, e, effect = m[1L], model = m[2L], index = ix))
      })
      expect_identical(.Random.seed, after)
      expect_equal(r$failed, 0L)
      worst <- max(worst, gap(r$replicates, want))
    }
  }
  expect_lt(worst, 1e-9)
})

test_that("the compiled kernels give GNU R's results, balanced or not, more units or more periods", {
  skip_if_no_engines()
  shapes <- list(c(24L, 5L), c(6L, 20L))
  sum_native <- aw_compile(arwad:::aw_panel_sum_kernel, name = "aw_panel_sum")
  re_native <- aw_compile(arwad:::aw_panel_re_kernel, name = "aw_panel_re")
  for (sh in shapes) for (s in 2:3) {
    d <- panel_data(s, n = sh[1L], p = sh[2L], k = 2L)
    for (m in list(c("individual", "within"), c("time", "within"), c("twoways", "within"), c("individual", "random"))) {
      a <- aw_panel(y ~ x1 + x2, d, m[1L], m[2L], ix)
      args <- NULL
      kernel <- if (m[2L] == "random") arwad:::aw_panel_re_kernel else arwad:::aw_panel_sum_kernel
      testthat::with_mocked_bindings({
        set.seed(1)
        arwad:::aw_panel_resample(a, 20L)
      }, aw_panel_unit = function(which, secs) function(...) {
        args <<- list(...)
        kernel(...)
      }, .package = "arwad")
      expect_same_stream(kernel, if (m[2L] == "random") re_native else sum_native, args, paste(c(sh, s, m), collapse = " "), 4L)
    }
  }
  expect_equal(sum(aw_stats(sum_native)$bailouts), 0L)
  expect_equal(sum(aw_stats(re_native)$bailouts), 0L)
  expect_true(all(aw_stats(sum_native)$native, aw_stats(re_native)$native))
  expect_identical(aw_stats(sum_native)$signature, arwad:::aw_engines$aw_panel_sum[2L])
  expect_identical(aw_stats(re_native)$signature, arwad:::aw_engines$aw_panel_re[2L])
})

test_that("resamples on hard data agree with a QR of their rows, and those without an estimate are left out", {
  hard <- list(plain = identity,
               large = function(d) transform(d, x1 = x1 + 1e6, y = y + 1e6),
               scales = function(d) transform(d, x1 = x1 * 1e7, x2 = x2 * 1e-6),
               collinear = function(d) transform(d, x2 = x1 + 1e-3 * x2),
               # So close that the rank of a resample is in doubt: all by QR.
               closer = function(d) transform(d, x2 = x1 + 1e-6 * x2),
               slow = function(d) transform(d, x1 = 1000 * stats::ave(x1, id) + 0.1 * x1),
               demeaned = function(d) transform(d, x1 = x1 - stats::ave(x1, id)),
               # The units' means of x1 are what rounding to five or to nine
               # decimals leaves; the between regression still uses them.
               rounded = function(d) transform(d, x1 = round(x1 - stats::ave(x1, id), 5)),
               finer = function(d) transform(d, x1 = round(x1 - stats::ave(x1, id), 9)),
               rare = function(d) transform(d, x2 = as.numeric(id %in% c("u1", "u2", "u3") & yr > 2002)))
  for (h in names(hard)) {
    d <- hard[[h]](panel_data(3L, n = 22L, p = 7L, k = 2L))
    for (m in list(c("individual", "within"), c("individual", "random"), c("twoways", "within"))) {
      a <- aw_panel(y ~ x1 + x2, d, m[1L], m[2L], ix)
      set.seed(5)
      r <- aw_boot_panel(a, 40L)
      set.seed(5)
      keep <- match(names(coef(a)), colnames(a$data$X))
      want <- panel_loop(a, 40L, function(at, u) {
        tt <- a$data$t[at]
        f <- arwad:::aw_panel_core(a$data$y[at], a$data$X[at, ], u, match(tt, sort(unique(tt))), m[1L], m[2L])
        if (identical(f$keep, keep)) f$b[keep] else rep(NA_real_, length(keep))
      })
      ok <- stats::complete.cases(want)
      expect_identical(stats::complete.cases(r$replicates), ok, label = paste(h, m[1L], m[2L]))
      expect_equal(r$failed, sum(!ok))
      se <- apply(want[ok, , drop = FALSE], 2L, stats::sd)
      expect_lt(max(abs(t(r$replicates[ok, ] - want[ok, ])) / se), 1e-9, label = paste(h, m[1L], m[2L]))
    }
    if (h == "rare") {
      set.seed(5)
      b <- aw_boot_panel(aw_panel(y ~ x1 + x2, d, index = ix), 200L)
      expect_gt(b$failed, 0L)
      expect_output(print(b), "left out: a coefficient had no estimate")
    }
  }
})

test_that("the bootstrap's results: standard errors, intervals, Hausman test", {
  d <- panel_data(6L, n = 60L, p = 6L, k = 2L)
  fe <- aw_panel(y ~ x1 + x2, d, index = ix)
  set.seed(1)
  b <- aw_boot_panel(fe, 2000L, level = 0.9)
  expect_equal(b$se, apply(b$replicates, 2L, stats::sd))
  expect_equal(unname(b$conf.int["x1", ]), unname(stats::quantile(b$replicates[, "x1"], c(0.05, 0.95))))
  # Close to the clustered standard errors, as theory says for many units.
  expect_lt(max(abs(b$se / sqrt(diag(aw_panel_vcov(fe))) - 1)), 0.12)
  expect_equal(summary(fe, vcov = b)$coefficients[, 2L], b$se)
  # The bootstrap Hausman statistic from its definition.
  re <- aw_panel(y ~ x1 + x2, d, model = "random", index = ix)
  set.seed(2)
  h <- aw_hausman(fe, "boot", B = 300L)
  set.seed(2)
  r <- arwad:::aw_panel_resample(re, 300L, both = TRUE)
  set.seed(2)
  expect_equal(unname(r$within), unname(aw_boot_panel(fe, 300L)$replicates), tolerance = 1e-9)
  D <- coef(fe) - coef(re)[-1L]
  expect_equal(unname(h$statistic), sum(D * solve(stats::cov(r$within - r$coef[, -1L]), D)))
  # A session in which nothing random has run yet.
  had <- get0(".Random.seed", globalenv(), inherits = FALSE)
  if (!is.null(had)) on.exit(assign(".Random.seed", had, envir = globalenv()))
  rm(".Random.seed", envir = globalenv())
  expect_equal(nrow(aw_boot_panel(fe, 3L)$replicates), 3L)
})

test_that("data and formulas these models cannot use are refused with a message", {
  d <- panel_data(4L)
  f <- y ~ x1
  expect_error(aw_panel(f, rbind(d, d[3L, ]), index = ix), "more than one row for period")
  expect_error(aw_panel(y ~ x1 | x2, d, index = ix), "a bar in the formula")
  expect_error(aw_panel(y ~ x1 + (1 | id), d, index = ix), "a bar in the formula")
  expect_equal(unname(coef(aw_panel(y ~ I(x1 > 0 | x2 > 0), d, index = ix))), unname(coef(aw_panel(y ~ o, transform(d, o = x1 > 0 | x2 > 0), index = ix))))
  expect_error(aw_panel(y ~ stats::lag(x1), d, index = ix), "without the package's name")
  expect_error(aw_panel(y ~ x1 + offset(x2), d, index = ix), "offset")
  expect_error(aw_panel(y ~ log(x1 - x1), d, index = ix), "infinite values in row")
  expect_error(aw_panel(f, d, "twoways", "random", ix), "factor\\(yr\\)")
  expect_error(aw_panel(y ~ x1 - 1, d, model = "random", index = ix), "need the intercept")
  expect_error(aw_panel(f, d, index = c("id", "month")), "index must name")
  expect_error(aw_panel(y ~ id, d, index = ix), "changes within the units")
  expect_error(aw_panel(y ~ five, transform(d, five = 5), model = "random", index = ix), "no regressor varies")
  expect_error(aw_panel(y ~ yr, d, "time", index = ix), "differs between the units of a period")
  expect_error(aw_panel(f, transform(d, y = as.integer(factor(id))), index = ix), "response does not change within the units")
  expect_error(aw_panel(f, transform(d, id = replace(id, 2, NA)), index = ix), "missing values")
  expect_error(aw_panel(f, transform(d, yr = replace(yr, 2, Inf)), index = ix), "infinite values")
  expect_error(aw_boot_panel(aw_panel(f, d, "time", "random", ix)), "resamples units")
  expect_error(aw_boot_panel(aw_panel(y ~ x1, transform(d, y = 2 * x1), index = ix)), "without error")
  expect_error(aw_hausman(aw_panel(f, d, "twoways", index = ix)), "factor\\(yr\\)")
  # Rows with missing values are left out and counted.
  e <- d
  e$x1[c(2L, 5L)] <- NA
  a <- aw_panel(f, e, index = ix)
  expect_equal(a$nobs, nrow(d) - 2L)
  expect_output(print(a), "2 rows with missing values left out")
})
