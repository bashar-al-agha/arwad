# aw_garch() (ADR-0022). The native code must agree with the model written out in R
# (helper-garch.R), the estimates with those of other programs.

test_that("the likelihood is that of the model written out in R", {
  skip_if_no_toolchain()
  set.seed(1)
  n <- 200L
  y <- as.numeric(garch_returns())[seq_len(n)]
  X2 <- cbind(rep(0:1, c(100, 101)), rnorm(n + 1L))
  now <- seq_len(n)
  one <- c(1L, 1L)
  worst <- c(loglik = 0, series = 0, scores = 0, scale = 0)
  for (type in 1:3) for (pq in list(one, c(2L, 1L), c(1L, 2L), c(1L, 0L))) for (am in list(c(0L, 0L), one, c(2L, 1L))) for (st in 0:1) {
    spec <- as.integer(c(type, pq, am, sample(0:2, 1), st, sample(0:1, 1)))
    X <- X2[, seq_len(sample(0:2, 1)), drop = FALSE]
    V <- X2[, seq_len(sample(0:1, 1)), drop = FALSE]
    falls <- runif(1, 0.3, 0.7)
    at <- arwad:::aw_garch_at(spec, ncol(X), ncol(V), falls)
    K <- max(unlist(at))
    x <- c(rnorm(1, 0, 0.1), rnorm(ncol(X), 0, 0.1), rnorm(sum(am), 0, 0.3), if (spec[6]) 0.05, rnorm(1, 0, 0.3), rnorm(ncol(V), 0, 0.2),
           if (type < 3) rnorm(pq[1] * type, -1, 0.5) else c(rnorm(pq[1], 0, 0.05), rnorm(pq[1], 0.1, 0.03)), rnorm(pq[2], 1, 0.3), if (st) rnorm(1, 1.5, 0.5))
    d <- list(y = c(y, 0), X = X, V = V, n = n, falls = falls)
    r <- arwad:::aw_garch_run(d, spec, matrix(x, 1), searches = 0L, steps = 0L, more = 1L)
    if (!is.finite(r[1])) next
    theta <- r[6 + seq_len(K)]
    plain <- function(theta) garch_plain(theta, y, X[now, , drop = FALSE], V[now, , drop = FALSE], spec, at)
    want <- plain(theta)
    s <- arwad:::aw_garch_series(d, spec, x)
    worst["loglik"] <- max(worst["loglik"], abs(-n * r[1] / sum(want$loglik) - 1))
    worst["series"] <- max(worst["series"], abs(s[, 1] - want$e), abs(s[, 2] / want$h - 1))
    worst["scale"] <- max(worst["scale"], abs(arwad:::aw_garch_theta(x, spec, at) - theta), abs(arwad:::aw_garch_free(theta, spec, at) - x))
    j <- sample(K, 2)
    for (k in j) {
      h <- replace(numeric(K), k, 1e-6)
      worst["scores"] <- max(worst["scores"], abs(s[, 2 + k] - (plain(theta + h)$loglik - plain(theta - h)$loglik) / 2e-6) / (1 + abs(s[, 2 + k])))
    }
  }
  expect_lt(worst[["loglik"]], 1e-9)
  expect_lt(worst[["series"]], 1e-9)
  expect_lt(worst[["scale"]], 1e-9)
  expect_lt(worst[["scores"]], 1e-5)
})

test_that("the gradient and the second derivatives are those of the scores", {
  skip_if_no_toolchain()
  y <- as.numeric(garch_returns("SMI"))[1:400]
  half <- matrix(as.numeric(1:401 > 200))
  for (spec in list(c(1L, 1L, 1L, 0L, 0L, 0L, 0L, 1L), c(2L, 2L, 1L, 1L, 1L, 1L, 1L, 1L), c(1L, 1L, 2L, 0L, 1L, 2L, 1L, 0L))) {
    d <- list(y = c(y, 0), X = half, V = half, n = 400L, falls = 0.5)
    at <- arwad:::aw_garch_at(spec, 1L, 1L)
    K <- max(unlist(at))
    x <- c(0.05, 0.02, rep(0.1, sum(spec[4:5])), if (spec[6]) 0.03, 0.1, 0.1, rep(-1, spec[2] * spec[1]), rep(1, spec[3]), if (spec[7]) 1.5)
    r <- arwad:::aw_garch_run(d, spec, matrix(x, 1), searches = 0L, steps = 0L, more = 2L)
    t <- r[6 + seq_len(K)]
    total <- function(t) colSums(arwad:::aw_garch_series(d, spec, arwad:::aw_garch_free(t, spec, at))[, 2 + seq_len(K)])
    H <- vapply(seq_len(K), function(j) {
      h <- replace(numeric(K), j, 1e-4)
      -(total(t + h) - total(t - h)) / 2e-4
    }, numeric(K))
    got <- matrix(r[6 + 2 * K + seq_len(K^2)], K)
    B <- matrix(r[6 + 2 * K + K^2 + seq_len(K^2)], K)
    size <- outer(sqrt(diag(B)), sqrt(diag(B)))
    expect_lt(max(abs(got - (H + t(H)) / 2) / size), 1e-4)
    expect_equal(B, crossprod(arwad:::aw_garch_series(d, spec, x)[, 2 + seq_len(K)]), tolerance = 1e-9)
  }
})

test_that("estimates and robust standard errors are those of tsgarch", {
  skip_if_no_toolchain()
  # tsgarch 1.0.5 on the same returns, with init = "unconditional" and vcov type "QMLE".
  want <- list(
    list("garch", "normal", -2594.796877, c(0.06535105115, 0.04754326469, 0.06841681743, 0.88761081880), c(0.02197138180, 0.03166320284, 0.02041258546, 0.03810054599)),
    list("garch", "t", -2495.268421, c(0.07640501335, 0.02163044676, 0.07902219112, 0.90358530210, 6.03837456100), c(0.01857132026, 0.01046496573, 0.01803325687, 0.02417943124, 1.03715829900)),
    list("gjr", "normal", -2592.769818, c(0.05837108202, 0.05396019672, 0.04427506665, 0.04349779264, 0.88271477240), c(0.02215885712, 0.03379075625, 0.01706249117, 0.03212087682, 0.03724664231)),
    list("gjr", "t", -2492.545426, c(0.06934563404, 0.02808018154, 0.05595116252, 0.05878390973, 0.89042901040, 6.15309596200), c(0.01912596441, 0.01387798704, 0.01352957720, 0.03591829473, 0.02809562755, 1.09637035800)),
    list("egarch", "normal", -2589.306466, c(0.058894683700, 0.003155971584, -0.024241693070, 0.061599031350, 0.988556588500), NULL),
    list("egarch", "t", -2487.623168, c(0.072079496450, -0.001056132447, -0.030335806880, 0.129949835100, 0.983516810700, 6.081770596000), NULL))
  for (w in want) {
    a <- aw_garch(garch_returns(), w[[1]], dist = w[[2]], B = 0, checks = FALSE)
    label <- paste(w[[1]], w[[2]])
    expect_equal(a$loglik, w[[3]], tolerance = 1e-9, label = label)
    # The likelihood of EGARCH has a kink wherever a shock is zero. Its second derivatives
    # count these kinks here, not in tsgarch, so the standard errors differ.
    expect_equal(unname(coef(a)), w[[4]], tolerance = if (w[[1]] == "egarch") 1e-3 else 1e-5, label = label)
    if (!is.null(w[[5]])) {
      expect_equal(unname(sqrt(diag(vcov(a)))), w[[5]], tolerance = 1e-5, label = label)
      expect_lt(abs(a$model$gradient), 1e-6)
    }
  }
  expect_identical(names(coef(a)), c("mu", "omega", "alpha1", "gamma1", "beta1", "shape"))
})

test_that("the unit of the data does not matter", {
  skip_if_no_toolchain()
  y <- garch_returns("SMI")
  half <- cbind(half = as.numeric(seq_along(y) > 900))
  for (model in c("gjr", "egarch")) {
    a <- aw_garch(y, model, dist = "t", in.mean = "sd", xreg = half, vreg = half, B = 0, checks = FALSE)
    b <- aw_garch(y / 1e4, model, dist = "t", in.mean = "sd", xreg = half, vreg = half, B = 0, checks = FALSE)
    expect_equal(b$loglik, a$loglik + length(y) * log(1e4), tolerance = 1e-9)
    free <- c("archm", "variance:half", "alpha1", "gamma1", "beta1", "shape")
    expect_equal(b$estimates[free, ], a$estimates[free, ], tolerance = 1e-4)
    expect_equal(coef(b)[c("mu", "half")] * 1e4, coef(a)[c("mu", "half")], tolerance = 1e-3)
    expect_equal(as.numeric(b$sd) * 1e4, as.numeric(a$sd), tolerance = 1e-4)
    expect_equal(b$persistence, a$persistence, tolerance = 1e-4)
  }
})

test_that("simulated series, filtered again, give the shocks back", {
  set.seed(2)
  n <- 300L
  X <- matrix(rnorm(n))
  V <- matrix(rep(0:1, each = n / 2))
  Z <- rnorm(n)
  for (model in c("garch", "gjr", "egarch")) for (in.mean in c("no", "sd", "variance")) {
    spec <- arwad:::aw_garch_spec(model, c(1, 1), c(1, 1), in.mean, "normal")
    at <- arwad:::aw_garch_at(spec, 1L, 1L)
    theta <- c(0.1, 0.3, 0.4, -0.2, if (in.mean != "no") 0.05, if (model == "egarch") 0.02 else 0.1, 0.3, if (model == "egarch") -0.05 else 0.1, if (model != "garch") 0.1, 0.7)
    y <- garch_series(theta, Z, model, X, V, in.mean, c(1, 1))
    expect_equal(garch_plain(theta, y, X, V, spec, at)$z[201:300], Z[201:300], tolerance = 1e-8, label = paste(model, in.mean))
  }
})

test_that("the estimates without an effect are those of the model without it", {
  skip_if_no_toolchain()
  y <- as.numeric(garch_returns("SMI"))
  n <- length(y)
  half <- matrix(as.numeric(seq_len(n) > n / 2), dimnames = list(NULL, "half"))
  S <- function(model, in.mean = "no", order = c(1, 1)) arwad:::aw_garch_spec(model, order, c(0, 0), in.mean, "t")
  check <- function(spec, without, X = garch_none(n), V = garch_none(n), k = 1L) {
    m <- arwad:::aw_garch_model(y, X, V, spec)
    r <- arwad:::aw_garch_without(m, k, arwad:::aw_garch_metric(m))
    w <- arwad:::aw_garch_model(y, if (k == 2L) garch_none(n) else X, garch_none(n), without)
    expect_equal(r$loglik, w$loglik, tolerance = 1e-8)
    expect_lt(abs(arwad:::aw_garch_focus(r$t, spec, m$at, names(m$coef))$value[[length(m$coef) + k]]), 1e-9)
    expect_gt(m$loglik, r$loglik)
  }
  check(S("gjr"), S("garch"))
  check(S("gjr", order = c(2, 1)), S("garch", order = c(2, 1)))
  check(S("garch", "sd"), S("garch"))
  check(S("garch"), S("garch"), V = half)
  check(S("egarch"), S("egarch"), V = half, k = 2L)
  check(S("gjr"), S("gjr"), X = half, k = 2L)
})

test_that("the share of falls counts in the persistence of GJR models", {
  skip_if_no_toolchain()
  set.seed(3)
  e <- rnorm(4000)
  expect_equal(arwad:::aw_garch_falls(e), 0.5, tolerance = 0.05)
  # Of the squares of a standardised chi-squared variable with 4 degrees of freedom 32%
  # come from values below the mean.
  z <- (rchisq(20000, 4) - 4) / sqrt(8)
  expect_equal(arwad:::aw_garch_falls(z), mean(z^2 * (z < 0)), tolerance = 0.05)
  expect_equal(arwad:::aw_garch_falls(cbind(z[1:500], e[1:500])), c(arwad:::aw_garch_falls(z[1:500]), arwad:::aw_garch_falls(e[1:500])))
  # The terms of the mean hide the shape of the shocks; without them it is there again.
  u <- as.numeric(stats::filter(z + 0.3 * c(0, z[-20000]), 0.8, "recursive"))
  expect_gt(arwad:::aw_garch_falls(u), 0.4)
  expect_equal(arwad:::aw_garch_falls(u, 0.8, 0.3), mean(z^2 * (z < 0)), tolerance = 0.05)
  b <- aw_garch(u[1:2000], "gjr", mean = c(1, 1), B = 0, checks = FALSE)
  expect_equal(b$falls, mean(z^2 * (z < 0)), tolerance = 0.1)
  a <- aw_garch(garch_returns("SMI"), "gjr", dist = "t", B = 0, checks = FALSE)
  cf <- coef(a)
  expect_equal(a$persistence[["estimate"]], cf[["alpha1"]] + a$falls * cf[["gamma1"]] + cf[["beta1"]], tolerance = 1e-9)
  expect_gt(a$falls, 0.5)
  # Valid parameters whose alpha + gamma / 2 + beta is above one.
  y <- garch_series(c(0, 0.05, 0.02, 0.2, 0.9), z[1:5000], "gjr")[-(1:200)]
  a <- aw_garch(y, "gjr", B = 0, checks = FALSE)
  expect_equal(unname(coef(a)[3:5]), c(0.02, 0.2, 0.9), tolerance = 0.05)
  expect_gt(sum(coef(a)[3:5] * c(1, 0.5, 1)), 1)
  expect_lt(a$persistence[["estimate"]], 0.995)
})

test_that("a false peak of the likelihood of EGARCH is no estimate", {
  skip_if_no_toolchain()
  # The highest value that nlminb() finds from 40 starts (research/garch/false-peaks.R): a
  # change of one variance grows 70,000 times in the later ones.
  set.seed(3)
  y <- garch_series(c(0, 0.05, 0.1, 0.85), (stats::rchisq(700, 4) - 4) / sqrt(8))[-(1:200)]
  x <- (y - mean(y)) / stats::sd(y)
  spec <- arwad:::aw_garch_spec("egarch", c(1, 1), c(0, 0), "no", "normal")
  at <- arwad:::aw_garch_at(spec, 0L, 0L)
  value <- function(theta) sum(garch_plain(theta, x, garch_none(500), garch_none(500), spec, at)$loglik)
  peak <- c(0.0601661828019, -0.00100331789092, 0.0651803806556, -0.124506559791, 0.970856835466)
  a <- aw_garch(y, "egarch", B = 0, checks = FALSE)
  here <- a$loglik + 500 * log(stats::sd(y))
  expect_gt(value(peak), here + 5)
  # An estimate would not mind the fifth digit.
  expect_lt(value(signif(peak, 4)), here - 5)
  expect_equal(value(signif(a$model$t, 4)), here, tolerance = 1e-5)
  d <- list(y = c(x, 0), X = garch_none(501), V = garch_none(501), n = 500L, falls = 0.5)
  expect_identical(arwad:::aw_garch_run(d, spec, matrix(arwad:::aw_garch_free(peak, spec, at), 1L), searches = 0L)[1L], Inf)
  expect_length(a$model$edge, 0L)
  expect_false(anyNA(a$estimates$se))
})

test_that("p-values, limits and verdict fit together", {
  skip_if_no_toolchain()
  y <- garch_returns("SMI")
  set.seed(5)
  a <- aw_garch(y, "gjr", dist = "t", B = 99, checks = FALSE)
  set.seed(5)
  expect_identical(aw_garch(y, "gjr", dist = "t", B = 99, checks = FALSE)$estimates, a$estimates)
  expect_identical(row.names(a$effects), "asymmetry")
  expect_lt(a$effects$p.value, 0.05)
  expect_equal(unlist(a$estimates["gamma1", ]), unlist(a$effects["asymmetry", ]))
  expect_true(all(is.na(a$estimates[c("omega", "alpha1", "beta1", "shape"), "p.value"])))
  expect_true(all(a$estimates$lower <= a$estimates$estimate & a$estimates$estimate <= a$estimates$upper))
  expect_gte(min(a$estimates[c("omega", "alpha1", "beta1"), "lower"]), 0)
  expect_match(a$verdict[1L], "^Volatility clusters: calm and restless times alternate [(]p = 0.002[)]")
  expect_match(a$verdict[2L], "The persistence is 0.88.* half of the effect of a shock on the variance is gone after [56] periods")
  expect_match(a$verdict[3L], "^A fall raises the variance more than a rise of the same size")
  expect_output(print(a), "GJR-GARCH(1,1) of y, 1,859 values, Student's t", fixed = TRUE)
  expect_output(print(a), "limits and p-values from 99 simulated series", fixed = TRUE)
  # An interval excludes zero exactly when the p-value is below 5 percent.
  half <- cbind(half = rep(0:1, each = 250))
  set.seed(6)
  for (i in 1:6) {
    y <- garch_series(c(0.05, 0.1 * i, 0.05, 0.2 * i, 0.1, 0.8), stats::rnorm(500), X = half, V = half)
    b <- aw_garch(y, xreg = half, vreg = half, B = 99, checks = FALSE)
    expect_identical(row.names(b$effects), c("variance:half", "half"))
    expect_identical(b$effects$lower > 0 | b$effects$upper < 0, b$effects$p.value < 0.05)
  }
  expect_error(aw_garch(y, B = 10), "too few for the level 0.95", fixed = TRUE)
})

test_that("without simulated series the limits are those of the normal distribution", {
  skip_if_no_toolchain()
  a <- aw_garch(garch_returns("CAC"), "gjr", dist = "t", in.mean = "sd", B = 0, vcov = "opg", level = 0.9)
  e <- a$estimates
  expect_equal(e["mu", "upper"], e["mu", "estimate"] + stats::qnorm(0.95) * e["mu", "se"])
  expect_equal(e["archm", "p.value"], 2 * stats::pnorm(-abs(e["archm", "estimate"] / e["archm", "se"])))
  expect_equal(e$se, unname(sqrt(diag(vcov(a, "opg")))))
  expect_false(isTRUE(all.equal(vcov(a, "opg"), vcov(a, "hessian"))))
  expect_output(print(a), "standard errors from the scores;\nlimits and p-values from the normal distribution", fixed = TRUE)
  expect_output(print(a), "risk as variance")
})

test_that("estimates at an edge have limits, but no standard error", {
  skip_if_no_toolchain()
  # Independent shocks to which the variance does not react.
  set.seed(2)
  a <- aw_garch(stats::rnorm(500), "gjr", B = 99, checks = FALSE)
  expect_true("constant" %in% a$model$edge)
  expect_true(all(is.na(a$persistence)))
  expect_identical(a$effects$p.value, 1)
  expect_true(is.na(a$estimates["alpha1", "se"]))
  expect_gt(a$estimates["alpha1", "upper"], 0)
  expect_false(anyNA(a$estimates[c("mu", "omega"), c("se", "lower", "upper")]))
  # Student's t for normal shocks.
  set.seed(8)
  b <- aw_garch(garch_series(c(0, 0.05, 0.1, 0.85), stats::rnorm(1200))[-(1:200)], dist = "t", B = 99, checks = FALSE)
  if ("normal" %in% b$model$edge) {
    expect_true(is.na(b$estimates["shape", "se"]))
    expect_identical(b$estimates["shape", "upper"], Inf)
  }
  expect_gt(b$estimates["shape", "lower"], 5)
  expect_false(anyNA(b$estimates["alpha1", ][1:4]))
})

test_that("the residual tests notice what is left", {
  skip_if_no_toolchain()
  set.seed(9)
  z <- stats::rnorm(1500)
  y <- garch_series(c(0, 0.05, 0.1, 0.85), z)
  ok <- aw_garch(y, B = 0, checks = FALSE)
  expect_gt(min(ok$tests[c("autocorrelation", "volatility")]), 0.01)
  expect_lt(ok$tests[["clusters"]], 0.01)
  a <- aw_garch(as.numeric(stats::filter(y, 0.3, "recursive")), B = 0, checks = FALSE)
  expect_lt(a$tests[["autocorrelation"]], 1e-6)
  expect_match(a$verdict, "there is still autocorrelation (p < 0.001): try mean = c(1, 0)", fixed = TRUE, all = FALSE)
  # A variance that reacts after five periods.
  v <- numeric(1500)
  e <- z
  for (t in 6:1500) e[t] <- z[t] * sqrt(0.4 + 0.6 * e[t - 5]^2)
  a <- aw_garch(e, order = c(1, 0), B = 0, checks = FALSE)
  expect_lt(a$tests[["volatility"]], 1e-6)
  expect_match(a$verdict, "clusters of volatility (p < 0.001): try order = c(1, 1)", fixed = TRUE, all = FALSE)
  # Without clusters there is no word about the persistence.
  a <- aw_garch(z, B = 0, checks = FALSE)
  expect_gt(a$tests[["clusters"]], 0.05)
  expect_match(a$verdict[1L], "It is not shown that volatility clusters (p = ", fixed = TRUE)
  expect_false(any(grepl("persistence", a$verdict)))
})

test_that("the checks repeat the analysis with other choices", {
  skip_if_no_toolchain()
  y <- garch_returns("SMI")[1:900]
  set.seed(10)
  a <- aw_garch(y, "gjr", dist = "t", B = 99)
  expect_identical(row.names(a$checks), c("normal distribution", "order (2, 1)", "order (1, 2)", "mean AR(1)", "EGARCH", "without the 3 largest shocks"))
  k <- c(a$aic, a$checks$aic)
  expect_equal(min(k, na.rm = TRUE), 0)
  b <- aw_garch(y, "gjr", B = 0, checks = FALSE)
  expect_equal(a$checks["normal distribution", "aic"] - a$aic, stats::AIC(b) - stats::AIC(a), tolerance = 1e-6)
  expect_equal(a$repeated$asymmetry["normal distribution", "estimate"], b$effects$estimate, tolerance = 1e-4)
  expect_identical(is.na(a$repeated$asymmetry$p.value), !a$checks$counts)
  b <- aw_garch(y, "egarch", dist = "t", B = 0, checks = FALSE)
  expect_equal(a$repeated$asymmetry["EGARCH", "estimate"], b$effects$estimate, tolerance = 1e-3)
  # The three largest shocks get a dummy each.
  big <- order(-abs(a$standardised))[1:3]
  D <- vapply(big, function(i) as.numeric(seq_along(y) == i), numeric(900))
  colnames(D) <- paste0("d", 1:3)
  b <- aw_garch(y, "gjr", dist = "t", xreg = D, B = 0, checks = FALSE)
  expect_equal(a$repeated$asymmetry["without the 3 largest shocks", "estimate"], b$effects["asymmetry", "estimate"], tolerance = 1e-3)
  b <- aw_garch(y[1:450], "gjr", dist = "t", B = 0, checks = FALSE)
  expect_equal(a$halves["asymmetry", "first"], b$effects$estimate, tolerance = 1e-4)
  expect_true(a$conclusion$holds[["asymmetry"]] %in% c("yes", "weaker", "no"))
  expect_output(print(a), "The same with other choices")
  expect_output(print(a), "first half")
})

test_that("a conclusion holds, has weaker evidence, or depends on the choices", {
  one <- function(estimate, p, se = 0.05) data.frame(estimate = estimate, se = se, lower = estimate - 2 * se, upper = estimate + 2 * se, p.value = p)
  what <- c("Student's t", "EGARCH", "without the 3 largest shocks")
  say <- function(main, others) {
    x <- list(effects = main, repeated = list(asymmetry = `row.names<-`(others, what[seq_len(nrow(others))])))
    row.names(x$effects) <- "asymmetry"
    arwad:::aw_garch_holds(x, "asymmetry", 0.05)
  }
  a <- say(one(0.2, 0.01), rbind(one(0.18, 0.02), one(0.05, 0.01), one(0.21, 0.01)))
  expect_identical(a, c(yes = "This is the same with the 2 other models that fit about as well and without the 3 largest shocks."))
  a <- say(one(0.2, 0.01), rbind(one(0.18, 0.02), one(0.05, 0.2), one(0.15, 0.08)))
  expect_identical(a, c(weaker = "The evidence is not strong: chance can explain it with EGARCH (p = 0.2), without the 3 largest shocks (p = 0.08)."))
  # Another scale (EGARCH) is not another conclusion; an estimate outside of the limits is.
  a <- say(one(0.2, 0.01), rbind(one(0.02, 0.6), one(0.05, 0.01), one(0.15, 0.01)))
  expect_identical(a, c(no = "But the conclusion depends on the choices: it is another one with Student's t (p = 0.6)."))
  a <- say(one(0.02, 0.6), rbind(one(0.05, 0.3), one(0.1, 0.04)))
  expect_identical(a, c(weaker = "But there would be an effect with EGARCH (p = 0.04)."))
  a <- say(one(0.02, 0.6), one(0.05, NA))
  expect_identical(names(a), "unknown")
  # With skewed shocks the normal distribution counts, although it fits worse.
  others <- rbind(one(0.18, 0.02), one(0.05, 0.01), one(0.21, 0.01))
  row.names(others) <- replace(what, 1L, "normal distribution")
  x <- list(effects = one(0.2, 0.01), repeated = list(asymmetry = others), skewed = TRUE)
  row.names(x$effects) <- "asymmetry"
  expect_identical(arwad:::aw_garch_holds(x, "asymmetry", 0.05), c(yes = "This is the same with the normal distribution, with the other model that fits about as well and without the 3 largest shocks."))
})

test_that("Student's t is not trusted with skewed shocks", {
  skip_if_no_toolchain()
  set.seed(13)
  y <- garch_series(c(0, 0.02, 0.03, 0.1, 0.9), (stats::rchisq(2300, 4) - 4) / sqrt(8), "gjr")[-(1:300)]
  a <- aw_garch(y, "gjr", dist = "t", B = 0)
  b <- aw_garch(y, "gjr", B = 0)
  expect_true(a$skewed)
  expect_false(b$skewed)
  # It fits better, but its estimate of the asymmetry (0.1) is too high.
  expect_lt(stats::AIC(a), stats::AIC(b) - 100)
  expect_gt(coef(a)[["gamma1"]], coef(b)[["gamma1"]] + 0.02)
  expect_match(a$verdict, "The shocks are skewed, but Student's t is symmetric", fixed = TRUE, all = FALSE)
  expect_true(a$checks["normal distribution", "counts"])
  expect_gt(a$checks["normal distribution", "aic"], 4)
  expect_false("Student's t" %in% row.names(b$checks))
  expect_false(any(grepl("fits clearly better (Student", b$verdict, fixed = TRUE)))
  # Shares are a little skewed, too little to matter.
  expect_false(aw_garch(garch_returns("SMI"), "gjr", dist = "t", B = 0, checks = FALSE)$skewed)
})

test_that("the verdict names an unclear peak", {
  skip_if_no_toolchain()
  a <- aw_garch(garch_returns("SMI")[1:500], "egarch", B = 0, checks = FALSE)
  a$model$edge <- "no peak"
  expect_match(arwad:::aw_garch_verdict(a)$verdict, "^The likelihood has no clear peak for this model and this series, .*Take a simpler model, for example model = \"gjr\", or a longer series.$")
})

test_that("special cases end with a sentence, not with an error", {
  skip_if_no_toolchain()
  # So few values that no other model can be estimated.
  set.seed(1)
  a <- aw_garch(rnorm(25), vreg = cbind(v = rnorm(25)), B = 0)
  expect_identical(sum(a$checks$counts), 0L)
  expect_identical(a$conclusion$holds, c("variance:v" = "unknown"))
  expect_match(a$verdict, "No other choice could be checked.", fixed = TRUE, all = FALSE)
  expect_output(print(a), "The same with other choices")
  # The same variable in the mean and in the variance.
  set.seed(2)
  y <- garch_series(c(0, 0.05, 0.1, 0.8), rnorm(600))
  half <- cbind(policy = rep(0:1, each = 300))
  a <- aw_garch(y, xreg = half, vreg = half, B = 0)
  expect_identical(row.names(a$effects), c("variance:policy", "policy"))
  expect_false(identical(a$repeated$policy, a$repeated$`variance:policy`))
  out <- utils::capture.output(print(a))
  expect_match(out, "persistence variance:policy +p$", all = FALSE)
  expect_match(out, "^ +policy +p$", all = FALSE)
  expect_match(a$verdict, "changes the volatility", fixed = TRUE, all = FALSE)
  expect_match(a$verdict, "changes the mean", fixed = TRUE, all = FALSE)
  # At a persistence of one there is no long-run variance on which a regressor could act.
  a <- aw_garch(y, "egarch", vreg = half, B = 0, checks = FALSE)
  m <- a$model
  f <- function(beta) arwad:::aw_garch_focus(replace(m$t, m$at$beta, beta), m$spec, m$at, names(coef(a)))
  k <- which(names(f(0.9)$value) == "effect:variance:policy")
  expect_equal(f(0.9)$value[[k]], 10 * m$t[[m$at$zeta]])
  expect_identical(f(1)$value[[k]], NA_real_)
  a$effects["variance:policy", ] <- NA
  expect_match(arwad:::aw_garch_verdict(a)$verdict, "The effect of `policy` on the long-run variance cannot be given, because the persistence is at its limit of 1.", fixed = TRUE, all = FALSE)
  expect_identical(vapply(c(NA, log(1.5), -log(2), 60), arwad:::aw_garch_percent, ""), c("unknown", "+50%", "-50%", "more than +10000%"))
  # A test that cannot be calculated has found nothing.
  last <- function(x) utils::tail(arwad:::aw_garch_verdict(x)$verdict, 1L)
  a$tests[] <- c(0.5, 0.5, NA)
  expect_identical(last(a), "The standardised residuals have no autocorrelation left.")
  a$tests[2:3] <- NA
  expect_identical(last(a), "What is left in the standardised residuals could not be tested.")
  # Five lags of the shocks leave enough for the tests of the residuals.
  expect_no_warning(b <- aw_garch(y, order = c(5, 0), B = 0, checks = FALSE))
  expect_false(anyNA(b$tests))
})

test_that("the usual functions work", {
  skip_if_no_toolchain()
  y <- garch_returns("FTSE")
  a <- aw_garch(y, mean = c(1, 0), B = 0, checks = FALSE)
  expect_equal(stats::AIC(a), 2 * 5 - 2 * a$loglik)
  expect_equal(stats::BIC(a), 5 * log(1859) - 2 * a$loglik)
  expect_identical(stats::nobs(a), 1859L)
  expect_equal(stats::tsp(stats::sigma(a)), stats::tsp(y))
  expect_equal(as.numeric(stats::fitted(a) + stats::residuals(a)), as.numeric(y))
  expect_equal(stats::residuals(a, standardized = TRUE) * stats::sigma(a), stats::residuals(a))
  expect_equal(unname(stats::confint(a)["mu", ]), unlist(a$estimates["mu", c("lower", "upper")], use.names = FALSE))
  expect_identical(colnames(stats::confint(a)), c("2.5 %", "97.5 %"))
  expect_error(stats::confint(a, level = 0.9), "estimate it again with `level = 0.9`", fixed = TRUE)
  # Dates of a zoo or xts series are kept.
  z <- structure(as.numeric(y)[1:400], index = as.Date("2020-01-01") + 1:400, class = "zoo")
  b <- aw_garch(z, B = 0, checks = FALSE)
  expect_identical(class(b$sd), "zoo")
  expect_identical(attr(b$residuals, "index"), attr(z, "index"))
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit(unlink(f))
  expect_identical(plot(a), a)
  expect_no_error(plot(b))
  grDevices::dev.off()
})

test_that("forecasts are those of rugarch", {
  skip_if_no_toolchain()
  # ugarchforecast() of rugarch 1.5.6 with these parameters, five days ahead.
  want <- list(
    garch = list(c(1.222024334, 1.180681636, 1.142194472, 1.106411944, 1.073188078), c(0.18394577660, 0.11346521970, 0.09179936553, 0.08481488172, 0.08226975442)),
    gjr = list(c(1.633747629, 1.599682292, 1.566985778, 1.535616412, 1.505533360), c(0.19152215240, 0.12164780580, 0.10023596360, 0.09338120263, 0.09091132952)),
    egarch = list(c(1.501140341, 1.478331067, 1.456983357, 1.436988636, 1.418247868), c(0.18907604160, 0.11928259180, 0.09805445827, 0.09141421007, 0.08916728857)))
  y <- as.numeric(garch_returns())
  for (model in names(want)) {
    e <- model == "egarch"
    theta <- c(mu = 0.06, ar1 = 0.3, ma1 = -0.25, archm = 0.02, omega = if (e) 0.01 else 0.05, alpha1 = if (e) -0.05 else 0.05, if (model != "garch") c(gamma1 = 0.08), beta1 = if (e) 0.95 else 0.85, shape = 7)
    a <- aw_garch(y, model, mean = c(1, 1), in.mean = "sd", dist = "t", presample = FALSE, B = 0, checks = FALSE)
    # The same model with other parameters.
    s <- garch_plain(theta, y, garch_none(1859), garch_none(1859), a$model$spec, a$model$at)
    a$model$coef <- theta
    a$model$at$falls <- 0.5
    a$residuals <- s$e
    a$sd <- sqrt(s$h)
    p <- predict(a, 5)$forecasts
    expect_equal(p$sd, want[[model]][[1L]], tolerance = 1e-8, label = model)
    expect_equal(p$mean, want[[model]][[2L]], tolerance = 1e-8, label = model)
  }
})

test_that("one period ahead the forecast is that of the likelihood", {
  skip_if_no_toolchain()
  y <- garch_returns("CAC")
  x <- cbind(half = as.numeric(seq_along(y) > 900))
  for (model in c("gjr", "egarch")) {
    a <- aw_garch(y[-1859], model, mean = c(1, 1), dist = "t", xreg = x[-1859, , drop = FALSE], vreg = x[-1859, , drop = FALSE], B = 0, checks = FALSE)
    p <- predict(a, 1, x[1859, , drop = FALSE], x[1859, , drop = FALSE], level = 0.9)$forecasts
    f <- garch_plain(coef(a), as.numeric(y), x, x, a$model$spec, a$model$at)
    expect_equal(p$sd, sqrt(f$h[1859]), tolerance = 2e-3)
    expect_equal(p$mean, as.numeric(y)[1859] - f$e[1859], tolerance = 1e-3)
    nu <- coef(a)[["shape"]]
    expect_equal(p$upper, p$mean + stats::qt(0.95, nu) * sqrt((nu - 2) / nu) * p$sd)
  }
  expect_error(predict(a, 3), "give their values for the 3 periods in `newxreg`", fixed = TRUE)
  # In the long run the variance returns to its level.
  b <- aw_garch(y, "gjr", B = 0, checks = FALSE)
  expect_equal(predict(b, 5000)$forecasts$sd[5000]^2, coef(b)[["omega"]] / (1 - b$persistence[["estimate"]]), tolerance = 1e-4)
  expect_output(print(predict(b, 2)), "Forecasts of y, GJR-GARCH(1,1)", fixed = TRUE)
})

test_that("aw_garch_check() replays the past", {
  skip_if_no_toolchain()
  y <- as.numeric(garch_returns())[1:800]
  a <- aw_garch(y, dist = "t", B = 0, checks = FALSE)
  k <- aw_garch_check(a, first = 600, every = 50)
  expect_identical(k$forecasts, 200L)
  # The model estimated from the first 600 values alone.
  b <- aw_garch(y[1:600], dist = "t", B = 0, checks = FALSE)
  p <- predict(b, 1)$forecasts
  expect_equal(k$sd[1L], p$sd, tolerance = 1e-4)
  expect_equal(k$error[1L], y[601] - p$mean, tolerance = 1e-4)
  h <- (k$sd / stats::sd(y))^2
  model <- log(h) + (k$error / k$sd)^2
  expect_equal(k$loss[["model"]], mean(model))
  mean2 <- vapply(600:799, function(t) mean((y[1:t] - mean(y[1:t]))^2), 0) / stats::var(y)
  constant <- log(mean2) + (y[601:800] - vapply(600:799, function(t) mean(y[1:t]), 0))^2 / stats::var(y) / mean2
  expect_equal(k$loss[["constant"]], mean(constant), tolerance = 1e-9)
  expect_equal(k$p.value[["constant"]], arwad:::aw_dm_test(model - constant, 1L)$p)
  n5 <- round(200 * k$risk$below[2L])
  expect_equal(k$risk$p.value[2L], stats::binom.test(n5, 200, 0.05)$p.value)
  expect_output(print(k), "200 times one period ahead, the first after 600 of 800 values; estimated anew every 50 periods", fixed = TRUE)
  # What comes later changes nothing in earlier forecasts.
  both <- lapply(list(y, replace(y, 701:800, 3 * rev(y[701:800]))), function(y) {
    aw_garch_check(aw_garch(y, "gjr", mean = c(1, 0), dist = "t", xreg = cbind(x = sin(1:800)), B = 0, checks = FALSE), first = 600, every = 50)
  })
  expect_equal(both[[1L]]$sd[1:100], both[[2L]]$sd[1:100], tolerance = 1e-4)
  expect_equal(both[[1L]]$error[1:100], both[[2L]]$error[1:100], tolerance = 1e-4)
  expect_gt(max(abs(both[[1L]]$sd - both[[2L]]$sd)), 0.1)
  expect_match(k$verdict[1L], "^The forecasts of the volatility are ")
  expect_error(aw_garch_check(a, first = 780), "it needs 50", fixed = TRUE)
  expect_error(aw_garch_check(lm(y ~ 1)), "must be a model of aw_garch()", fixed = TRUE)
  # Normal limits for a series with extreme values.
  set.seed(11)
  e <- garch_series(c(0, 0.05, 0.05, 0.9), stats::rt(3000, 3) / sqrt(3))
  k <- aw_garch_check(aw_garch(e, B = 0, checks = FALSE), every = 100)
  if (k$risk$p.value[1L] < 0.05 && k$risk$below[1L] > 0.01) expect_match(k$verdict, "use dist = \"t\"", fixed = TRUE, all = FALSE)
})

test_that("wrong input is named", {
  y <- as.numeric(garch_returns())[1:300]
  expect_error(aw_garch(replace(y, 5, NA)), "missing values (at 5)", fixed = TRUE)
  expect_error(aw_garch(rep(1, 100)), "does not vary")
  expect_error(aw_garch(y[1:20]), "The model has 4 parameters for 20 values", fixed = TRUE)
  expect_error(aw_garch(y, order = c(0, 1)), "`order` must have two whole numbers, the first at least 1, none above 5.", fixed = TRUE)
  expect_error(aw_garch(y, mean = 1), "`mean` must have two whole numbers", fixed = TRUE)
  expect_error(aw_garch(y, vreg = 1:3), "`vreg`", fixed = TRUE)
  expect_error(aw_garch(y, xreg = rep(2, 300)), "Regressors without variation")
  expect_error(aw_garch(y, xreg = cbind(alpha1 = 1:300)), "`alpha1` is the name of a result of this function", fixed = TRUE)
  expect_error(aw_garch(y, vreg = cbind(a = 1:300, b = 2 * (1:300))), "linearly dependent")
  expect_error(aw_garch(y, level = 2), "level")
  expect_error(aw_garch(y, searches = 0), "`searches` must be one whole number of at least 1.", fixed = TRUE)
  skip_if_no_toolchain()
  expect_warning(aw_garch(EuStockMarkets[1:300, "DAX"], B = 0, checks = FALSE), "looks like prices")
})
