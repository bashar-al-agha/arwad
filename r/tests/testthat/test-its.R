# aw_its() (ADR-0021). The estimates are those of nlme::gls(); the simulated series
# must have the covariance matrix of the error model; the p-values follow from both.

its_series <- function(n = 60L, at = 31L, jump = 0, rho = 0.5, seed = 1L) {
  set.seed(seed)
  as.numeric(stats::filter(stats::rnorm(n + 50L), rho, "recursive"))[-(1:50)] + 0.02 * seq_len(n) + jump * (seq_len(n) >= at)
}

test_that("the estimates are those of nlme::gls() with restricted maximum likelihood", {
  skip_if_not_installed("nlme")
  y <- its_series(jump = 2)
  set.seed(1)
  a <- aw_its(y, 31, B = 99, checks = FALSE)
  d <- data.frame(y = y, t = seq_len(60) - 31, level = as.numeric(seq_len(60) >= 31), slope = pmax(seq_len(60) - 31, 0))
  g <- nlme::gls(y ~ t + level + slope, d, correlation = nlme::corAR1(form = ~ 1), control = list(tolerance = 1e-10, msTol = 1e-12))
  expect_equal(a$coefficients$estimate, unname(coef(g)), tolerance = 1e-5)
  expect_equal(a$coefficients$se, unname(sqrt(diag(g$varBeta))), tolerance = 1e-4)
  expect_equal(unname(a$errors$coef), unname(coef(g$modelStruct$corStruct, unconstrained = FALSE)), tolerance = 1e-4)
  # The average effect over the 30 values from the change on, and the last one.
  b <- coef(g)
  w <- rbind(level = c(0, 0, 1, 0), slope = c(0, 0, 0, 1), average = c(0, 0, 1, 14.5), last = c(0, 0, 1, 29))
  expect_equal(a$effects$estimate, as.numeric(w %*% b), tolerance = 1e-5)
  expect_equal(a$effects$se, unname(sqrt(diag(w %*% g$varBeta %*% t(w)))), tolerance = 1e-4)
  expect_equal(as.numeric(a$course[, "expected"])[31:60], as.numeric(b[1] + b[2] * (0:29)), tolerance = 1e-5)
  # Missing values: an autoregression in continuous time.
  y[c(10, 11, 40)] <- NA
  a <- aw_its(y, 31, B = 99, checks = FALSE)
  g <- nlme::gls(y ~ t + level + slope, d[!is.na(y), ], correlation = nlme::corCAR1(form = ~ t), control = list(tolerance = 1e-10, msTol = 1e-12))
  expect_equal(a$coefficients$estimate, unname(coef(g)), tolerance = 1e-4)
  expect_equal(a$coefficients$se, unname(sqrt(diag(g$varBeta))), tolerance = 1e-3)
  expect_identical(a$n, 57L)
})

test_that("the simulated series have the covariance matrix of the error model", {
  for (ord in list(c(1L, 0L, 0L, 0L, 1L), c(2L, 0L, 0L, 0L, 1L), c(1L, 1L, 0L, 0L, 1L), c(0L, 1L, 0L, 0L, 1L), c(1L, 0L, 1L, 0L, 4L))) {
    d <- sum(ord[1:4])
    eta <- c(0.8, -0.4)[seq_len(d)]
    n <- 12L
    # The series are linear in the normal numbers, so unit vectors show the factor.
    L <- unname(arwad:::aw_its_errors(diag(n), eta, ord))
    f <- as.numeric(arwad:::aw_arima_coef(eta, ord))
    ar <- if (ord[3L]) c(f[1L], 0, 0, f[2L], -f[1L] * f[2L]) else f[seq_len(ord[1L])]
    ma <- if (ord[2L]) f[ord[1L] + 1L] else numeric()
    R <- stats::toeplitz(as.numeric(stats::ARMAacf(if (length(ar)) ar else 0, if (length(ma)) ma else 0, n - 1L)))
    V <- L %*% t(L)
    expect_equal(V, R, tolerance = 1e-10)
    # The innovations of a series with variance one.
    z <- arwad:::aw_its_process(eta, ord)
    expect_equal(z$sigma^2, 1 / (1 + sum(stats::ARMAtoMA(z$ar, z$ma, 2000L)^2)), tolerance = 1e-8)
  }
})

test_that("p-values and limits come from the simulated t statistics", {
  y <- its_series(jump = 3)
  set.seed(5)
  a <- aw_its(y, 31, B = 199, checks = FALSE)
  set.seed(5)
  expect_identical(aw_its(y, 31, B = 199, checks = FALSE)$effects, a$effects)
  expect_true(all(a$effects$p.value >= 1 / 200))
  # An interval excludes zero when the p-value is below 5 percent.
  expect_identical(a$effects$lower > 0 | a$effects$upper < 0, a$effects$p.value < 0.05)
  expect_lt(a$p.joint, 0.05)
  expect_match(a$verdict, "^The series changed: from value 31 on, the values were on average")
  expect_identical(a$conclusion, c(change = "average"))
  # The effect does not depend on the units, the level and the trend of the series.
  set.seed(5)
  b <- aw_its(1000 * y - 7 * seq_along(y) + 40, 31, B = 199, checks = FALSE)
  expect_equal(b$effects[c("estimate", "lower", "upper")], 1000 * a$effects[c("estimate", "lower", "upper")], tolerance = 1e-5)
  expect_equal(b$effects$p.value, a$effects$p.value)
})

test_that("an interval excludes zero exactly when p is below the limit", {
  limit <- arwad:::aw_its_limit
  p <- arwad:::aw_its_p
  for (B in c(99L, 199L, 1999L)) for (level in c(0.9, 0.95, 0.99)) {
    d <- as.numeric(seq_len(B))
    t <- c(d, d + 0.5)
    expect_identical(t > limit(d, level), vapply(t, function(v) p(d, v), 0) < round(1 - level, 12))
  }
  # One of 100 is not below 1 percent.
  expect_identical(limit(1:99, 0.99), Inf)
})

test_that("a very short series is analysed as far as possible", {
  set.seed(1)
  a <- aw_its(stats::rnorm(6), 4, slope = FALSE, order = c(0, 0, 0), B = 99)
  expect_identical(nrow(a$checks), 0L)
  expect_identical(nrow(a$without), 6L)
  expect_true(is.finite(a$residuals$p.value))
  out <- utils::capture.output(print(a))
  expect_true(any(grepl("^Without one value", out)))
  expect_false(any(grepl("other models of the errors", out)))
})

test_that("the checks repeat the analysis with other error models and without each value", {
  y <- its_series(n = 40L, at = 21L, jump = 4, rho = 0.3)
  set.seed(1)
  a <- aw_its(y, 21, B = 99)
  expect_identical(a$checks$errors, c("independent", "AR(2)", "MA(1)", "ARMA(1,1)"))
  # Independent errors: ordinary least squares.
  t <- seq_len(40) - 21
  f <- stats::lm(y ~ t + I(t >= 0) + pmax(t, 0))
  expect_equal(a$checks$estimate[1L], sum(coef(f)[3:4] * c(1, 9.5)), tolerance = 1e-8)
  expect_equal(min(a$aicc, a$checks$aicc), 0)
  expect_identical(is.na(a$checks$p.value), a$checks$aicc > 4)
  # Without one value: the same as a missing value.
  expect_identical(nrow(a$without), 40L)
  z <- replace(y, 7, NA)
  expect_equal(a$without$estimate[7L], aw_its(z, 21, B = 99, checks = FALSE)$effects["average", "estimate"], tolerance = 1e-4)
  expect_identical(a$conclusion[["change"]], "average")
  expect_identical(a$conclusion[["date"]], "same")
  expect_match(a$verdict, "The conclusion is the same with the . other error models|the evidence is not strong")
  expect_output(print(a), "Without one value: ")
  expect_gt(a$stable$p.value, 0)
  # The likelihoods behind both comparisons.
  skip_if_not_installed("nlme")
  d <- function(at) data.frame(y = y, t = seq_len(40) - at, level = as.numeric(seq_len(40) >= at), slope = pmax(seq_len(40) - at, 0))
  g <- function(at, cor, method) nlme::gls(y ~ t + level + slope, d(at), correlation = cor, method = method, control = list(tolerance = 1e-10, msTol = 1e-12))
  ar1 <- function() nlme::corAR1(form = ~ 1)
  aicc <- function(f, k) -2 * as.numeric(stats::logLik(f)) + 2 * (k + 1) * 36 / (36 - k - 2)
  expect_equal(a$checks$aicc[1L] - a$aicc, aicc(g(21, NULL, "REML"), 0) - aicc(g(21, ar1(), "REML"), 1), tolerance = 1e-5)
  lik <- vapply(a$dates$at, function(at) as.numeric(stats::logLik(g(at, ar1(), "ML"))), 0)
  expect_equal(a$dates$lost, 2 * (max(lik) - lik), tolerance = 1e-4)
  expect_identical(a$dates$supported, a$dates$lost <= 7.35)
})

test_that("a change at another time and a bend in the earlier course are noticed", {
  # The flow of the Nile changed near 1898 (Cobb, 1978); 1905 is a wrong date.
  set.seed(1)
  a <- aw_its(Nile, 1905, slope = FALSE, B = 199)
  expect_identical(a$conclusion[c("change", "date")], c(change = "average", date = "other"))
  expect_match(a$verdict, "the series itself places the change at another time: 1897 to 1900 fit, 1905 does not. Something else may be the cause.", fixed = TRUE)
  expect_output(print(a), "Supported by the series [(]95%[)]: 1897 to 1900")
  # A large bend looks like autocorrelation when the errors are those of a line.
  for (size in c(5, 10)) {
    bend <- size * c(abs(1:40 - 20) / 20, rep(1, 20)) + its_series(rho = 0)
    set.seed(1)
    b <- aw_its(bend, 41, B = 199)
    expect_lt(b$stable$p.value, 0.05)
    expect_lt(abs(b$stable$at - 21), 5)
    expect_match(b$verdict, "The earlier course is not a line")
  }
})

test_that("the verdict follows the p-values", {
  set.seed(1)
  a <- aw_its(its_series(), 31, B = 99, checks = FALSE)
  say <- function(average, joint, level = 0.5) {
    a$effects["average", "p.value"] <- average
    a$effects["level", "p.value"] <- level
    a$p.joint <- joint
    v <- arwad:::aw_its_verdict(a)
    paste0(paste(v$conclusion, collapse = "/"), ": ", v$verdict)
  }
  expect_match(say(0.04, 0.2), "^average: The series changed: from value 31 on, the values were on average")
  # The second test, of level and slope together, counts below 0.01 only.
  expect_match(say(0.2, 0.004), "^any: The series changed at value 31 [(]level and slope together: p = 0.004[)][.] The average effect")
  expect_match(say(0.2, 0.004, 0.01), "At first the values were")
  expect_match(say(0.2, 0.03), "^none: No effect is shown.*hint at a change [(]p = 0.03[)]; as a second test this counts from p < 0.01 on")
  expect_match(say(0.2, 0.3), "^none: No effect is shown.*chance can explain.*[)][.] The analysis would often miss an effect smaller than")

  # The checks: two error models that fit, one that does not, and two values.
  e <- a$effects["average", ]
  a$checks <- data.frame(errors = c("A", "B", "C"), aicc = c(0, 3, 9), estimate = e$estimate, p.value = c(0.01, 0.2, 0.9), p.joint = c(0.001, 0.3, 0.9),
                         order = I(list(c(2L, 0L, 0L, 0L), c(0L, 1L, 0L, 0L), c(0L, 0L, 0L, 0L))))
  a$aicc <- 1
  a$without <- data.frame(estimate = c(e$estimate, NA, e$estimate), p.value = c(0.06, NA, 0.01), p.joint = c(0.0501, NA, 0.01))
  a$residuals <- list(p.value = 0.5, lag = 10)
  a$dates <- data.frame(at = 30:33, lost = c(9, 0, 5, 9), supported = c(FALSE, TRUE, TRUE, FALSE))
  expect_match(say(0.04, 0.2), "^average/weaker/same: .*With other choices the estimate stays between .*: chance can explain the change with errors B [(]p = 0.2[)], and without value 1 [(]p = 0.06[)][.] The series itself places the change at value 31 to value 32[.]$")
  expect_match(say(0.2, 0.004), "^any/weaker/same: .*The evidence is not strong: as a second test this counts from p < 0.01 on, but p is larger with errors B [(]p = 0.3[)], and without value 1 [(]p = 0.0501[)][.]")
  expect_match(say(0.2, 0.3), "^none/weaker: .*close to the limit: the change would count with errors A [(]level and slope together: p = 0.001[)], and without value 3 [(]p = 0.01[)][.]$")
  a$checks$estimate[2L] <- e$upper + 1
  expect_match(say(0.04, 0.2), "^average/no/same: .*But the conclusion depends on the choices: it is another one with errors B [(]")
  a$checks$p.value[2L] <- a$without$p.value[1L] <- 0.03
  expect_match(say(0.04, 0.2), "^average/yes/same: .*The conclusion is the same with the 2 other error models that fit about as well and without any single value, but the size of the effect depends on the choices")
  # The date and the errors.
  a$dates$supported <- c(TRUE, FALSE, TRUE, FALSE)
  expect_match(say(0.04, 0.2), "^average/yes/other: .*at another time: value 30, value 32 fit, value 31 does not[.] Something else may be the cause[.]$")
  a$dates$supported <- TRUE
  expect_match(say(0.04, 0.2), "^average/yes/unclear: .*When it changed cannot be told from the series itself[.]$")
  a$aicc <- 4.1
  expect_match(say(0.04, 0.2), "Errors A fit clearly better: use `order = c[(]2, 0, 0[)]`[.]$")
  a$aicc <- 0
  a$residuals$p.value <- 0.01
  expect_match(say(0.04, 0.2), "Autocorrelation is left in the residuals [(]p = 0.01[)]: try a larger `order`[.]$")
})

test_that("a season, regressors and percent", {
  set.seed(1)
  a <- aw_its(Seatbelts[, "drivers"], c(1983, 2), log = TRUE, B = 99, checks = FALSE)
  expect_identical(a$harmonics, 6L)
  expect_match(a$verdict, "from February 1983 on, the values were on average 1[0-9][.][0-9]% lower")
  expect_output(print(a), "192 values, change at February 1983")
  # Six harmonics are the twelve months.
  M <- stats::model.matrix(~ factor(stats::cycle(Seatbelts)))[, -1L]
  b <- aw_its(Seatbelts[, "drivers"], c(1983, 2), M, log = TRUE, harmonics = 0, B = 99, checks = FALSE)
  expect_equal(a$effects$estimate, b$effects$estimate, tolerance = 1e-5)
  expect_identical(nrow(a$course), 192L)
  expect_equal(stats::tsp(a$course), stats::tsp(Seatbelts))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot(a))
  one <- aw_its(Nile, 1899, slope = FALSE, B = 99, checks = FALSE)
  expect_identical(rownames(one$effects), "level")
  expect_null(one$p.joint)
})

test_that("wrong arguments are explained", {
  y <- its_series()
  expect_error(aw_its(y, 1), "within the series")
  expect_error(aw_its(y, 30.5), "between two periods")
  expect_error(aw_its(y, 59), "2 after it")
  expect_error(aw_its(-abs(y), 31, log = TRUE), "positive values")
  expect_error(aw_its(y, 31, harmonics = 2), "no time series with a season")
  expect_error(aw_its(y, 31, order = c(1, 1, 0)), "no differences")
  expect_error(aw_its(y, 31, B = 10), "at least 99")
  expect_error(aw_its(y, 31, B = 99, level = 0.99), "too few for the level 0.99: take at least 100")
  expect_error(aw_its(y, 31, level = 95), "between 0 and 1")
  expect_error(aw_its(y, 31, xreg = seq_along(y)), "linearly dependent")
  expect_error(aw_its(y[1:7], 4), "leave out")
  expect_error(aw_its(rep(3, 60), 31), "nothing to test")
})
