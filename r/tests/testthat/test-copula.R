# aw_assess_copula(): docs/adr/0012-gaussian-copula.md.

copula_mobi <- function(data = seminr::mobi, value_mode = seminr::mode_A, reflective = FALSE) {
  first <- if (reflective) seminr::reflective else seminr::composite
  mm <- seminr::constructs(
    first("Image", seminr::multi_items("IMAG", 1:5)),
    seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
    seminr::composite("Value", seminr::multi_items("PERV", 1:2), weights = value_mode),
    seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)),
    seminr::composite("Loyalty", seminr::multi_items("CUSL", 1:3)))
  sm <- seminr::relationships(
    seminr::paths(from = "Image", to = c("Expectation", "Satisfaction", "Loyalty")),
    seminr::paths(from = "Expectation", to = c("Value", "Satisfaction")),
    seminr::paths(from = "Value", to = "Satisfaction"),
    seminr::paths(from = "Satisfaction", to = "Loyalty"))
  suppressMessages(seminr::estimate_pls(data, mm, sm))
}

# n draws of two standard normals with correlation rho.
copula_bvn <- function(n, rho) {
  z1 <- stats::rnorm(n)
  cbind(z1, rho * z1 + sqrt(1 - rho^2) * stats::rnorm(n))
}

test_that("the adjusted ECDF and the copula control functions follow Liengaard et al. (2025)", {
  x <- c(3.1, -0.4, 2.2, 2.2, 7.5, 0.9)
  n <- length(x)
  f <- arwad:::aw_copula_ecdf(x)
  expect_identical(f, 1 / (2 * n) + (n - 1) / n * stats::ecdf(x)(x))
  # (n - 0.5) / n in exact arithmetic (the two computations round 1 ulp apart).
  expect_equal(max(f), (n - 0.5) / n, tolerance = 1e-15)
  # One endogenous regressor: its copula transform over its variance.
  set.seed(1)
  P <- matrix(stats::rexp(200))
  W <- matrix(stats::runif(200) + 0.3 * P[, 1])
  cp <- stats::qnorm(arwad:::aw_copula_ecdf(P[, 1]))
  cw <- stats::qnorm(arwad:::aw_copula_ecdf(W[, 1]))
  g <- rep("", 200)
  expect_identical(drop(arwad:::aw_copula_terms(P, W[, 0, drop = FALSE], g, "")), drop(cp %*% solve(stats::var(cp))))
  # With one exogenous regressor, the paper's closed form (2 x 2 inverse).
  closed <- (cp * stats::var(cw) - cw * stats::cov(cp, cw)) / (stats::var(cp) * stats::var(cw) - stats::cov(cp, cw)^2)
  expect_equal(drop(arwad:::aw_copula_terms(P, W, g, "")), closed, tolerance = 1e-12)
  # Within categories of a discrete regressor: one block of columns each.
  grp <- rep(c("1", "2"), 100)
  C <- arwad:::aw_copula_terms(P, W, grp, c("1", "2"))
  expect_identical(dim(C), c(200L, 2L))
  expect_true(all(C[grp == "1", 2] == 0) && all(C[grp == "2", 1] == 0))
  r <- grp == "2"
  expect_identical(C[r, 2], drop(arwad:::aw_copula_terms(P[r, , drop = FALSE], W[r, , drop = FALSE], rep("", 100), "")))
})

test_that("the copula correction removes the endogeneity bias that OLS keeps (simulation)", {
  # y = 1 + 0.5 P + e, P chi-squared with a Gaussian copula: corr(e, qnorm(F(P))) = 0.5.
  set.seed(20261221)
  b <- t(vapply(seq_len(200), function(r) {
    n <- 800
    z <- copula_bvn(n, 0.5)
    P <- stats::qchisq(stats::pnorm(z[, 1]), df = 3)
    y <- 1 + 0.5 * P + z[, 2]
    S <- cbind(y = y, P = P)
    eq <- list(target = "y", preds = "P", endo = "P", exo = character(0), disc = character(0), levels = "")
    c(ols = stats::.lm.fit(cbind(1, P), y)$coefficients[2], copula = arwad:::aw_copula_fit(S, eq)[1])
  }, numeric(2)))
  expect_gt(abs(mean(b[, 1]) - 0.5), 0.1)
  expect_lt(abs(mean(b[, 2]) - 0.5), 0.02)
})

test_that("the normality tests are nortest's", {
  skip_if_not_installed("nortest")
  set.seed(2)
  # The last sample has a far outlier: log(1 - p) would be -Inf there.
  for (x in list(stats::rnorm(250), stats::runif(80), stats::rt(500, 3), stats::rchisq(300, 4), stats::rexp(250), c(stats::rnorm(200), 60))) {
    m <- arwad:::aw_normality(x)
    cv <- suppressWarnings(nortest::cvm.test(x))
    ad <- suppressWarnings(nortest::ad.test(x))
    # Identical on x86-64; on 64-bit ARM (no long double) the Anderson-Darling
    # sum rounds 1e-14 apart from nortest's. Not a drop-in (ADR-0012): the gate
    # is a relative 1e-12.
    expect_equal(unname(m[c("CvM", "CvM_p", "AD", "AD_p")]), unname(c(cv$statistic, cv$p.value, ad$statistic, ad$p.value)),
                 tolerance = 1e-12)
  }
})

test_that("the bootstrap re-estimates the model on aw_boot_pls()'s resamples, compiled or in R", {
  skip_if_not_installed("seminr")
  m <- copula_mobi()
  endo <- c("Image -> Satisfaction", "Satisfaction -> Loyalty")
  a <- aw_assess_copula(m, endo, nboot = 40, seed = 7)
  p <- arwad:::aw_copula_impl(m, endo, NULL, 40L, 7, 0.05, native = FALSE)
  expect_identical(p$native, FALSE)
  # The engine's kernel, compiled or in R, gives the same draws.
  expect_identical(a$bootstrap, p$bootstrap)
  expect_identical(a$coefficients$Estimate, p$coefficients$Estimate)
  # Resample 3 rebuilt: set.seed(seed + 3), sample.int(n, replace = TRUE),
  # the kernel's weights, scores from the resample's standardized indicators.
  set.seed(7 + 3)
  rows <- sample.int(250L, replace = TRUE)
  spec <- arwad:::aw_pls_spec(m)
  spec$wonly <- 1L
  w <- arwad:::aw_pls_call(arwad:::aw_pls_kernel, spec, matrix(rows))
  blocks <- lapply(seq_along(m$constructs), function(j) which(spec$blk == j))
  S <- arwad:::aw_copula_scores(spec, blocks, m$constructs, rows, w[1, ])
  eqs <- arwad:::aw_copula_equations(m, endo, NULL)
  eqs <- lapply(eqs, function(e) {
    e$levels <- ""
    e
  })
  expect_identical(unname(p$bootstrap[3, ]), unlist(lapply(eqs, function(e) arwad:::aw_copula_fit(S, e)), use.names = FALSE))
  # Reported statistics from the draws.
  B <- a$bootstrap
  cf <- a$coefficients
  expect_identical(cf$Boot_SD, unname(apply(B, 2L, stats::sd)))
  expect_identical(cf$T_Value, cf$Estimate / cf$Boot_SD)
  expect_identical(cf$P_Value, 2 * stats::pt(-abs(cf$T_Value), df = 249L))
  expect_identical(cf[["2.5% CI"]], unname(apply(B, 2L, stats::quantile, probs = 0.025, names = FALSE)))
  g <- cf$Estimate[4]
  expect_equal(a$wald["Satisfaction", "Wald"], g^2 / stats::var(B[, 4]), tolerance = 1e-12)
  # Uncorrected = the PLS path coefficients.
  expect_equal(cf$Uncorrected[1], m$path_coef["Image", "Satisfaction"], tolerance = 1e-12)
  expect_identical(cf$Path, c("Satisfaction <- Image", "Satisfaction <- Expectation", "Satisfaction <- Value",
                              "Satisfaction <- copula(Image)", "Loyalty <- Image", "Loyalty <- Satisfaction",
                              "Loyalty <- copula(Satisfaction)"))
})

test_that("other models: Mode B, a common factor, relationships() input, a discrete regressor", {
  skip_if_not_installed("seminr")
  for (m in list(copula_mobi(value_mode = seminr::mode_B), copula_mobi(reflective = TRUE))) {
    a <- aw_assess_copula(m, seminr::relationships(seminr::paths(from = c("Image", "Value"), to = "Satisfaction")),
                          nboot = 30, seed = 3)
    p <- arwad:::aw_copula_impl(m, c("Image -> Satisfaction", "Value -> Satisfaction"), NULL, 30L, 3, 0.05, native = FALSE)
    expect_identical(a$bootstrap, p$bootstrap)
    expect_identical(a$coefficients$Estimate, p$coefficients$Estimate)
    expect_identical(sum(grepl("copula", a$coefficients$Path)), 2L)
  }
  # A binary control variable: copula terms per category; a resample that
  # lacks a category is left out.
  d <- seminr::mobi
  d$BIN <- as.numeric(d$CUEX1 > 7)
  mm <- seminr::constructs(
    seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
    seminr::composite("Control", seminr::single_item("BIN")),
    seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)))
  m <- suppressMessages(seminr::estimate_pls(d, mm, seminr::relationships(
    seminr::paths(from = c("Image", "Control"), to = "Satisfaction"))))
  a <- aw_assess_copula(m, "Image -> Satisfaction", discrete = "Control", nboot = 30, seed = 4)
  expect_identical(a$coefficients$Path, c("Satisfaction <- Image", "Satisfaction <- Control",
                                          "Satisfaction <- copula(Image)[group 1]", "Satisfaction <- copula(Image)[group 2]"))
  expect_identical(a$wald["Satisfaction", "df"], 2)
})

test_that("arguments are checked", {
  skip_if_not_installed("seminr")
  m <- copula_mobi()
  expect_error(aw_assess_copula(seminr::mobi, "Image -> Satisfaction"), "needs a model estimated", fixed = TRUE)
  expect_error(aw_assess_copula(m, "Image to Satisfaction"), "\"source -> target\"", fixed = TRUE)
  expect_error(aw_assess_copula(m, "Loyalty -> Image"), "Not a path of the structural model: Loyalty -> Image", fixed = TRUE)
  expect_error(aw_assess_copula(m, "Image -> Satisfaction", discrete = "Image"), "cannot be endogenous", fixed = TRUE)
  expect_error(aw_assess_copula(m, "Image -> Satisfaction", nboot = 1), "nboot must be a number >= 2.", fixed = TRUE)
  expect_error(aw_assess_copula(m, "Image -> Satisfaction", alpha = 1), "alpha must be a number between 0 and 1.", fixed = TRUE)
})

test_that("the compiled engine runs the resamples and the caller's random-number state is kept", {
  skip_if_no_engines()
  skip_if_not_installed("seminr")
  m <- copula_mobi()
  endo <- c("Image -> Satisfaction", "Value -> Satisfaction")
  set.seed(99)
  s <- .Random.seed
  before <- utils::capture.output(info <- aw_explain(arwad:::aw_pls_unit()))
  b0 <- sum(info$bailouts)
  a <- aw_assess_copula(m, endo, nboot = 30, seed = 5)
  expect_identical(.Random.seed, s)
  expect_true(a$native)
  utils::capture.output(info <- aw_explain(arwad:::aw_pls_unit()))
  expect_identical(sum(info$bailouts), b0)
  expect_identical(a$bootstrap, arwad:::aw_copula_impl(m, endo, NULL, 30L, 5, 0.05, native = FALSE)$bootstrap)
  # Two copula terms in one equation: the joint Wald test, by hand.
  cp <- which(grepl("copula", a$coefficients$Path))
  g <- a$coefficients$Estimate[cp]
  w <- drop(t(g) %*% solve(stats::cov(a$bootstrap[, cp]), g))
  expect_equal(unname(a$wald["Satisfaction", "Wald"]), w, tolerance = 1e-12)
  expect_identical(unname(a$wald["Satisfaction", c("df", "P_Value")]),
                   c(2, stats::pchisq(unname(a$wald["Satisfaction", "Wald"]), 2, lower.tail = FALSE)))
  # The normality tests of the equation's continuous regressors.
  nt <- a$normality$Satisfaction
  expect_identical(nt$Regressor, c("Image", "Value", "Expectation"))
  expect_identical(nt$Role, c("endogenous", "endogenous", "exogenous"))
  expect_identical(unname(unlist(nt[1, 3:6])), unname(arwad:::aw_normality(m$construct_scores[, "Image"])))
  expect_output(print(a), "Gaussian copula approach (Liengaard et al., 2025): 30 of 30 bootstrap resamples", fixed = TRUE)
})

test_that("interaction terms stay in the equation and the model is re-estimated with seminr", {
  skip_if_not_installed("seminr")
  mm <- seminr::constructs(
    seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
    seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
    seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)),
    seminr::interaction_term(iv = "Image", moderator = "Expectation", method = seminr::two_stage))
  m <- suppressMessages(seminr::estimate_pls(seminr::mobi, mm, seminr::relationships(
    seminr::paths(from = c("Image", "Expectation", "Image*Expectation"), to = "Satisfaction"))))
  a <- aw_assess_copula(m, "Image -> Satisfaction", nboot = 12, seed = 2)
  expect_false(a$native)
  expect_identical(a$coefficients$Path, c("Satisfaction <- Image", "Satisfaction <- Expectation",
                                          "Satisfaction <- Image*Expectation", "Satisfaction <- copula(Image)"))
  expect_identical(a$normality$Satisfaction$Regressor, c("Image", "Expectation"))
  expect_error(aw_assess_copula(m, "Image*Expectation -> Satisfaction", nboot = 12),
               "An interaction term cannot be an endogenous regressor.", fixed = TRUE)
})

test_that("a resample that lacks a category of a discrete regressor is left out", {
  skip_if_not_installed("seminr")
  d <- seminr::mobi
  d$BIN <- 0
  d$BIN[c(3, 90, 180)] <- 1
  mm <- seminr::constructs(
    seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
    seminr::composite("Control", seminr::single_item("BIN")),
    seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)))
  m <- suppressMessages(seminr::estimate_pls(d, mm, seminr::relationships(
    seminr::paths(from = c("Image", "Control"), to = "Satisfaction"))))
  # The category of three cases: a resample with fewer than two distinct of
  # them has no covariance matrix of copula transforms there, and one with
  # none has a constant indicator, left out before the engine sees it (no
  # bailout of the compiled kernel).
  b0 <- if (arwad:::aw_can_run("aw_pls")) {
    utils::capture.output(info <- aw_explain(arwad:::aw_pls_unit()))
    sum(info$bailouts)
  }
  a <- aw_assess_copula(m, "Image -> Satisfaction", discrete = "Control", nboot = 40, seed = 1)
  if (arwad:::aw_can_run("aw_pls")) {
    utils::capture.output(info <- aw_explain(arwad:::aw_pls_unit()))
    expect_identical(sum(info$bailouts), b0)
  }
  expect_lt(a$boots, a$nboot)
  expect_gte(a$boots, 2L)
  expect_identical(sum(stats::complete.cases(a$bootstrap)), a$boots)
})

test_that("discrete and seed are checked", {
  skip_if_not_installed("seminr")
  m <- copula_mobi()
  expect_error(aw_assess_copula(m, "Image -> Satisfaction", discrete = "Nope"),
               "discrete must name predictor constructs of the structural model.", fixed = TRUE)
  expect_error(aw_assess_copula(m, "Image -> Satisfaction", seed = "a"), "seed must be NULL or a number.", fixed = TRUE)
  expect_identical(arwad:::aw_normality(c(1, 1, 1, 1)), c(CvM = NA_real_, CvM_p = NA_real_, AD = NA_real_, AD_p = NA_real_))
})
