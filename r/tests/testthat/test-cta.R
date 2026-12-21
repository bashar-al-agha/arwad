# aw_assess_cta(): docs/adr/0011-cta-pls.md.

cta_mobi <- function(data = seminr::mobi, mode_value = seminr::mode_A, reflective = FALSE) {
  first <- if (reflective) seminr::reflective else seminr::composite
  mm <- seminr::constructs(
    first("Image", seminr::multi_items("IMAG", 1:5)),
    seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
    seminr::composite("Value", seminr::multi_items("PERV", 1:2), weights = mode_value),
    if (reflective) seminr::reflective("Satisfaction", seminr::multi_items("CUSA", 1:3))
    else seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)),
    seminr::composite("Loyalty", seminr::multi_items("CUSL", 1:3)))
  sm <- seminr::relationships(
    seminr::paths(from = "Image", to = c("Expectation", "Satisfaction", "Loyalty")),
    seminr::paths(from = "Expectation", to = c("Value", "Satisfaction")),
    seminr::paths(from = "Value", to = "Satisfaction"),
    seminr::paths(from = "Satisfaction", to = "Loyalty"))
  suppressMessages(seminr::estimate_pls(data, mm, sm))
}

# A higher-order construct of four lower-order ones, with two outcomes.
cta_hoc <- function(data = seminr::mobi, ...) {
  mm <- seminr::constructs(
    seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
    seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
    seminr::composite("Quality", seminr::multi_items("PERQ", 1:7)),
    seminr::composite("Value", seminr::multi_items("PERV", 1:2)),
    seminr::higher_composite("HOC", c("Image", "Expectation", "Quality", "Value"), method = seminr::two_stage),
    seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)),
    seminr::composite("Loyalty", seminr::multi_items("CUSL", 1:3)))
  sm <- seminr::relationships(
    seminr::paths(from = "HOC", to = c("Satisfaction", "Loyalty")),
    seminr::paths(from = "Satisfaction", to = "Loyalty"))
  suppressMessages(seminr::estimate_pls(data, mm, sm, ...))
}

# A call's value, messages, warnings or error, and the random-number state
# after it.
cta_run <- function(f) {
  set.seed(20261221)
  msg <- character()
  w <- character()
  v <- tryCatch(withCallingHandlers(f(),
    message = function(c) {
      msg <<- c(msg, conditionMessage(c))
      invokeRestart("muffleMessage")
    },
    warning = function(c) {
      w <<- c(w, conditionMessage(c))
      invokeRestart("muffleWarning")
    }), error = function(e) structure(conditionMessage(e), class = "cta_error"))
  list(value = v, messages = msg, warnings = w, seed = get(".Random.seed", envir = globalenv()))
}

# seminrExtras 1.0.4's classification of the constructs (decision 6 of the
# ADR), with which Arwad's result is seminrExtras' bit for bit.
cta_compat <- function(m, constructs = NULL, nboot = 5000, seed = 123, alpha = 0.05, correction = "BH",
                       borrow = TRUE, native = TRUE) {
  arwad:::aw_cta_impl(m, constructs, nboot, seed, alpha, correction, borrow, native = native, compat = TRUE)
}

cta_unit_info <- function() {
  utils::capture.output(info <- aw_explain(arwad:::aw_cta_unit()))
  info
}

test_that("aw_assess_cta() is seminrExtras::assess_cta() bit for bit on the test models", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras")
  fits <- c(aw_pls_fit_models(), aw_pls_fit_interaction_models())
  before <- cta_unit_info()
  plain <- 0L
  for (k in seq_along(fits)) {
    m <- fits[[k]]
    alpha <- c(0.05, 0.1, 0.01)[k %% 3L + 1L]
    correction <- c("BH", "bonferroni", "none")[(k %/% 3L) %% 3L + 1L]
    borrow <- k %% 5L != 0L
    r <- cta_run(function() seminrExtras::assess_cta(m, nboot = 25, seed = k, alpha = alpha,
                                                     correction = correction, borrow = borrow))
    a <- cta_run(function() cta_compat(m, nboot = 25, seed = k, alpha = alpha, correction = correction,
                                       borrow = borrow))
    expect_identical(a, r, label = names(fits)[k])
    # Without common-factor constructs the exported function is the reference.
    if (!"C" %in% m$mmMatrix[, "type"]) {
      plain <- plain + 1L
      expect_identical(cta_run(function() aw_assess_cta(m, nboot = 25, seed = k, alpha = alpha,
                                                        correction = correction, borrow = borrow)),
                       r, label = names(fits)[k])
    }
  }
  expect_gte(plain, 100L)
  after <- cta_unit_info()
  expect_gt(sum(after$calls), sum(before$calls))
  expect_identical(sum(after$bailouts), sum(before$bailouts))
  expect_true(all(after$native))
})

test_that("aw_assess_cta() is seminrExtras::assess_cta() in edge cases", {
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras")
  m <- cta_mobi()
  same <- function(...) {
    expect_identical(cta_run(function() aw_assess_cta(m, ...)),
                     cta_run(function() seminrExtras::assess_cta(m, ...)))
  }
  same(nboot = 200, seed = 1)
  # A p-value equal to alpha is significant (seed 123, 100 replicates).
  same(nboot = 100, alpha = 0.1, correction = "none")
  same(nboot = 77, alpha = 0.123, correction = "bonferroni")
  same(nboot = 40, alpha = 1 / 3)
  # Fewer than 10 replicates leave the bootstrap columns NA.
  for (nb in list(0, 1, 9, 10, 10.5, 12L)) same(nboot = nb)
  same(nboot = 20, borrow = FALSE)
  same(nboot = 20, borrow = 1)
  same(nboot = 20, constructs = c("Image", "Value", "Image"))
  same(nboot = 20, constructs = c("Value", "Value"))
  same(nboot = 20, constructs = c("Nope", "Zip", "Image"))
  same(nboot = 20, constructs = "Nope")
  same(nboot = 20, constructs = character(0))
  same(nboot = 20, borrow = FALSE, constructs = "Value")
  same(nboot = 20, correction = "bonf")
  same(nboot = 20, correction = "holm")
  # Fewer than 200 cases: a note; missing values replaced by seminr.
  m <- cta_mobi(seminr::mobi[1:150, ])
  same(nboot = 20)
  d <- seminr::mobi
  d$IMAG1[c(3, 10, 50)] <- NA
  d$CUSA2[c(7, 99)] <- NA
  m <- cta_mobi(d)
  same(nboot = 20)
  # Mode B neighbours: a construct with two indicators borrows from any
  # construct, one with three only from Mode A ones.
  m <- cta_mobi(mode_value = seminr::mode_B)
  same(nboot = 20)
  # Tetrads exactly 0: a nearly constant item makes some replicates' tetrads
  # 0, which count on both sides of the p-value; with items (A, B, A, B) one
  # tetrad is 0 in every replicate (p = 2, T NA).
  d <- seminr::mobi
  d$X4 <- 0
  d$X4[c(5, 77)] <- 1
  d$IMAG1b <- d$IMAG1
  d$IMAG2b <- d$IMAG2
  mm <- seminr::constructs(seminr::composite("A", c("IMAG1", "IMAG2", "IMAG3", "X4")),
                           seminr::composite("D", c("IMAG1", "IMAG2", "IMAG1b", "IMAG2b")),
                           seminr::composite("B", seminr::multi_items("CUSA", 1:3)))
  m <- suppressMessages(seminr::estimate_pls(d, mm, seminr::relationships(seminr::paths(from = c("A", "D"), to = "B"))))
  same(nboot = 40, seed = 1)
  same(nboot = 40, seed = 1, correction = "none")
  zero <- cta_run(function() aw_assess_cta(m, nboot = 20, constructs = "D"))$value$tetrad_details$D
  expect_identical(zero$P_Value[2], 2)
  expect_identical(zero$T_Value[2], NA_real_)
  # Interaction terms: excluded, listed last among the skipped constructs,
  # also when they are all that is asked for or come first.
  mm <- seminr::constructs(
    seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
    seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
    seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)),
    seminr::interaction_term(iv = "Image", moderator = "Expectation", method = seminr::two_stage))
  m <- suppressMessages(seminr::estimate_pls(seminr::mobi[1:150, ], mm, seminr::relationships(
    seminr::paths(from = c("Image", "Expectation", "Image*Expectation"), to = "Satisfaction"))))
  same(nboot = 20)
  same(nboot = 20, constructs = "Image*Expectation")
  same(nboot = 20, constructs = c("Image*Expectation", "Nope", "Satisfaction"), borrow = FALSE)
  same(nboot = 20, constructs = "Nope")
})

test_that("higher-order constructs re-estimate the model in every replicate, as in seminrExtras", {
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras")
  # The Mode A higher-order construct is labelled as Arwad classifies it.
  relabel <- function(run) {
    cr <- run$value$construct_results
    cr$Mode[cr$Mode == "Mode A (reflective) [HOC]"] <- "Mode B (formative) [HOC]"
    run$value$construct_results <- cr
    run
  }
  m <- cta_hoc()
  r <- cta_run(function() seminrExtras::assess_cta(m, nboot = 20, seed = 5))
  a <- cta_run(function() aw_assess_cta(m, nboot = 20, seed = 5))
  expect_identical(a$value$construct_results$Mode[a$value$construct_results$Construct == "HOC"],
                   "Mode A (reflective) [HOC]")
  expect_identical(relabel(a), r)
  expect_identical(cta_run(function() cta_compat(m, nboot = 20, seed = 5)), r)
  # Only the higher-order construct; with the model's own settings.
  m <- cta_hoc(inner_weights = seminr::path_factorial, maxIt = 50, stopCriterion = 5)
  expect_identical(relabel(cta_run(function() aw_assess_cta(m, nboot = 15, constructs = "HOC"))),
                   cta_run(function() seminrExtras::assess_cta(m, nboot = 15, constructs = "HOC")))
  # Missing values (each replicate re-estimates with mean replacement).
  d <- seminr::mobi
  d$IMAG1[c(3, 10, 50)] <- NA
  d$CUSA2[c(7, 99)] <- NA
  m <- cta_hoc(d)
  expect_identical(relabel(cta_run(function() aw_assess_cta(m, nboot = 15, seed = 6))),
                   cta_run(function() seminrExtras::assess_cta(m, nboot = 15, seed = 6)))
  # Two higher-order constructs; a construct whose only neighbour is one
  # (higher-order constructs are never donors).
  mm <- seminr::constructs(
    seminr::composite("I1", seminr::multi_items("IMAG", 1:2)), seminr::composite("I2", seminr::multi_items("IMAG", 3:5)),
    seminr::composite("E", seminr::multi_items("CUEX", 1:3)), seminr::composite("V", seminr::multi_items("PERV", 1:2)),
    seminr::composite("Q1", seminr::multi_items("PERQ", 1:2)), seminr::composite("Q2", seminr::multi_items("PERQ", 3:4)),
    seminr::composite("Q3", seminr::multi_items("PERQ", 5:7)), seminr::composite("S", seminr::multi_items("CUSA", 1:3)),
    seminr::higher_composite("H1", c("I1", "I2", "E", "V"), method = seminr::two_stage),
    seminr::higher_composite("H2", c("Q1", "Q2", "Q3", "S"), method = seminr::two_stage),
    seminr::composite("L", seminr::multi_items("CUSL", 1:2)))
  m <- suppressMessages(seminr::estimate_pls(seminr::mobi, mm, seminr::relationships(
    seminr::paths(from = "H1", to = c("H2", "L")), seminr::paths(from = "H2", to = "L"))))
  expect_identical(relabel(cta_run(function() aw_assess_cta(m, nboot = 12, seed = 4))),
                   cta_run(function() seminrExtras::assess_cta(m, nboot = 12, seed = 4)))
  # A nearly constant indicator: seminr cannot estimate some replicates
  # (zero variance), which are left out, here 5 of 100.
  d <- seminr::mobi
  d$PERV2 <- 0
  d$PERV2[c(5, 77, 190)] <- 1
  m <- cta_hoc(d)
  a <- cta_run(function() aw_assess_cta(m, nboot = 100, constructs = c("HOC", "Image"), seed = 3))
  expect_identical(a$value$tetrad_details$HOC$P_Value[1], 82 / 95)
  expect_identical(relabel(a), cta_run(function() seminrExtras::assess_cta(m, nboot = 100,
                                                                         constructs = c("HOC", "Image"), seed = 3)))
  # With one non-zero value most replicates fail; under 10 usable ones the
  # bootstrap columns are NA.
  d$PERV2[c(77, 190)] <- 0
  m <- cta_hoc(d)
  a <- cta_run(function() aw_assess_cta(m, nboot = 14, constructs = "HOC", seed = 2))
  expect_identical(relabel(a), cta_run(function() seminrExtras::assess_cta(m, nboot = 14, constructs = "HOC", seed = 2)))
  # Seed 2: 8 of the 14 replicates fail.
  expect_true(all(is.na(a$value$tetrad_details$HOC$Boot_SD)))
  expect_false(any(a$value$tetrad_details$HOC$Significant))
})

test_that("common factors and Mode A higher-order constructs count as reflective (decision 6)", {
  skip_if_not_installed("seminr")
  m <- cta_mobi(reflective = TRUE)
  a <- cta_run(function() aw_assess_cta(m, nboot = 30, seed = 9))
  cr <- a$value$construct_results
  expect_identical(cr$Construct, c("Image", "Expectation", "Value", "Satisfaction", "Loyalty"))
  expect_identical(cr$Mode, c("Reflective (common factor)", "Mode A (reflective) [borrowed from Image]",
                              "Mode A (reflective) [borrowed from Satisfaction]",
                              "Reflective (common factor) [borrowed from Image]",
                              "Mode A (reflective) [borrowed from Image]"))
  expect_identical(a$value$skipped, character(0))
  expect_identical(a$value$borrowing$Satisfaction,
                   list(donor = "Image", donor_mode = "C", vanishing_pattern = "all", n_vanishing = 2L))
  # seminrExtras' classification: the common factors are formative, so the
  # one with three indicators is skipped, Expectation borrows from Value (its
  # only Mode A neighbour) and Loyalty finds no donor. The bootstrap draws are
  # the same, and so are the tables of the item sets both test.
  b <- cta_run(function() cta_compat(m, nboot = 30, seed = 9))
  expect_identical(b$value$construct_results$Mode[1:2], c("Mode B (formative)", "Mode A (reflective) [borrowed from Value]"))
  expect_identical(b$value$skipped, c("Satisfaction", "Loyalty"))
  expect_identical(b$seed, a$seed)
  expect_identical(a$value$tetrad_details[c("Image", "Value")], b$value$tetrad_details[c("Image", "Value")])
  skip_if_not_installed("seminrExtras")
  expect_identical(b, cta_run(function() seminrExtras::assess_cta(m, nboot = 30, seed = 9)))
  # A common factor with two indicators borrows (here from Satisfaction);
  # seminrExtras skips it.
  mm <- seminr::constructs(
    seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
    seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
    seminr::reflective("Value", seminr::multi_items("PERV", 1:2)),
    seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)),
    seminr::composite("Loyalty", seminr::multi_items("CUSL", 1:3)))
  m <- suppressMessages(seminr::estimate_pls(seminr::mobi, mm, seminr::relationships(
    seminr::paths(from = "Image", to = c("Expectation", "Satisfaction", "Loyalty")),
    seminr::paths(from = "Expectation", to = c("Value", "Satisfaction")),
    seminr::paths(from = "Value", to = "Satisfaction"),
    seminr::paths(from = "Satisfaction", to = "Loyalty"))))
  a <- cta_run(function() aw_assess_cta(m, nboot = 20, constructs = "Value"))
  expect_identical(a$value$construct_results$Mode, "Reflective (common factor) [borrowed from Satisfaction]")
  b <- cta_run(function() seminrExtras::assess_cta(m, nboot = 20, constructs = "Value"))
  expect_identical(b$value$skipped, "Value")
  expect_identical(b, cta_run(function() cta_compat(m, nboot = 20, constructs = "Value")))
  # A Mode B higher-order construct is formative in both.
  mm <- seminr::constructs(
    seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
    seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
    seminr::composite("Quality", seminr::multi_items("PERQ", 1:7)),
    seminr::composite("Value", seminr::multi_items("PERV", 1:2)),
    seminr::higher_composite("HOC", c("Image", "Expectation", "Quality", "Value"), method = seminr::two_stage,
                             weights = seminr::mode_B),
    seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)))
  m <- suppressMessages(seminr::estimate_pls(seminr::mobi, mm, seminr::relationships(
    seminr::paths(from = "HOC", to = "Satisfaction"))))
  a <- cta_run(function() aw_assess_cta(m, nboot = 12, constructs = "HOC"))
  expect_identical(a$value$construct_results$Mode, "Mode B (formative) [HOC]")
  expect_identical(a, cta_run(function() seminrExtras::assess_cta(m, nboot = 12, constructs = "HOC")))
})

test_that("the compiled and plain paths give the same result", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  fits <- c(aw_pls_fit_models(), aw_pls_fit_interaction_models())
  for (k in seq(1L, length(fits), by = 4L)) {
    m <- fits[[k]]
    expect_identical(cta_run(function() cta_compat(m, nboot = 30, seed = k, native = TRUE)),
                     cta_run(function() cta_compat(m, nboot = 30, seed = k, native = FALSE)),
                     label = names(fits)[k])
  }
})

test_that("the formulas and the random-number contract", {
  skip_if_not_installed("seminr")
  m <- cta_mobi()
  a <- cta_run(function() suppressMessages(aw_assess_cta(m, nboot = 60, seed = 77, constructs = c("Image", "Value"))))
  # set.seed(seed), then one sample.int(N, N, TRUE) per replicate.
  set.seed(77)
  rows <- lapply(1:60, function(b) sample.int(250L, 250L, TRUE))
  expect_identical(a$seed, .Random.seed)
  X <- as.matrix(m$data)
  tet <- function(S, g, h, i, j) S[g, h] * S[i, j] - S[g, i] * S[h, j]
  # Image, the four first items: s(1,2)s(3,4) - s(1,3)s(2,4) and s(1,2)s(3,4) - s(1,4)s(2,3).
  im <- c("IMAG1", "IMAG2", "IMAG3", "IMAG4")
  b1 <- vapply(rows, function(r) tet(cov(X[r, im]), 1, 2, 3, 4), 1)
  b2 <- vapply(rows, function(r) {
    S <- cov(X[r, im])
    S[1, 2] * S[3, 4] - S[1, 4] * S[2, 3]
  }, 1)
  d <- a$value$tetrad_details$Image
  expect_identical(d$Tetrad[1:2], c("s(IMAG1,IMAG2)s(IMAG3,IMAG4) - s(IMAG1,IMAG3)s(IMAG2,IMAG4)",
                                    "s(IMAG1,IMAG2)s(IMAG3,IMAG4) - s(IMAG1,IMAG4)s(IMAG2,IMAG3)"))
  expect_identical(d$Estimate[1], tet(cov(X[, im]), 1, 2, 3, 4))
  expect_identical(d$Boot_Mean[1:2], c(mean(b1), mean(b2)))
  expect_identical(d$Boot_SD[1:2], c(sd(b1), sd(b2)))
  expect_identical(d$T_Value[1], d$Estimate[1] / sd(b1))
  expect_identical(d[["2.5% CI"]][1], unname(quantile(b1, 0.025)))
  expect_identical(d[["97.5% CI"]][2], unname(quantile(b2, 0.975)))
  expect_identical(d$P_Value[1:2], c(2 * min(mean(b1 >= 0), mean(b1 <= 0)), 2 * min(mean(b2 >= 0), mean(b2 <= 0))))
  expect_identical(d$Adj_P, p.adjust(d$P_Value, "BH"))
  expect_identical(nrow(d), 10L)
  # Value borrows Satisfaction's first two items; only tau_1342 vanishes.
  v <- a$value$tetrad_details$Value
  expect_identical(v$Tetrad, "s(PERV1,CUSA1)s(PERV2,CUSA2) - s(PERV1,CUSA2)s(PERV2,CUSA1)")
  vi <- c("PERV1", "PERV2", "CUSA1", "CUSA2")
  S <- cov(X[, vi])
  expect_identical(v$Estimate, S[1, 3] * S[2, 4] - S[1, 4] * S[2, 3])
  expect_identical(a$value$borrowing$Value,
                   list(donor = "Satisfaction", donor_mode = "A", vanishing_pattern = "tau_1342", n_vanishing = 1L))
  expect_identical(names(cta_run(function() suppressMessages(aw_assess_cta(m, nboot = 12, alpha = 0.01,
                                                                           constructs = "Image")))$value$tetrad_details$Image)[6:7],
                   c("0.5% CI", "99.5% CI"))
})

test_that("arguments the reference cannot use are refused before anything runs", {
  skip_if_not_installed("seminr")
  m <- cta_mobi()
  refused <- function(msg, ...) {
    set.seed(1)
    s <- .Random.seed
    expect_error(aw_assess_cta(m, ...), msg, fixed = TRUE)
    expect_identical(.Random.seed, s)
  }
  for (nb in list(-1, NA, Inf, "20", c(10, 20))) refused("nboot must be a number >= 0.", nboot = nb)
  for (a in list(0, 1, -0.1, 1.5, NA, "0.05", c(0.05, 0.1))) refused("alpha must be a number between 0 and 1.", alpha = a)
  for (b in list(NA, "yes", c(TRUE, FALSE), NULL)) refused("borrow must be TRUE or FALSE.", borrow = b)
  expect_error(aw_assess_cta(seminr::mobi), "aw_assess_cta() needs a model estimated by seminr::estimate_pls().", fixed = TRUE)
  expect_error(aw_assess_cta(m, correction = "holm"), "'arg' should be one of", fixed = TRUE)
})
