# aw_assess_fimix() and aw_assess_fimix_compare(): docs/adr/0010-fimix-pls.md.

fimix_mobi <- function() {
  mm <- seminr::constructs(
    seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
    seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
    seminr::composite("Value", seminr::multi_items("PERV", 1:2)),
    seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)),
    seminr::composite("Loyalty", seminr::multi_items("CUSL", 1:3)))
  sm <- seminr::relationships(
    seminr::paths(from = "Image", to = c("Expectation", "Satisfaction", "Loyalty")),
    seminr::paths(from = "Expectation", to = c("Value", "Satisfaction")),
    seminr::paths(from = "Value", to = "Satisfaction"),
    seminr::paths(from = "Satisfaction", to = "Loyalty"))
  suppressMessages(seminr::estimate_pls(seminr::mobi, mm, sm))
}

# The model with only its first n cases' construct scores: small samples, in
# which segments empty and starts fail.
fimix_head <- function(m, n) {
  m$construct_scores <- m$construct_scores[seq_len(n), , drop = FALSE]
  m
}

# A call's value, its warnings and the random-number state after it.
fimix_run <- function(f) {
  set.seed(20261221)
  w <- character()
  v <- withCallingHandlers(f(), warning = function(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  })
  list(value = v, warnings = w, state = .Random.seed)
}

fimix_unit_info <- function() {
  utils::capture.output(info <- aw_explain(arwad:::aw_fimix_unit()))
  info
}

# seminrExtras' MDL5 (log(N) / 2 per parameter) in place of Arwad's (5 log(N)
# per parameter, ADR-0010 decision 6), the only value in which the two
# packages' results differ, so that everything else is compared bit for bit.
fimix_mdl5_se <- function(f) {
  f$info_criteria[["MDL5"]] <- -2 * f$log_likelihood + f$n_parameters * log(f$n_obs) / 2
  f
}
fimix_as_seminrExtras <- function(run) {
  v <- run$value
  if (inherits(v, "fimix_analysis")) v <- fimix_mdl5_se(v)
  if (inherits(v, "fimix_comparison")) {
    v$solutions <- lapply(v$solutions, fimix_mdl5_se)
    for (s in v$solutions) v$fit_table$MDL5[v$fit_table$K == s$K] <- s$info_criteria[["MDL5"]]
  }
  run["value"] <- list(v)
  run
}

test_that("aw_assess_fimix() is seminrExtras::assess_fimix() bit for bit on the test models, but for MDL5", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras")
  fits <- c(aw_pls_fit_models(), aw_pls_fit_interaction_models())
  before <- fimix_unit_info()
  ran <- 0L
  for (k in seq_along(fits)) {
    m <- fits[[k]]
    # Every fourth model with three segments, given as an integer.
    K <- if (k %% 4L == 0L) 3L else 2
    a <- fimix_run(function() aw_assess_fimix(m, K = K, nstart = 2, max_iter = 300, seed = k))
    r <- fimix_run(function() seminrExtras::assess_fimix(m, K = K, nstart = 2, max_iter = 300, seed = k))
    expect_identical(fimix_as_seminrExtras(a), r, label = names(fits)[k])
    if (!is.null(r$value)) ran <- ran + 1L
  }
  expect_gte(ran, 50L)
  after <- fimix_unit_info()
  expect_gt(sum(after$calls), sum(before$calls))
  expect_true(all(after$native))
})

test_that("the compiled and plain paths give the same result", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  fits <- aw_pls_fit_models()
  for (k in seq(1L, length(fits), by = 3L)) {
    m <- fits[[k]]
    a <- fimix_run(function() arwad:::aw_fimix_impl(m, 3, 2, 200, 1e-6, k, native = TRUE))
    b <- fimix_run(function() arwad:::aw_fimix_impl(m, 3, 2, 200, 1e-6, k, native = FALSE))
    expect_identical(a, b, label = names(fits)[k])
  }
})

test_that("the information criteria, entropy and segment sizes follow from the solution", {
  skip_if_not_installed("seminr")
  f <- aw_assess_fimix(fimix_mobi(), K = 3, nstart = 3, seed = 7)
  expect_s3_class(f, "fimix_analysis")
  ll <- f$log_likelihood
  np <- f$n_parameters
  N <- f$n_obs
  # Per segment: 7 paths, 4 intercepts and 4 residual variances; and K - 1
  # mixing proportions.
  expect_identical(np, 3 * (7 + 4 + 4) + 2)
  expect_identical(unname(f$info_criteria[c("lnL", "AIC", "AIC3", "AIC4", "BIC", "CAIC", "HQ", "MDL5")]),
                   c(ll, -2 * ll + 2 * np, -2 * ll + 3 * np, -2 * ll + 4 * np, -2 * ll + log(N) * np,
                     -2 * ll + (log(N) + 1) * np, -2 * ll + 2 * log(log(N)) * np, -2 * ll + 5 * np * log(N)))
  pp <- pmax(f$posterior, .Machine$double.eps)
  expect_identical(f$info_criteria[["EN"]], 1 - (-sum(pp * log(pp))) / (N * log(3)))
  expect_identical(f$segment_assignment, apply(f$posterior, 1L, which.max))
  expect_identical(unname(f$segment_sizes), tabulate(f$segment_assignment, 3L))
  expect_identical(names(f$segment_intercepts[[1L]]), c("Expectation", "Satisfaction", "Loyalty", "Value"))
  expect_identical(dimnames(f$segment_variances), list(c("Expectation", "Satisfaction", "Loyalty", "Value"),
                                                       paste0("Segment_", 1:3)))
  # MDL5's penalty is five times BIC's (ADR-0010, decision 6); seminrExtras'
  # is half of BIC's.
  expect_equal(unname((f$info_criteria["MDL5"] + 2 * ll) / (f$info_criteria["BIC"] + 2 * ll)), 5, tolerance = 1e-12)
  if (requireNamespace("seminrExtras", quietly = TRUE)) {
    r <- seminrExtras::assess_fimix(fimix_mobi(), K = 3, nstart = 3, seed = 7)
    expect_identical(r$info_criteria[["MDL5"]], -2 * ll + np * log(N) / 2)
  }
  # The proportions sum to one, up to rounding (they are a mean of the
  # posterior rows).
  expect_equal(sum(f$segment_proportions), 1, tolerance = 1e-12)
})

test_that("the random-number contract: set.seed(seed), then one block of exponential draws per start", {
  skip_if_not_installed("seminr")
  m <- fimix_mobi()
  N <- nrow(m$construct_scores)
  set.seed(1)
  aw_assess_fimix(m, K = 2, nstart = 3, seed = 5)
  after <- .Random.seed
  set.seed(5)
  for (s in 1:3) stats::rexp(N * 2)
  expect_identical(after, .Random.seed)
})

test_that("a start whose system is singular is handed to GNU R and given up", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  # Two identical predictors of Satisfaction: every start's first M-step is
  # singular, on every platform.
  m <- fimix_mobi()
  m$construct_scores[, "Value"] <- m$construct_scores[, "Expectation"]
  before <- fimix_unit_info()
  a <- fimix_run(function() aw_assess_fimix(m, K = 2, nstart = 3, seed = 123))
  after <- fimix_unit_info()
  expect_null(a$value)
  expect_identical(a$warnings, "FIMIX-PLS did not converge for K = 2 in any of 3 random starts. Consider reducing K or increasing max_iter.")
  expect_identical(sum(after$bailouts) - sum(before$bailouts), 3L)
  expect_identical(a, fimix_run(function() arwad:::aw_fimix_impl(m, 2, 3, 5000, 1e-6, 123, native = FALSE)))
  skip_if_not_installed("seminrExtras")
  expect_identical(fimix_as_seminrExtras(a), fimix_run(function() seminrExtras::assess_fimix(m, K = 2, nstart = 3, seed = 123)))
})

test_that("small samples: the size warning, failing starts, and seminrExtras' result", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  m <- fimix_head(fimix_mobi(), 25)
  a <- fimix_run(function() aw_assess_fimix(m, K = 4, nstart = 5, seed = 123))
  expect_identical(a$warnings, "Sample size (25) may be too small for K = 4 segments. Minimum ~10 observations per segment recommended.")
  # On the development computer the fifth start's system is singular in its
  # ninth iteration: that start is given up but still counted.
  expect_identical(a$value$n_starts_completed, 5L)
  b <- fimix_run(function() arwad:::aw_fimix_impl(m, 4, 5, 5000, 1e-6, 123, native = FALSE))
  expect_identical(a, b)
  skip_if_not_installed("seminrExtras")
  expect_identical(fimix_as_seminrExtras(a), fimix_run(function() seminrExtras::assess_fimix(m, K = 4, nstart = 5, seed = 123)))
  expect_identical(fimix_as_seminrExtras(fimix_run(function() aw_assess_fimix(fimix_head(fimix_mobi(), 18), K = 3, nstart = 10, seed = 5))),
                   fimix_run(function() seminrExtras::assess_fimix(fimix_head(fimix_mobi(), 18), K = 3, nstart = 10, seed = 5)))
})

test_that("only converged starts compete; when none converges the result is NULL, with a warning", {
  skip_if_not_installed("seminr")
  m <- fimix_mobi()
  expect_warning(expect_null(aw_assess_fimix(m, K = 2, nstart = 3, max_iter = 20, seed = 123)),
                 "FIMIX-PLS did not converge for K = 2 in any of 3 random starts. Consider reducing K or increasing max_iter.",
                 fixed = TRUE)
  # With max_iter = 62, two of the six starts converge (in 60 and 62
  # iterations); the better of those two is returned.
  f <- aw_assess_fimix(m, K = 2, nstart = 6, max_iter = 62, seed = 123)
  expect_true(f$converged)
  expect_lte(f$iterations, 62L)
  expect_identical(f$n_starts_completed, 6L)
  skip_if_not_installed("seminrExtras")
  for (mi in c(60, 62, 71)) {
    expect_identical(fimix_as_seminrExtras(fimix_run(function() aw_assess_fimix(m, K = 2, nstart = 6, max_iter = mi, seed = 123))),
                     fimix_run(function() seminrExtras::assess_fimix(m, K = 2, nstart = 6, max_iter = mi, seed = 123)),
                     label = paste("max_iter", mi))
  }
})

test_that("arguments are used as seminrExtras uses them", {
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras")
  m <- fimix_mobi()
  cases <- list(list(K = 2L, nstart = 2), list(K = 2, nstart = 2.7), list(K = 2, nstart = 2, max_iter = 2.5, stop_criterion = Inf),
                list(K = 3, nstart = 1, stop_criterion = 1e-10, seed = 1.7), list(K = 2, nstart = 2, stop_criterion = 0))
  for (a in cases) {
    expect_identical(fimix_as_seminrExtras(fimix_run(function() do.call(aw_assess_fimix, c(list(m), a)))),
                     fimix_run(function() do.call(seminrExtras::assess_fimix, c(list(m), a))), label = deparse(a))
  }
})

test_that("aw_assess_fimix_compare() is seminrExtras::assess_fimix_compare() bit for bit, but for MDL5", {
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras")
  m <- fimix_mobi()
  for (a in list(list(K_range = 2:3), list(K_range = c(3, 2)), list(K_range = c(2, 6), max_iter = 70))) {
    expect_identical(fimix_as_seminrExtras(fimix_run(function() do.call(aw_assess_fimix_compare, c(list(m, nstart = 2), a)))),
                     fimix_run(function() do.call(seminrExtras::assess_fimix_compare, c(list(m, nstart = 2), a))),
                     label = deparse(a))
  }
  cc <- suppressWarnings(aw_assess_fimix_compare(m, K_range = c(2, 6), nstart = 1, max_iter = 70))
  expect_s3_class(cc, "fimix_comparison")
  expect_identical(names(cc$solutions), "K2")
  expect_true(all(is.na(cc$fit_table[2L, -1L])))
})

test_that("bad arguments are refused", {
  skip_if_not_installed("seminr")
  m <- fimix_mobi()
  expect_error(aw_assess_fimix(list(construct_scores = 1)), "needs a model estimated by seminr::estimate_pls()", fixed = TRUE)
  for (K in list(1, 1.5, "2", NA, c(2, 3), Inf)) {
    expect_error(aw_assess_fimix(m, K = K), "K must be an integer >= 2.", fixed = TRUE)
  }
  for (n in list(0, -1, NA, "3", Inf)) {
    expect_error(aw_assess_fimix(m, nstart = n), "nstart must be an integer >= 1.", fixed = TRUE)
  }
  # seminrExtras stops inside its code for these ("object 'pi_k' not found",
  # or an error from seq_len()); Arwad says why.
  for (mi in list(0, -1, NA, Inf)) {
    expect_error(aw_assess_fimix(m, max_iter = mi), "max_iter must be a number >= 1.", fixed = TRUE)
  }
  for (sc in list(NA, "a", c(1e-6, 1e-7))) {
    expect_error(aw_assess_fimix(m, stop_criterion = sc), "stop_criterion must be a number.", fixed = TRUE)
  }
  for (kr in list(1:2, c(2, 2.5), numeric(0), NA, c(2, Inf))) {
    expect_error(aw_assess_fimix_compare(m, K_range = kr), "K_range must be a vector of integers >= 2.", fixed = TRUE)
  }
  expect_error(aw_assess_fimix_compare(list()), "needs a model estimated by seminr::estimate_pls()", fixed = TRUE)
})
