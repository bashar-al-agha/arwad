# aw_estimate_pls_mga() against seminr::estimate_pls_mga() (ADR-0009).

skip_if_old_seminr <- function() testthat::skip_if_not(arwad:::aw_seminr_260(), "seminr before 2.6.0")

# Runs f() and returns its value, or the error, with its warnings.
mga_run <- function(f) {
  w <- character(0)
  v <- withCallingHandlers(tryCatch(suppressMessages(f()), error = function(e) e),
                           warning = function(cond) {
                             w <<- c(w, conditionMessage(cond))
                             invokeRestart("muffleWarning")
                           })
  list(value = v, warnings = w)
}

expect_same_mga <- function(got, want, label) {
  expect_identical(got$warnings, want$warnings, label = paste(label, "warnings"))
  if (inherits(want$value, "error")) {
    expect_s3_class(got$value, "error")
    if (inherits(got$value, "error")) {
      expect_identical(conditionMessage(got$value), conditionMessage(want$value), label = paste(label, "error"))
    }
  } else {
    expect_true(identical(got$value, want$value, num.eq = FALSE), label = paste(label, "identical"))
  }
}

# The rules of ADR-0009 in plain R on seminr's own estimates and bootstraps:
# the reference where seminr::estimate_pls_mga() itself fails (one path).
mga_oracle <- function(m, cond, nboot, seed = NULL, cores = 1L) {
  s <- m$settings
  est <- function(rows) {
    seminr::estimate_pls(data = m$rawdata[rows, , drop = FALSE], measurement_model = m$measurement_model,
                         structural_model = m$smMatrix, inner_weights = m$inner_weights, missing = s$missing,
                         missing_value = s$missing_value, maxIt = s$maxIt, stopCriterion = s$stopCriterion)
  }
  g1 <- est(cond)
  g2 <- est(!cond)
  b1 <- seminr::bootstrap_model(g1, nboot = nboot, cores = cores, seed = seed)
  b2 <- seminr::bootstrap_model(g2, nboot = nboot, cores = cores, seed = seed)
  if (is.null(b1$boot_paths) || is.null(b2$boot_paths)) stop("oracle: a group kept no resample")
  src <- unname(m$smMatrix[, "source"])
  tgt <- unname(m$smMatrix[, "target"])
  B <- min(dim(b1$boot_paths)[3L], dim(b2$boot_paths)[3L])
  res <- matrix(0, length(src), 6L)
  for (k in seq_along(src)) {
    t1 <- as.numeric(b1$boot_paths[src[k], tgt[k], seq_len(B)])
    t2 <- as.numeric(b2$boot_paths[src[k], tgt[k], seq_len(B)])
    D <- outer(t1, t2, function(a, b) 2 * mean(t1) - a - 2 * mean(t2) + b)
    res[k, ] <- c(m$path_coef[src[k], tgt[k]], g1$path_coef[src[k], tgt[k]], g2$path_coef[src[k], tgt[k]],
                  mean(t1), mean(t2), 1 - sum(D > 0) / length(D))
  }
  out <- data.frame(source = src, target = tgt, estimate = res[, 1L], group1_beta = res[, 2L], group2_beta = res[, 3L],
                    diff = res[, 2L] - res[, 3L], group1_beta_mean = res[, 4L], group2_beta_mean = res[, 5L],
                    pls_mga_p = res[, 6L], stringsAsFactors = FALSE)
  rownames(out) <- paste(src, "->", tgt)
  class(out) <- c("seminr_pls_mga", "data.frame")
  out
}

# One model, one split: against seminr, or against the oracle for one path;
# where a group keeps no resample, both stop and Arwad says why.
check_mga_model <- function(m, cond, seed, label, nboot = 12L) {
  one_path <- nrow(m$smMatrix) == 1L
  set.seed(seed)
  ref <- if (one_path) {
    mga_run(function() mga_oracle(m, cond, nboot))
  } else {
    mga_run(function() seminr::estimate_pls_mga(m, cond, nboot = nboot, cores = 1L))
  }
  s_ref <- .Random.seed
  set.seed(seed)
  got <- mga_run(function() aw_estimate_pls_mga(m, cond, nboot = nboot, cores = 1L))
  expect_identical(.Random.seed, s_ref, label = paste(label, "random-number state"))
  none_kept <- inherits(ref$value, "error") &&
    conditionMessage(ref$value) %in% c("argument of length 0", "oracle: a group kept no resample")
  if (none_kept) {
    expect_identical(got$warnings, ref$warnings, label = paste(label, "warnings"))
    expect_s3_class(got$value, "error")
    if (inherits(got$value, "error")) expect_match(conditionMessage(got$value), "kept no resample")
  } else {
    expect_same_mga(got, ref, label)
  }
  !inherits(ref$value, "error")
}

mga_split <- function(k, n) if (k %% 2L == 1L) seq_len(n) %% 2L == 1L else seq_len(n) <= n %/% 2L

test_that("aw_estimate_pls_mga() matches seminr::estimate_pls_mga() bit for bit on the PLS-SEM test models", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  skip_if_old_seminr()
  fits <- aw_pls_fit_models()
  ran <- 0L
  for (k in seq_along(fits)) {
    m <- fits[[k]]
    ran <- ran + check_mga_model(m, mga_split(k, nrow(m$rawdata)), k, names(fits)[k])
  }
  expect_gte(ran, 50L)
  # The comparisons above ran the compiled count, not GNU R after a fallback.
  u <- arwad:::aw_mga_count_unit()
  expect_s3_class(u, "arwad_function")
  utils::capture.output(info <- aw_explain(u))
  expect_true(all(info$native))
  expect_gt(sum(info$calls), 50L)
  expect_identical(sum(info$bailouts), 0L)
  # Finite draws use the compiled count, non-finite ones R; both follow
  # 1 - sum(D > 0) / B^2 exactly.
  ref_path <- function(t1, t2) {
    m1 <- mean(t1)
    m2 <- mean(t2)
    c(m1, m2, 1 - sum(outer(t1, t2, function(a, b) 2 * m1 - a - 2 * m2 + b) > 0) / length(t1)^2)
  }
  for (t1 in list(c(0.21, 0.52, 0.43, 0.38), c(0.2, Inf, 0.4, 0.3), c(0.2, NA, 0.4, 0.3))) {
    t2 <- c(0.11, 0.33, 0.27, 0.19)
    expect_identical(arwad:::aw_mga_path(t1, t2), ref_path(t1, t2))
  }
})

test_that("aw_estimate_pls_mga() matches seminr::estimate_pls_mga() on the models with two-stage interaction terms", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  skip_if_old_seminr()
  fits <- aw_pls_fit_interaction_models()
  ran <- 0L
  for (k in seq_along(fits)) {
    m <- fits[[k]]
    ran <- ran + check_mga_model(m, mga_split(k, nrow(m$rawdata)), 1000L + k, names(fits)[k])
  }
  expect_gte(ran, 20L)
})

test_that("aw_estimate_pls_mga() handles unequal kept resamples, one path, seeds, cores and hand-overs to seminr", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  skip_if_old_seminr()
  mm <- seminr::constructs(
    seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
    seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
    seminr::composite("Value", seminr::multi_items("PERV", 1:2)),
    seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)))
  sm <- seminr::relationships(
    seminr::paths(from = c("Image", "Expectation"), to = c("Value", "Satisfaction")),
    seminr::paths(from = "Value", to = "Satisfaction"))
  # Missing values, mean replacement and maxIt = 3000: seminr leaves resamples
  # out, so the two groups keep different numbers of bootstrap estimates.
  d <- seminr::mobi
  set.seed(5)
  ri <- sample(nrow(d), 40, TRUE)
  ci <- sample(c(1:3, 8:10), 40, TRUE)
  for (q in seq_along(ri)) d[ri[q], ci[q]] <- NA
  m_na <- suppressMessages(seminr::estimate_pls(d, mm, sm, maxIt = 3000, stopCriterion = 9,
                                                missing = seminr::mean_replacement, missing_value = NA))
  c_na <- !is.na(d$CUEX1) & d$CUEX1 < 8
  m <- suppressMessages(seminr::estimate_pls(seminr::mobi, mm, sm))
  c_m <- seminr::mobi$CUEX1 < 8
  cases <- list(
    list("group 1 keeps fewer resamples", m_na, c_na, list(nboot = 25L, cores = 1L), 11L),
    list("group 1 keeps more resamples", m_na, !c_na, list(nboot = 25L, cores = 1L), 13L),
    list("seed in ...", m, c_m, list(nboot = 20L, seed = 77L, cores = 1L), 3L),
    list("cores not given", m, c_m, list(nboot = 10L), 4L),
    list("factorial scheme", suppressMessages(seminr::estimate_pls(seminr::mobi, mm, sm, inner_weights = seminr::path_factorial)),
         c_m, list(nboot = 10L, cores = 1L), 2L),
    list("NA in condition (seminr)", m, replace(c_m, 1:3, NA), list(nboot = 10L, cores = 1L), 5L),
    list("numeric condition (seminr)", m, as.numeric(c_m), list(nboot = 10L, cores = 1L), 6L),
    list("condition of another length (seminr)", m, c_m[-1L], list(nboot = 10L, cores = 1L), 7L),
    list("other argument in ... (seminr)", m, c_m, list(nboot = 10L, cores = 1L, maxIt = 50), 8L),
    list("seed given twice (seminr)", m, c_m, list(nboot = 10L, seed = 1L, seed = 2L), 9L),
    list("nboot = 0 (seminr)", m, c_m, list(nboot = 0L, cores = 1L), 10L))
  # (Not tested: a non-numeric cores. seminr then asks the parallel package
  # for workers on a host of that name, which waits for an SSH connection.)
  # A higher-order model goes to seminr.
  hoc <- tryCatch(suppressMessages(seminr::estimate_pls(seminr::mobi,
    seminr::constructs(seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
                       seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
                       seminr::higher_composite("Brand", c("Image", "Expectation"), method = seminr::two_stage),
                       seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3))),
    seminr::relationships(seminr::paths(from = "Brand", to = "Satisfaction")))), error = function(e) NULL)
  if (!is.null(hoc) && isTRUE(hoc$hoc)) {
    cases <- c(cases, list(list("higher-order model (seminr)", hoc, c_m, list(nboot = 10L, cores = 1L), 14L)))
  }
  for (cs in cases) {
    set.seed(cs[[5]])
    want <- mga_run(function() do.call(seminr::estimate_pls_mga, c(list(cs[[2]], cs[[3]]), cs[[4]])))
    sw <- .Random.seed
    set.seed(cs[[5]])
    got <- mga_run(function() do.call(aw_estimate_pls_mga, c(list(cs[[2]], cs[[3]]), cs[[4]])))
    expect_same_mga(got, want, cs[[1]])
    expect_identical(.Random.seed, sw, label = paste(cs[[1]], "random-number state"))
  }
  # One path: seminr 2.6.0 stops ("dim(X) must have a positive length");
  # Arwad gives the table by the rules of ADR-0009.
  m1 <- suppressMessages(seminr::estimate_pls(seminr::mobi,
    seminr::constructs(seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
                       seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3))),
    seminr::relationships(seminr::paths(from = "Image", to = "Satisfaction"))))
  expect_true(check_mga_model(m1, c_m, 21L, "one path", nboot = 15L))
  # Two cores give the same result and random-number state as one. (The
  # workers load the installed arwad, as for aw_boot_pls().)
  set.seed(9)
  one <- suppressMessages(aw_estimate_pls_mga(m, c_m, nboot = 16L, cores = 1L))
  s_one <- .Random.seed
  set.seed(9)
  two <- suppressMessages(aw_estimate_pls_mga(m, c_m, nboot = 16L, cores = 2L))
  expect_true(identical(two, one, num.eq = FALSE))
  expect_identical(.Random.seed, s_one)
})
