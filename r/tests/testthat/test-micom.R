# aw_test_micom(): docs/adr/0009-micom-and-mga.md, decisions 4, 4a and 6.

micom_split <- function(k, n) if (k %% 2L == 1L) seq_len(n) %% 2L == 1L else seq_len(n) <= n %/% 2L

# Everything but the flag that says which path estimated the permutations.
micom_fields <- function(x) {
  x <- unclass(x)
  x$native <- NULL
  x
}

micom_mobi <- function() {
  mm <- seminr::constructs(
    seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
    seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
    seminr::composite("Quality", seminr::multi_items("PERQ", 1:7), weights = seminr::mode_B),
    seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)),
    seminr::composite("Complaints", seminr::single_item("CUSCO")))
  sm <- seminr::relationships(
    seminr::paths(from = "Image", to = c("Expectation", "Satisfaction")),
    seminr::paths(from = "Expectation", to = c("Quality", "Satisfaction")),
    seminr::paths(from = "Quality", to = "Satisfaction"),
    seminr::paths(from = "Satisfaction", to = "Complaints"))
  list(mm = mm, sm = sm, model = suppressMessages(seminr::estimate_pls(seminr::mobi, mm, sm)))
}

test_that("aw_test_micom() is identical with the compiled engine and with seminr's estimates (Tier 1)", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  fits <- aw_pls_fit_models()
  unit_info <- function() {
    utils::capture.output(info <- aw_explain(arwad:::aw_pls_unit()))
    info
  }
  before <- unit_info()
  ran <- 0L
  for (k in seq_along(fits)) {
    m <- fits[[k]]
    if (isTRUE(m$hoc) || length(Filter(function(e) inherits(e, "interaction"), m$measurement_model)) ||
        anyNA(m$rawdata[, as.vector(m$mmVariables)])) next
    cond <- micom_split(k, nrow(m$rawdata))
    run <- function(native) {
      set.seed(k)
      out <- tryCatch(suppressWarnings(suppressMessages(arwad:::aw_micom_impl(m, cond, 6L, 0.05, NULL, native))),
                      error = function(e) conditionMessage(e))
      list(out = out, state = .Random.seed)
    }
    a <- run(TRUE)
    b <- run(FALSE)
    expect_identical(a$state, b$state, label = names(fits)[k])
    if (is.character(a$out) || is.character(b$out)) {
      expect_identical(a$out, b$out, label = names(fits)[k])
      next
    }
    expect_false(b$out$native)
    expect_identical(micom_fields(a$out), micom_fields(b$out), label = names(fits)[k])
    if (a$out$native) ran <- ran + 1L
  }
  # 125 of 125 ran natively on 21 Dec 2026 (46 with reflective constructs).
  expect_gte(ran, 120L)
  # ... in compiled code throughout: no call of the kernel fell back to GNU R.
  after <- unit_info()
  expect_gt(sum(after$calls), sum(before$calls))
  expect_identical(sum(after$bailouts), sum(before$bailouts))
})

test_that("a model outside the compiled engine's subset is estimated by seminr, with a message", {
  skip_if_not_installed("seminr")
  mo <- micom_mobi()
  m <- suppressMessages(seminr::estimate_pls(seminr::mobi, mo$mm, mo$sm, inner_weights = seminr::path_factorial))
  cond <- seminr::mobi$CUSL1 < 8
  expect_message(a <- aw_test_micom(m, cond, nperm = 5, seed = 3), "cannot estimate this model")
  expect_false(a$native)
  expect_identical(a, arwad:::aw_micom_impl(m, cond, 5, 0.05, 3, FALSE))
})

test_that("a permutation the compiled kernel cannot estimate goes to seminr, with the same result", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  m <- micom_mobi()$model
  cond <- seminr::mobi$CUSL1 < 8
  lay <- arwad:::aw_micom_layout(m)
  spec <- arwad:::aw_pls_spec(m)
  spec$wonly <- 1L
  set.seed(8)
  conds <- vapply(1:4, function(u) cond[sample.int(length(cond))], logical(length(cond)))
  real <- arwad:::aw_pls_run
  bad <- which(conds[, 3L])
  # The kernel fails on every run of more than one sample and on group 1 of
  # permutation 3: aw_micom_kernel() retries one sample at a time, and
  # permutation 3 goes to seminr.
  local_mocked_bindings(aw_pls_run = function(spec, idx) {
    if (ncol(idx) > 1L || identical(idx[, 1L], bad)) NULL else real(spec, idx)
  }, .package = "arwad")
  a <- arwad:::aw_micom_native(spec, m, lay, conds)
  expect_identical(a$seminr, 1L)
  expect_identical(a[c("w1", "w2", "ok")], arwad:::aw_micom_plain(m, lay, conds))
})

test_that("the MICOM statistics follow Henseler, Ringle and Sarstedt (2016), recomputed from seminr's estimates", {
  skip_if_not_installed("seminr")
  mo <- micom_mobi()
  d <- seminr::mobi
  cond <- d$CUSL1 < 8
  res <- aw_test_micom(mo$model, cond, nperm = 30, seed = 11)
  g1 <- suppressMessages(seminr::estimate_pls(d[cond, ], mo$mm, mo$sm))
  g2 <- suppressMessages(seminr::estimate_pls(d[!cond, ], mo$mm, mo$sm))
  cons <- mo$model$constructs
  expect_identical(res$step2$construct, cons)
  items <- lapply(cons, function(j) mo$model$mmMatrix[mo$model$mmMatrix[, "construct"] == j, "measurement"])
  Z <- scale(as.matrix(d[, unlist(items)]))
  score <- function(W, j, b) drop(Z[, b, drop = FALSE] %*% W[b, j])
  for (j in seq_along(cons)) {
    b <- items[[j]]
    S <- score(mo$model$outer_weights, cons[j], b)
    if (length(b) > 1L) {
      expect_lt(abs(res$step2$c[j] - cor(score(g1$outer_weights, cons[j], b), score(g2$outer_weights, cons[j], b))), 1e-12)
    }
    expect_lt(abs(res$step3$mean_diff[j] - (mean(S[cond]) - mean(S[!cond]))), 1e-12)
    expect_lt(abs(res$step3$logvar_ratio[j] - log(var(S[cond]) / var(S[!cond]))), 1e-12)
  }
  # A single indicator: its composite is the indicator in both groups.
  one <- cons == "Complaints"
  expect_identical(res$step2$c[one], 1)
  expect_true(all(res$permutations$c[, one] == 1))
  expect_identical(res$step2$p_value[one], 1)
  # p-values, quantiles and decisions from the stored permutation values.
  P <- res$permutations
  for (j in seq_along(cons)) {
    expect_identical(res$step2$p_value[j], sum(P$c[, j] <= res$step2$c[j]) / 30)
    expect_identical(res$step2$c_quantile[j], unname(quantile(P$c[, j], 0.05)))
    expect_identical(res$step3$mean_p[j], sum(abs(P$mean_diff[, j]) >= abs(res$step3$mean_diff[j])) / 30)
    expect_identical(res$step3$logvar_p[j], sum(abs(P$logvar_ratio[, j]) >= abs(res$step3$logvar_ratio[j])) / 30)
    expect_identical(c(res$step3$mean_lower[j], res$step3$mean_upper[j]), unname(quantile(P$mean_diff[, j], c(0.025, 0.975))))
    expect_identical(c(res$step3$logvar_lower[j], res$step3$logvar_upper[j]),
                     unname(quantile(P$logvar_ratio[, j], c(0.025, 0.975))))
  }
  # The quantiles follow alpha; the permutations do not depend on it.
  r10 <- aw_test_micom(mo$model, cond, nperm = 30, alpha = 0.10, seed = 11)
  expect_identical(r10$permutations, P)
  expect_identical(r10$step2$c_quantile, unname(apply(P$c, 2L, quantile, 0.10)))
  expect_identical(r10$step3$mean_lower, unname(apply(P$mean_diff, 2L, quantile, 0.05)))
  expect_identical(r10$step3$logvar_upper, unname(apply(P$logvar_ratio, 2L, quantile, 0.95)))
  expect_identical(r10$step2$invariant, r10$step2$p_value >= 0.10)
  expect_identical(res$step2$invariant, res$step2$p_value >= 0.05)
  inv <- res$invariance
  expect_identical(inv$invariance, ifelse(!inv$compositional, "none",
                                          ifelse(inv$equal_mean & inv$equal_variance, "full", "partial")))
  # Permutation u: condition[sample.int(n)] after set.seed(seed + u), both
  # groups re-estimated by seminr.
  for (u in 1:2) {
    set.seed(11 + u)
    g <- cond[sample.int(length(cond))]
    p1 <- suppressMessages(seminr::estimate_pls(d[g, ], mo$mm, mo$sm))
    p2 <- suppressMessages(seminr::estimate_pls(d[!g, ], mo$mm, mo$sm))
    for (j in which(lengths(items) > 1L)) {
      b <- items[[j]]
      expect_lt(abs(P$c[u, j] - cor(score(p1$outer_weights, cons[j], b), score(p2$outer_weights, cons[j], b))), 1e-12)
      S <- score(mo$model$outer_weights, cons[j], b)
      expect_lt(abs(P$mean_diff[u, j] - (mean(S[g]) - mean(S[!g]))), 1e-12)
      expect_lt(abs(P$logvar_ratio[u, j] - log(var(S[g]) / var(S[!g]))), 1e-12)
    }
  }
  expect_identical(unname(res$groups), c(sum(cond), sum(!cond)))
  expect_identical(unname(res$kept), c(30, 30))
})

test_that("a reflective construct enters MICOM as the Mode A composite of its indicators", {
  skip_if_not_installed("seminr")
  sm <- seminr::relationships(seminr::paths(from = "Image", to = c("Expectation", "Satisfaction")),
                              seminr::paths(from = "Expectation", to = "Satisfaction"))
  est <- function(sat) {
    mm <- seminr::constructs(seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
                             seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)), sat)
    suppressWarnings(suppressMessages(seminr::estimate_pls(seminr::mobi, mm, sm)))
  }
  refl <- est(seminr::reflective("Satisfaction", seminr::multi_items("CUSA", 1:3)))
  comp <- est(seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)))
  cond <- seminr::mobi$CUSL1 < 8
  expect_identical(aw_test_micom(refl, cond, nperm = 25, seed = 4), aw_test_micom(comp, cond, nperm = 25, seed = 4))
})

test_that("aw_test_micom() agrees with cSEM::testMICOM() on standardized data sorted by group (Tier 2)", {
  skip_if_not_installed("seminr")
  skip_if_not_installed("cSEM")
  items <- c(paste0("comp_", 1:3), paste0("like_", 1:3), "cusa", paste0("cusl_", 1:3))
  d <- as.data.frame(seminr::corp_rep_data)
  d <- d[!apply(d[, items] == -99, 1L, any), c(items, "servicetype")]
  d <- d[order(d$servicetype), ]
  rownames(d) <- NULL
  # cSEM applies the weights to the data as given in Step 2, and takes the
  # first rows as group 1 in Step 3 (ADR-0009, 4a): standardized data sorted
  # by group make both packages compute the same statistics.
  d[, items] <- scale(as.matrix(d[, items]))
  sm <- seminr::relationships(seminr::paths(from = c("COMP", "LIKE"), to = c("CUSA", "CUSL")),
                              seminr::paths(from = "CUSA", to = "CUSL"))
  model <- "
    CUSA ~ COMP + LIKE
    CUSL ~ COMP + LIKE + CUSA
    COMP <~ comp_1 + comp_2 + comp_3
    LIKE <~ like_1 + like_2 + like_3
    CUSA <~ cusa
    CUSL <~ cusl_1 + cusl_2 + cusl_3
  "
  for (like_b in c(FALSE, TRUE)) {
    like <- if (like_b) seminr::composite("LIKE", seminr::multi_items("like_", 1:3), weights = seminr::mode_B) else
      seminr::composite("LIKE", seminr::multi_items("like_", 1:3))
    mm <- seminr::constructs(seminr::composite("COMP", seminr::multi_items("comp_", 1:3)), like,
                             seminr::composite("CUSA", seminr::single_item("cusa")),
                             seminr::composite("CUSL", seminr::multi_items("cusl_", 1:3)))
    m <- suppressMessages(seminr::estimate_pls(d, mm, sm, maxIt = 5000, stopCriterion = 13))
    a <- aw_test_micom(m, d$servicetype == 1, nperm = 10, seed = 1)
    fit <- cSEM::csem(.data = d, .model = model, .id = "servicetype", .tolerance = 1e-13, .iter_max = 5000,
                      .PLS_modes = list(COMP = "modeA", LIKE = if (like_b) "modeB" else "modeA", CUSA = "modeA", CUSL = "modeA"))
    set.seed(1) # cSEM 0.6.1 fails when no random number was drawn yet in the session
    b <- cSEM::testMICOM(fit, .R = 10, .seed = 1, .verbose = FALSE)
    cons <- a$step2$construct
    # The bound of ADR-0009, decision 6 (measured: 2.2e-16 to 3.3e-15).
    expect_lt(max(abs(a$step2$c - b$Step2$Test_statistic[["1_2"]][cons])), 1e-10)
    expect_lt(max(abs(a$step3$mean_diff - b$Step3$Mean$Test_statistic[["1_2"]][cons])), 1e-10)
    expect_lt(max(abs(a$step3$logvar_ratio - b$Step3$Var$Test_statistic[["1_2"]][cons])), 1e-10)
  }
})

test_that("aw_test_micom() draws its seed from the caller's stream, as aw_boot_pls() does, and restores it", {
  skip_if_not_installed("seminr")
  m <- micom_mobi()$model
  cond <- seminr::mobi$CUSL1 < 8
  set.seed(5)
  r1 <- aw_test_micom(m, cond, nperm = 20)
  after <- .Random.seed
  set.seed(5)
  expect_identical(r1$seed, sample.int(100000, 1))
  expect_identical(.Random.seed, after)
  set.seed(5)
  expect_identical(aw_test_micom(m, cond, nperm = 20), r1)
  set.seed(99)
  before <- .Random.seed
  expect_identical(aw_test_micom(m, cond, nperm = 20, seed = r1$seed), r1)
  expect_identical(.Random.seed, before)
  # Without a random-number state before a seeded call, none after it.
  rm(".Random.seed", envir = globalenv())
  expect_identical(aw_test_micom(m, cond, nperm = 20, seed = r1$seed), r1)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  set.seed(1)
})

test_that("permutations with an indicator constant within a group are left out of Step 2 on both paths", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  set.seed(3)
  n <- 40L
  f <- stats::rnorm(n)
  e <- function() stats::rnorm(n)
  d <- data.frame(x1 = round(2 * f + e()), x2 = round(2 * f + e()), x3 = c(2, rep(1, 5), 2, rep(1, 33)),
                  y1 = round(f + e()), y2 = round(f + e()), y3 = round(f + e()))
  mm <- seminr::constructs(seminr::composite("A", c("x1", "x2", "x3")), seminr::composite("B", c("y1", "y2", "y3")))
  sm <- seminr::relationships(seminr::paths(from = "A", to = "B"))
  m <- suppressMessages(seminr::estimate_pls(d, mm, sm))
  cond <- seq_len(n) <= 6L
  a <- aw_test_micom(m, cond, nperm = 40, seed = 1)
  b <- arwad:::aw_micom_impl(m, cond, 40, 0.05, 1, FALSE)
  expect_true(a$native)
  expect_identical(micom_fields(a), micom_fields(b))
  flat <- vapply(1:40, function(u) {
    set.seed(1 + u)
    g <- cond[sample.int(n)]
    length(unique(d$x3[g])) == 1L || length(unique(d$x3[!g])) == 1L
  }, NA)
  expect_true(any(flat) && !all(flat))
  expect_identical(is.na(a$permutations$c[, "A"]), flat)
  expect_identical(unname(a$kept), c(sum(!flat), 40))
  expect_identical(a$step2$p_value[1], sum(a$permutations$c[!flat, "A"] <= a$step2$c[1]) / sum(!flat))
  expect_false(anyNA(a$permutations$mean_diff))
  expect_output(print(a), sprintf("%d used in Step 2", sum(!flat)))
})

test_that("aw_test_micom() rejects what it cannot test, with a message that says why", {
  skip_if_not_installed("seminr")
  mo <- micom_mobi()
  m <- mo$model
  cond <- seminr::mobi$CUSL1 < 8
  expect_error(aw_test_micom(list(), cond), "estimated by seminr::estimate_pls")
  expect_error(aw_test_micom(m, as.numeric(cond)), "logical vector")
  expect_error(aw_test_micom(m, replace(cond, 3L, NA)), "logical vector without NA")
  expect_error(aw_test_micom(m, cond[-1L]), "one element per case")
  expect_error(aw_test_micom(m, seq_len(250) <= 2L), "at least 3 cases")
  for (bad in list(0, 2.5, "a", c(10, 20), NA, 2^31)) expect_error(aw_test_micom(m, cond, nperm = bad), "'nperm'")
  for (bad in list(0, 1, NA, -0.1, "a")) expect_error(aw_test_micom(m, cond, alpha = bad), "'alpha'")
  for (bad in list("a", c(1, 2), NA, 2^31)) expect_error(aw_test_micom(m, cond, seed = bad), "'seed'")
  # Missing values (here coded -99, which seminr turns into NA in rawdata).
  mm2 <- seminr::constructs(seminr::composite("COMP", seminr::multi_items("comp_", 1:3)),
                            seminr::composite("LIKE", seminr::multi_items("like_", 1:3)),
                            seminr::composite("CUSA", seminr::single_item("cusa")),
                            seminr::composite("CUSL", seminr::multi_items("cusl_", 1:3)))
  sm2 <- seminr::relationships(seminr::paths(from = c("COMP", "LIKE"), to = c("CUSA", "CUSL")),
                               seminr::paths(from = "CUSA", to = "CUSL"))
  miss <- suppressMessages(seminr::estimate_pls(seminr::corp_rep_data, mm2, sm2, missing_value = "-99"))
  expect_true(anyNA(miss$rawdata[, as.vector(miss$mmVariables)]))
  expect_error(aw_test_micom(miss, seminr::corp_rep_data$servicetype == 1), "complete numeric data")
  # Interaction terms and higher-order constructs.
  mm_i <- seminr::constructs(seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
                             seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
                             seminr::interaction_term(iv = "Image", moderator = "Expectation", method = seminr::two_stage),
                             seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)))
  sm_i <- seminr::relationships(seminr::paths(from = c("Image", "Expectation", "Image*Expectation"), to = "Satisfaction"))
  mi <- suppressMessages(seminr::estimate_pls(seminr::mobi, mm_i, sm_i))
  expect_error(aw_test_micom(mi, cond), "interaction terms")
  mm_h <- seminr::constructs(seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
                             seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
                             seminr::higher_composite("IE", c("Image", "Expectation")),
                             seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)))
  sm_h <- seminr::relationships(seminr::paths(from = "IE", to = "Satisfaction"))
  mh <- suppressMessages(seminr::estimate_pls(seminr::mobi, mm_h, sm_h))
  expect_error(aw_test_micom(mh, cond), "higher-order constructs")
  # An indicator constant within an observed group.
  d <- seminr::mobi
  d$CUSCO[cond] <- 5
  flat <- suppressMessages(seminr::estimate_pls(d, mo$mm, mo$sm))
  expect_error(aw_test_micom(flat, cond), "Group 1 cannot be estimated: CUSCO has the same value for all its cases")
})

test_that("print() reports the three steps and the verdict", {
  skip_if_not_installed("seminr")
  r <- aw_test_micom(micom_mobi()$model, seminr::mobi$CUSL1 < 8, nperm = 20, seed = 2)
  out <- utils::capture.output(p <- print(r))
  expect_true(any(grepl("Step 1, configural invariance", out, fixed = TRUE)))
  expect_true(any(grepl("Step 2, compositional invariance", out, fixed = TRUE)))
  expect_true(any(grepl("Step 3b, equal composite variances", out, fixed = TRUE)))
  expect_true(any(grepl("Complaints", out, fixed = TRUE)))
  expect_identical(p, r)
})
