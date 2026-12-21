# aw_test_mga_perm(): docs/adr/0009-micom-and-mga.md, decisions 5 and 6.

perm_split <- function(k, n) if (k %% 2L == 1L) seq_len(n) %% 2L == 1L else seq_len(n) <= n %/% 2L

perm_fields <- function(x) {
  x <- unclass(x)
  x$native <- NULL
  x
}

perm_mobi <- function() {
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

test_that("aw_test_mga_perm() is identical with the compiled engine and with seminr's estimates (Tier 1)", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  fits <- c(aw_pls_fit_models(), aw_pls_fit_interaction_models())
  unit_info <- function() {
    utils::capture.output(info <- aw_explain(arwad:::aw_pls_unit()))
    info
  }
  before <- unit_info()
  ran <- 0L
  left <- 0
  for (k in seq_along(fits)) {
    m <- fits[[k]]
    items <- as.vector(m$mmVariables)
    if (isTRUE(m$hoc) || anyNA(m$rawdata[, items[items %in% names(m$rawdata)]])) next
    cond <- perm_split(k, nrow(m$rawdata))
    run <- function(native) {
      set.seed(k)
      out <- tryCatch(suppressWarnings(suppressMessages(arwad:::aw_mgaperm_impl(m, cond, 5L, 0.05, NULL, native))),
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
    expect_identical(perm_fields(a$out), perm_fields(b$out), label = names(fits)[k])
    if (a$out$native) ran <- ran + 1L
    left <- left + (5 - a$out$kept)
  }
  # Permutations in which consistent PLS is undefined for a group were left
  # out, identically on both paths (12 on 21 Dec 2026).
  expect_gt(left, 0)
  # 157 of 159 ran natively on 21 Dec 2026 (44 with reflective constructs, 34
  # with interaction terms); in the other 2 a group's consistent PLS is
  # undefined and both paths stop with seminr's message.
  expect_gte(ran, 155L)
  after <- unit_info()
  expect_gt(sum(after$calls), sum(before$calls))
  expect_identical(sum(after$bailouts), sum(before$bailouts))
})

test_that("the permutation test follows Chin and Dibbern (2010), recomputed from seminr's estimates", {
  skip_if_not_installed("seminr")
  mo <- perm_mobi()
  d <- seminr::mobi
  cond <- d$CUSL1 < 8
  R <- 40
  res <- aw_test_mga_perm(mo$model, cond, nperm = R, seed = 21)
  src <- mo$model$smMatrix[, "source"]
  tgt <- mo$model$smMatrix[, "target"]
  beta <- function(dat) {
    B <- suppressMessages(seminr::estimate_pls(dat, mo$mm, mo$sm))$path_coef
    B[cbind(src, tgt)]
  }
  expect_identical(unname(res$paths$group1), unname(beta(d[cond, ])))
  expect_identical(unname(res$paths$group2), unname(beta(d[!cond, ])))
  expect_identical(res$paths$diff, res$paths$group1 - res$paths$group2)
  # The permutations draw from the data standardized within each group.
  items <- as.vector(mo$model$mmVariables)
  z <- d
  z[cond, items] <- scale(as.matrix(d[cond, items]))
  z[!cond, items] <- scale(as.matrix(d[!cond, items]))
  for (u in 1:2) {
    set.seed(21 + u)
    g <- cond[sample.int(length(cond))]
    expect_lt(max(abs(res$permutations[u, ] - (beta(z[g, ]) - beta(z[!g, ])))), 1e-12)
  }
  P <- res$permutations
  for (k in seq_len(ncol(P))) {
    expect_identical(res$paths$p_value[k], (sum(abs(P[, k]) >= abs(res$paths$diff[k])) + 1) / (R + 1))
    expect_identical(c(res$paths$lower[k], res$paths$upper[k]), unname(quantile(P[, k], c(0.025, 0.975))))
  }
  expect_identical(res$paths$significant, res$paths$p_value < 0.05)
  expect_identical(rownames(res$paths), paste(src, "->", tgt))
  expect_identical(res$kept, R)
  # The quantiles follow alpha; the permutations do not depend on it.
  r10 <- aw_test_mga_perm(mo$model, cond, nperm = R, alpha = 0.10, seed = 21)
  expect_identical(r10$permutations, P)
  expect_identical(r10$paths$lower, unname(apply(P, 2L, quantile, 0.05)))
  expect_identical(r10$paths$upper, unname(apply(P, 2L, quantile, 0.95)))
  expect_identical(r10$paths$significant, r10$paths$p_value < 0.10)
})

test_that("a permutation the compiled kernel cannot estimate goes to seminr, with the same result", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  m <- perm_mobi()$model
  cond <- seminr::mobi$CUSL1 < 8
  data <- arwad:::aw_mgaperm_data(m, as.vector(m$mmVariables), cond)
  spec <- arwad:::aw_mgaperm_spec(arwad:::aw_pls_spec(m), data)
  src <- unname(m$smMatrix[, "source"])
  tgt <- unname(m$smMatrix[, "target"])
  p <- length(spec$items)
  J <- length(spec$cons)
  cols <- p + p * J + (match(tgt, spec$cons) - 1L) * J + match(src, spec$cons)
  set.seed(8)
  conds <- vapply(1:4, function(u) cond[sample.int(length(cond))], logical(length(cond)))
  real <- arwad:::aw_pls_run
  bad <- which(!conds[, 2L])
  # The kernel fails on every run of more than one sample and on group 2 of
  # permutation 2: aw_micom_kernel() retries one sample at a time, and
  # permutation 2 goes to seminr.
  local_mocked_bindings(aw_pls_run = function(spec, idx) {
    if (ncol(idx) > 1L || identical(idx[, 1L], bad)) NULL else real(spec, idx)
  }, .package = "arwad")
  a <- arwad:::aw_mgaperm_native(spec, m, data, src, tgt, cols, conds)
  expect_identical(a$seminr, 1L)
  expect_identical(a[c("D", "ok")], arwad:::aw_mgaperm_plain(m, data, src, tgt, conds))
})

test_that("aw_test_mga_perm() agrees with cSEM::testMGD(.approach_mgd = \"Chin\") on the observed differences (Tier 2)", {
  skip_if_not_installed("seminr")
  skip_if_not_installed("cSEM")
  items <- c(paste0("comp_", 1:3), paste0("like_", 1:3), "cusa", paste0("cusl_", 1:3))
  d <- as.data.frame(seminr::corp_rep_data)
  d <- d[!apply(d[, items] == -99, 1L, any), c(items, "servicetype")]
  d <- d[order(d$servicetype), ]
  rownames(d) <- NULL
  mm <- seminr::constructs(seminr::composite("COMP", seminr::multi_items("comp_", 1:3)),
                           seminr::composite("LIKE", seminr::multi_items("like_", 1:3), weights = seminr::mode_B),
                           seminr::composite("CUSA", seminr::single_item("cusa")),
                           seminr::composite("CUSL", seminr::multi_items("cusl_", 1:3)))
  sm <- seminr::relationships(seminr::paths(from = c("COMP", "LIKE"), to = c("CUSA", "CUSL")),
                              seminr::paths(from = "CUSA", to = "CUSL"))
  m <- suppressMessages(seminr::estimate_pls(d, mm, sm, maxIt = 5000, stopCriterion = 13))
  a <- aw_test_mga_perm(m, d$servicetype == 1, nperm = 10, seed = 1)
  model <- "
    CUSA ~ COMP + LIKE
    CUSL ~ COMP + LIKE + CUSA
    COMP <~ comp_1 + comp_2 + comp_3
    LIKE <~ like_1 + like_2 + like_3
    CUSA <~ cusa
    CUSL <~ cusl_1 + cusl_2 + cusl_3
  "
  fit <- cSEM::csem(.data = d, .model = model, .id = "servicetype", .tolerance = 1e-13, .iter_max = 5000,
                    .PLS_modes = list(COMP = "modeA", LIKE = "modeB", CUSA = "modeA", CUSL = "modeA"))
  set.seed(1)
  b <- cSEM::testMGD(fit, .approach_mgd = "Chin", .parameters_to_compare = "CUSA ~ COMP + LIKE\nCUSL ~ COMP + LIKE + CUSA",
                     .R_permutation = 10, .handle_inadmissibles = "drop", .seed = 1, .verbose = FALSE)
  ts <- b$Chin$Test_statistic[["1_2"]]
  ours <- stats::setNames(a$paths$diff, paste(a$paths$target, "~", a$paths$source))
  # The bound of ADR-0009, decision 6.
  expect_lt(max(abs(ours[names(ts)] - ts)), 1e-10)
})

test_that("aw_test_mga_perm() draws its seed from the caller's stream and restores it", {
  skip_if_not_installed("seminr")
  m <- perm_mobi()$model
  cond <- seminr::mobi$CUSL1 < 8
  set.seed(6)
  r1 <- aw_test_mga_perm(m, cond, nperm = 15)
  after <- .Random.seed
  set.seed(6)
  expect_identical(r1$seed, sample.int(100000, 1))
  expect_identical(.Random.seed, after)
  set.seed(77)
  before <- .Random.seed
  expect_identical(aw_test_mga_perm(m, cond, nperm = 15, seed = r1$seed), r1)
  expect_identical(.Random.seed, before)
  # Without a random-number state before a seeded call, none after it.
  rm(".Random.seed", envir = globalenv())
  expect_identical(aw_test_mga_perm(m, cond, nperm = 15, seed = r1$seed), r1)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  set.seed(1)
  # MICOM draws the same permutations from the same seed.
  mi <- aw_test_micom(m, cond, nperm = 15, seed = r1$seed)
  expect_identical(mi$seed, r1$seed)
})

test_that("permutations with an indicator constant within a group are left out on both paths", {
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
  a <- aw_test_mga_perm(m, cond, nperm = 40, seed = 1)
  b <- arwad:::aw_mgaperm_impl(m, cond, 40, 0.05, 1, FALSE)
  expect_true(a$native)
  expect_identical(perm_fields(a), perm_fields(b))
  # Within-group standardized x3 takes two values per original group, so a
  # permuted group is constant when it holds the 1s of only one group.
  z <- arwad:::aw_mgaperm_data(m, c("x1", "x2", "x3", "y1", "y2", "y3"), cond)$x3
  flat <- vapply(1:40, function(u) {
    set.seed(1 + u)
    g <- cond[sample.int(n)]
    length(unique(z[g])) == 1L || length(unique(z[!g])) == 1L
  }, NA)
  expect_identical(is.na(a$permutations[, 1L]), flat)
  expect_identical(a$kept, as.numeric(sum(!flat)))
})

test_that("a model outside the compiled engine's subset is estimated by seminr, with a message", {
  skip_if_not_installed("seminr")
  mo <- perm_mobi()
  m <- suppressMessages(seminr::estimate_pls(seminr::mobi, mo$mm, mo$sm, inner_weights = seminr::path_factorial))
  cond <- seminr::mobi$CUSL1 < 8
  expect_message(a <- aw_test_mga_perm(m, cond, nperm = 5, seed = 3), "cannot estimate this model")
  expect_false(a$native)
  expect_identical(a, arwad:::aw_mgaperm_impl(m, cond, 5, 0.05, 3, FALSE))
})

test_that("aw_test_mga_perm() rejects what it cannot test, and prints its table", {
  skip_if_not_installed("seminr")
  mo <- perm_mobi()
  cond <- seminr::mobi$CUSL1 < 8
  expect_error(aw_test_mga_perm(list(), cond), "estimated by seminr::estimate_pls")
  expect_error(aw_test_mga_perm(mo$model, cond[-1L]), "one element per case")
  expect_error(aw_test_mga_perm(mo$model, replace(cond, 3L, NA)), "logical vector without NA")
  expect_error(aw_test_mga_perm(mo$model, seq_len(250) <= 2L), "at least 3 cases")
  expect_error(aw_test_mga_perm(mo$model, cond, nperm = 0), "'nperm'")
  expect_error(aw_test_mga_perm(mo$model, cond, alpha = 1), "'alpha'")
  expect_error(aw_test_mga_perm(mo$model, cond, seed = "a"), "'seed'")
  mm2 <- seminr::constructs(seminr::composite("COMP", seminr::multi_items("comp_", 1:3)),
                            seminr::composite("LIKE", seminr::multi_items("like_", 1:3)),
                            seminr::composite("CUSA", seminr::single_item("cusa")),
                            seminr::composite("CUSL", seminr::multi_items("cusl_", 1:3)))
  sm2 <- seminr::relationships(seminr::paths(from = c("COMP", "LIKE"), to = c("CUSA", "CUSL")),
                               seminr::paths(from = "CUSA", to = "CUSL"))
  miss <- suppressMessages(seminr::estimate_pls(seminr::corp_rep_data, mm2, sm2, missing_value = "-99"))
  expect_error(aw_test_mga_perm(miss, seminr::corp_rep_data$servicetype == 1), "complete numeric data")
  d <- seminr::mobi
  d$CUSCO[cond] <- 5
  flat <- suppressMessages(seminr::estimate_pls(d, mo$mm, mo$sm))
  expect_error(aw_test_mga_perm(flat, cond), "Group 1 cannot be estimated: CUSCO has the same value")
  bad <- mo$model
  bad$rawdata$IMAG1 <- NULL
  expect_error(aw_test_mga_perm(bad, cond), "Every indicator of the model must be a column of its data")
  mm_h <- seminr::constructs(seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
                             seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
                             seminr::higher_composite("IE", c("Image", "Expectation")),
                             seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)))
  mh <- suppressMessages(seminr::estimate_pls(seminr::mobi, mm_h, seminr::relationships(seminr::paths(from = "IE", to = "Satisfaction"))))
  expect_error(aw_test_mga_perm(mh, cond), "higher-order constructs")
  r <- aw_test_mga_perm(mo$model, cond, nperm = 20, seed = 2)
  out <- utils::capture.output(p <- print(r))
  expect_true(any(grepl("Chin & Dibbern", out, fixed = TRUE)))
  expect_true(any(grepl("Satisfaction -> Complaints", out, fixed = TRUE)))
  expect_identical(p, r)
})
