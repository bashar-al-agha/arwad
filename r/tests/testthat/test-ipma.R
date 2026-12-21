# aw_assess_ipma(): docs/adr/0013-ipma.md.

ipma_run <- function(f) {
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
    }), error = function(e) structure(conditionMessage(e), class = "ipma_error"))
  list(value = v, messages = msg, warnings = w)
}

ipma_mobi <- function() {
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

test_that("aw_assess_ipma() is seminrExtras::assess_ipma() bit for bit on the test models", {
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras")
  fits <- c(aw_pls_fit_models(), aw_pls_fit_interaction_models())
  same <- crashed <- 0L
  for (k in seq_along(fits)) {
    m <- fits[[k]]
    for (t in unique(m$smMatrix[, "target"])) {
      lims <- if (k %% 2L == 0L) c(1, 7) else c(0, 10)
      r <- ipma_run(function() seminrExtras::assess_ipma(m, target = t, scale_min = lims[1], scale_max = lims[2]))
      a <- ipma_run(function() aw_assess_ipma(m, target = t, scale_min = lims[1], scale_max = lims[2]))
      if (inherits(r$value, "ipma_error") && r$value == "arguments imply differing number of rows: 0, 1") {
        # seminrExtras 1.0.4 stops when two constructs remain (ADR-0013).
        crashed <- crashed + 1L
        expect_s3_class(a$value, "cipma_analysis")
        expect_identical(length(a$value$constructs), 1L)
        next
      }
      same <- same + 1L
      expect_identical(a, r, label = paste(names(fits)[k], t))
    }
  }
  expect_gte(same, 480L)
  expect_lte(crashed, 20L)
})

test_that("the formulas", {
  skip_if_not_installed("seminr")
  m <- ipma_mobi()
  a <- aw_assess_ipma(m, target = "Loyalty", scale_min = 1, scale_max = 10)
  # Performance: outer-weighted mean of the indicators' means rescaled to 0-100.
  w <- m$outer_weights[paste0("IMAG", 1:5), "Image"]
  cm <- (colMeans(m$data[, paste0("IMAG", 1:5)]) - 1) / 9 * 100
  expect_identical(a$performance[["Image"]], sum(w * cm) / sum(w))
  # Standardized importance: the total effects; unstandardized: the total
  # effects of the paths rescaled with the 0-100 scores' standard deviations.
  B <- m$path_coef
  Tt <- solve(diag(5) - B) - diag(1, 5)
  expect_identical(a$importance_std, Tt[c("Image", "Expectation", "Value", "Satisfaction"), "Loyalty"])
  sc <- function(j, it) {
    wj <- m$outer_weights[it, j]
    drop(((as.matrix(m$data[, it]) - 1) / 9 * 100) %*% wj) / sum(wj)
  }
  s <- c(Image = stats::sd(sc("Image", paste0("IMAG", 1:5))), Satisfaction = stats::sd(sc("Satisfaction", paste0("CUSA", 1:3))),
         Loyalty = stats::sd(sc("Loyalty", paste0("CUSL", 1:3))))
  expect_equal(a$importance_unstd[["Satisfaction"]], B["Satisfaction", "Loyalty"] * s[["Loyalty"]] / s[["Satisfaction"]],
               tolerance = 1e-14)
  expect_identical(a$classification$High_Importance, unname(a$importance_unstd >= mean(a$importance_unstd)))
  expect_identical(a$classification$Importance, round(unname(a$importance_unstd), 4))
  expect_null(a$nca)
  expect_identical(a$pls_model, m)
})

test_that("two constructs: seminrExtras stops, Arwad returns the analysis", {
  skip_if_not_installed("seminr")
  mm <- seminr::constructs(seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
                           seminr::composite("Loyalty", seminr::multi_items("CUSL", 1:3)))
  m <- suppressMessages(seminr::estimate_pls(seminr::mobi, mm, seminr::relationships(seminr::paths(from = "Image", to = "Loyalty"))))
  a <- aw_assess_ipma(m, target = "Loyalty", scale_max = 10)
  expect_identical(unname(a$importance_std), m$path_coef["Image", "Loyalty"])
  expect_identical(a$classification$Priority, "Important driver")
  w <- m$outer_weights[paste0("IMAG", 1:5), "Image"]
  expect_identical(a$performance[["Image"]], sum(w * ((colMeans(m$data[, paste0("IMAG", 1:5)]) - 1) / 9 * 100)) / sum(w))
  sdi <- stats::sd(drop(((as.matrix(m$data[, paste0("IMAG", 1:5)]) - 1) / 9 * 100) %*% w) / sum(w))
  wl <- m$outer_weights[paste0("CUSL", 1:3), "Loyalty"]
  sdl <- stats::sd(drop(((as.matrix(m$data[, paste0("CUSL", 1:3)]) - 1) / 9 * 100) %*% wl) / sum(wl))
  expect_equal(a$importance_unstd[["Image"]], m$path_coef["Image", "Loyalty"] * sdl / sdi, tolerance = 1e-14)
  expect_identical(a$classification$Importance, round(unname(a$importance_unstd), 4))
  skip_if_not_installed("seminrExtras")
  expect_error(seminrExtras::assess_ipma(m, target = "Loyalty", scale_max = 10), "differing number of rows", fixed = TRUE)
})

test_that("checks, messages and warnings are seminrExtras'", {
  skip_if_not_installed("seminr")
  mm <- seminr::constructs(
    seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
    seminr::composite("Q", seminr::multi_items("PERQ", 1:7), weights = seminr::mode_B),
    seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)),
    seminr::composite("Loyalty", seminr::multi_items("CUSL", 1:3)),
    seminr::interaction_term(iv = "Image", moderator = "Q", method = seminr::two_stage))
  d <- seminr::mobi
  d$PERQ3 <- 11 - d$PERQ3
  d$IMAG2[c(4, 40)] <- NA
  m <- suppressMessages(seminr::estimate_pls(d, mm, seminr::relationships(
    seminr::paths(from = c("Image", "Image*Q"), to = "Satisfaction"),
    seminr::paths(from = c("Satisfaction", "Q"), to = "Loyalty"))))
  a <- ipma_run(function() aw_assess_ipma(m, target = "Satisfaction", scale_max = 10))
  expect_identical(a$messages, "Excluding interaction term(s) from IPMA: Image*Q\n")
  expect_match(a$warnings, "^Negative outer weights detected for: Q\\. IPMA performance rescaling")
  expect_identical(a$value$negative_weight_constructs, "Q")
  expect_error(aw_assess_ipma(m, target = "Image"), "No constructs have a non-zero total effect on 'Image'.", fixed = TRUE)
  expect_error(aw_assess_ipma(m, target = "Nope"), "target 'Nope' not found in model constructs: Image, Image*Q, Satisfaction, Q, Loyalty",
               fixed = TRUE)
  expect_error(aw_assess_ipma(m, target = "Loyalty", scale_min = 3, scale_max = 3), "scale_min must be less than scale_max.", fixed = TRUE)
  expect_error(aw_assess_ipma(seminr::mobi, target = "Loyalty"), "needs a model estimated", fixed = TRUE)
  expect_error(aw_assess_ipma(m, target = character(0)), "target must be one construct name.", fixed = TRUE)
  expect_error(aw_assess_ipma(m, target = "Image*Q"), "target cannot be an interaction term.", fixed = TRUE)
  expect_error(aw_assess_ipma(m, target = "Loyalty", scale_max = Inf), "scale_min and scale_max must be numbers.", fixed = TRUE)
  skip_if_not_installed("seminrExtras")
  for (args in list(list(target = "Satisfaction", scale_max = 10), list(target = "Loyalty", scale_max = 10), list(target = "Image"),
                    list(target = "Nope", scale_min = 3, scale_max = 3), list(target = "Loyalty", scale_min = 3, scale_max = 3),
                    list(target = "Satisfaction", scale_min = 2L, scale_max = 9L))) {
    expect_identical(ipma_run(function() do.call(aw_assess_ipma, c(list(m), args))),
                     ipma_run(function() do.call(seminrExtras::assess_ipma, c(list(m), args))))
  }
})

# Platform diagnostics (temporary): which way of forming the 0-100 construct
# scores, and of the Anderson-Darling sum, equals the reference on this
# platform. On x86-64 all agree; a failure's message names the variants that
# match where they do not (64-bit ARM: no long double, fused BLAS).
test_that("diagnostic: score products and sums as the references form them", {
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras")
  m <- aw_pls_fit_models()[["mobi_ecsi_core"]]
  r <- seminrExtras::assess_ipma(m, target = "Value")
  keep <- m$constructs
  mm <- m$mmMatrix
  W <- m$outer_weights
  X <- m$data
  items <- function(j) unname(mm[mm[, "construct"] == j, "measurement"])
  B <- m$path_coef[keep, keep]
  form <- list(
    gemv = function(R, w) drop(R %*% w) / sum(w),
    gemm = function(R, w) drop(R %*% matrix(w, ncol = 1L)) / sum(w),
    crossprod = function(R, w) drop(crossprod(t(R), w)) / sum(w),
    rowsums = function(R, w) rowSums(R * rep(w, each = nrow(R))) / sum(w),
    tw = function(R, w) drop(t(w %*% t(R))) / sum(w),
    wn = function(R, w) drop(R %*% (w / sum(w))))
  hit <- vapply(form, function(f) {
    S <- vapply(keep, function(j) {
      it <- items(j)
      f((as.matrix(X[, it, drop = FALSE]) - 1) / 6 * 100, W[it, j])
    }, numeric(nrow(X)))
    sds <- apply(S, 2L, stats::sd)
    Bu <- B
    for (i in seq_along(keep)) for (j in seq_along(keep)) Bu[i, j] <- B[i, j] * sds[j] / sds[i]
    Tu <- solve(diag(length(keep)) - Bu) - diag(1, length(keep))
    identical(unname(Tu[names(r$importance_unstd), "Value"]), unname(r$importance_unstd))
  }, NA)
  expect_identical(hit[["gemv"]], TRUE, label = paste("IPMA score variants matching:", paste(names(hit)[hit], collapse = ",")))
  skip_if_not_installed("nortest")
  set.seed(2)
  x <- stats::rnorm(250)
  ad <- nortest::ad.test(x)$statistic
  xs <- sort(x)
  n <- length(xs)
  p <- stats::pnorm((xs - mean(xs)) / stats::sd(xs))
  i <- seq_len(n)
  h <- (2 * i - 1) * (log(p) + log(1 - rev(p)))
  v <- c(mean = -n - mean(h), sum = -n - sum(h) / n,
         alt = -n - sum((2 * i - 1) * log(p) + (2 * n + 1 - 2 * i) * log(1 - p)) / n)
  ok <- unname(v) == unname(ad)
  expect_identical(ok[1], TRUE, label = paste("AD variants matching nortest:", paste(names(v)[ok], collapse = ",")))
})
