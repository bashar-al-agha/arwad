# aw_assess_nca(): docs/adr/0014-nca.md.

nca_run <- function(f) {
  set.seed(20261222)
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
    }), error = function(e) structure(conditionMessage(e), class = "nca_error"))
  list(value = v, messages = msg, warnings = w, seed = get(".Random.seed", envir = globalenv()))
}

# seminrExtras' CR-FDH effect sizes in place of Arwad's where they agree
# within 1e-13 (ADR-0014: the last bits of that area are not recovered), so
# that everything else is compared bit for bit.
nca_as_reference <- function(a, r) {
  if (!inherits(a$value, "nca_analysis") || !inherits(r$value, "nca_analysis")) return(a)
  ea <- unclass(a$value$effect_sizes)
  er <- unclass(r$value$effect_sizes)
  if ("cr_fdh" %in% colnames(er) && identical(dim(ea), dim(er)) && max(abs(ea[, "cr_fdh"] - er[, "cr_fdh"])) <= 1e-13) {
    a$value$effect_sizes[, "cr_fdh"] <- er[, "cr_fdh"]
  }
  a
}

test_that("aw_assess_nca() is seminrExtras::assess_nca() on the test models (CR-FDH d within 1e-13)", {
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras")
  fits <- c(aw_pls_fit_models(), aw_pls_fit_interaction_models())
  n <- 0L
  for (k in seq_along(fits)) {
    m <- fits[[k]]
    # Every third model with a permutation test of 10 repetitions.
    tr <- if (k %% 3L == 0L) 10 else 0
    for (t in unique(m$smMatrix[, "target"])) {
      r <- nca_run(function() seminrExtras::assess_nca(m, target = t, test.rep = tr, seed = k))
      a <- nca_run(function() aw_assess_nca(m, target = t, test.rep = tr, seed = k))
      n <- n + 1L
      # seminrExtras can stop inside a permutation (ADR-0014, decision 4);
      # Arwad returns the analysis.
      if (inherits(r$value, "nca_error")) {
        expect_s3_class(a$value, "nca_analysis")
        next
      }
      a <- nca_as_reference(a, r)
      if (inherits(a$value, "nca_analysis")) a$value <- nca_gate_p(a$value, r$value, tr)
      expect_identical(a, r, label = paste(names(fits)[k], t))
    }
  }
  expect_gte(n, 500L)
})

test_that("the formulas, the bottleneck rules and the random-number contract", {
  skip_if_not_installed("seminr")
  mm <- seminr::constructs(
    seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
    seminr::composite("Value", seminr::multi_items("PERV", 1:2)),
    seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)))
  m <- suppressMessages(seminr::estimate_pls(seminr::mobi, mm, seminr::relationships(
    seminr::paths(from = c("Image", "Value"), to = "Satisfaction"))))
  x <- m$construct_scores[, "Image"]
  y <- m$construct_scores[, "Satisfaction"]
  # CE-FDH: the empty area above the running maximum, over the scope.
  o <- order(x)
  ux <- unique(x[o])
  cu <- vapply(ux, function(v) max(cummax(y[o])[x[o] <= v]), 1)
  d <- sum((max(y) - cu[-length(cu)]) * diff(ux)) / ((max(x) - min(x)) * (max(y) - min(y)))
  a <- aw_assess_nca(m, target = "Satisfaction", test.rep = 20, seed = 5)
  expect_identical(unclass(a$effect_sizes)["Image", "ce_fdh"], d)
  # set.seed(seed); for each ceiling, for each predictor, test.rep permutations.
  set.seed(5)
  for (k in 1:2) for (i in 1:2) for (r in 1:20) sample(y)
  s <- .Random.seed
  set.seed(1)
  aw_assess_nca(m, target = "Satisfaction", test.rep = 20, seed = 5)
  expect_identical(.Random.seed, s)
  # Bottleneck levels and the class of the result.
  expect_identical(a$bottleneck$ce_fdh$Satisfaction, seq(0, 100, length.out = 11))
  expect_identical(class(a), c("nca_analysis", "list"))
  expect_identical(attr(a$effect_sizes, "comment"), "NCA Effect Sizes (d >= 0.1 indicates a necessary condition)")
  expect_error(aw_assess_nca(seminr::mobi, target = "Satisfaction"), "needs a model estimated", fixed = TRUE)
})
