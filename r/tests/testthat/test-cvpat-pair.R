test_that("PAIR-1 CVPAT case keys must establish a one-to-one ordered match", {
  check <- function(a, b = a) arwad:::aw_cvpat_check_ids(list(established = a, alternative = b))
  expect_identical(check(c("01", "1")), 2L)
  expect_identical(check(3:1, c(a = 3, b = 2, c = 1)), 3L)
  expect_identical(check(c(1, 2^53 - 1)), 2L)
  expect_error(arwad:::aw_cvpat_check_ids(list(1:2, 1:2)), "named")
  expect_error(arwad:::aw_cvpat_check_ids(list(established = 1:2, established = 1:2)), "named")
  for (x in list(NULL, integer(), TRUE, factor("a"), matrix(1), NA_character_,
                 "", " \t", 0, -1, 0.5, NaN, Inf, 2^53, c(1, 1))) {
    expect_error(check(x), "IDs")
  }
  expect_error(check(1:2, c(1, 1)), "unique")
  expect_error(check("1", 1), "same kind")
  expect_error(check(1:2, 1:3), "different sets")
  expect_error(check(c("a", "b"), c("a", "B")), "different sets")
  failure <- function(a, b) tryCatch(check(a, b), aw_cvpat_pair_error = identity)
  err <- failure(c("private", "b"), c("b", "private"))
  expect_identical(err$reason, "case_order")
  expect_null(conditionCall(err))
  expect_match(conditionMessage(err), "row order")
  expect_false(grepl("private", conditionMessage(err)))
  expect_identical(failure(1:2, 1:3)$reason, "case_set")
  expect_identical(failure(c(1, 1), c(1, 1))$reason, "duplicate_ids")
  expect_identical(failure(1, 0)$reason, "invalid_ids")
})

test_that("PAIR-1 ordered ID acceptance agrees with the small exhaustive reference", {
  pairs <- expand.grid(0:3, 0:3, 0:3, 0:3)
  ok <- apply(pairs, 1L, function(x) {
    ids <- list(established = x[1:2], alternative = x[3:4])
    tryCatch(arwad:::aw_cvpat_check_ids(ids) == 2L, aw_cvpat_pair_error = function(e) FALSE)
  })
  ref <- with(pairs, Var1 > 0 & Var2 > 0 & Var1 != Var2 & Var1 == Var3 & Var2 == Var4)
  expect_identical(unname(ok), ref)
  expect_equal(sum(ok), 6)
})

test_that("PAIR-2 CVPAT verifies per-target membership and observed values by name", {
  x <- data.frame(x = 1:3, y = 2:4, z = 4:6)
  m <- list(smMatrix = cbind(source = c("X", "X"), target = c("Y", "Z")),
            mmMatrix = cbind(construct = c("X", "Y", "Z"), measurement = names(x), type = "A"),
            rawdata = x, data = as.matrix(x))
  ids <- list(established = 1:3, alternative = 1:3)
  check <- function(other) arwad:::aw_cvpat_check_pair(m, other, ids)
  b <- m
  b$mmMatrix <- b$mmMatrix[3:1, ]
  b$smMatrix <- b$smMatrix[2:1, ]
  b$rawdata <- b$rawdata[3:1]
  b$rawdata$x <- b$data[, "x"] <- 10:12
  expect_identical(check(b), 3L)

  # Unit weights are a mode of their own.
  b <- m
  b$mmMatrix[2, "type"] <- "UNIT"
  expect_identical(arwad:::aw_cvpat_check_pair(b, b, ids), 3L)
  expect_error(check(b), "modes")

  reason <- function(other) tryCatch(check(other), aw_cvpat_pair_error = function(e) e$reason)
  b <- m
  b$mmMatrix[2:3, "construct"] <- c("Z", "Y")
  expect_error(check(b), "assignments")
  expect_identical(reason(b), "target_definition")
  b <- m
  b$mmMatrix[2, "type"] <- "B"
  expect_error(check(b), "modes")
  b <- m
  b$mmMatrix[3, "measurement"] <- "y"
  expect_error(check(b), "ambiguous")
  b <- m
  b$smMatrix[1, "target"] <- "Overall"
  expect_error(check(b), "ambiguous")
  b <- m
  b$mmMatrix <- cbind(b$mmMatrix, type = "B")
  expect_error(check(b), "definitions")
  b <- m
  b$smMatrix <- cbind(b$smMatrix, target = "X")
  expect_error(check(b), "definitions")
  b <- m
  b$mmMatrix[1, c("construct", "type")] <- c("Y", "B")
  expect_error(arwad:::aw_cvpat_check_pair(b, b, ids), "one measurement mode")
  b <- m
  b$rawdata$y <- c(TRUE, FALSE, TRUE)
  c_numeric <- b
  c_numeric$rawdata$y <- c(1, 0, 1)
  expect_error(arwad:::aw_cvpat_check_pair(c_numeric, b, ids), "numeric target columns")
  for (field in c("data", "rawdata")) {
    b <- m
    b[[field]] <- b[[field]][3:1, ]
    expect_error(check(b), "observations differ")
    expect_identical(reason(b), "target_values")
    b[[field]][1, "y"] <- Inf
    expect_error(check(b), "finite")
    b[[field]] <- m[[field]][-3, ]
    expect_error(check(b), "counts")
    expect_identical(reason(b), "row_count")
    b[[field]] <- m[[field]][, -3]
    expect_error(check(b), "columns")
    expect_identical(reason(b), "target_columns")
  }
})

# Two models of the mobi data with the same targets.
cvpat_rivals <- function() {
  mm <- seminr::constructs(
    seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
    seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
    seminr::composite("Value", seminr::multi_items("PERV", 1:2)),
    seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3))
  )
  fit <- function(sm, data = seminr::mobi) suppressMessages(seminr::estimate_pls(data, mm, sm))
  sm1 <- seminr::relationships(
    seminr::paths(from = "Image", to = c("Value", "Satisfaction")),
    seminr::paths(from = "Value", to = "Satisfaction")
  )
  sm2 <- seminr::relationships(
    seminr::paths(from = c("Image", "Expectation"), to = c("Value", "Satisfaction")),
    seminr::paths(from = "Value", to = "Satisfaction")
  )
  list(one = fit(sm1), two = fit(sm2), shuffled = fit(sm2, seminr::mobi[c(2:1, 3:250), ]), short = fit(sm2, seminr::mobi[1:200, ]))
}

test_that("PAIR-4 with the same folds each loss is that of the model's own cross-validation after the same seed", {
  skip_if_no_engines()
  skip_if_not_installed("seminr")
  skip_if_not(arwad:::aw_seminr_260(), "seminr before 2.6.0")
  m <- cvpat_rivals()
  # seminr alone: the losses of one model, after the seed.
  own <- function(model, technique, folds, reps) {
    set.seed(7)
    targets <- unique(model$smMatrix[, "target"])
    loss <- 0
    for (r in seq_len(reps)) {
      e <- suppressMessages(seminr::predict_pls(model, technique = technique, noFolds = folds))$items$PLS_out_of_sample_residuals
      loss <- loss + vapply(targets, function(k) rowMeans(e[, model$mmMatrix[model$mmMatrix[, "construct"] == k, "measurement"]]^2), numeric(nrow(e)))
    }
    c(colMeans(loss), Overall = mean(loss)) / reps
  }
  for (cfg in list(list(seminr::predict_DA, 10L, 1L, 1L), list(seminr::predict_EA, 7L, 3L, 2L))) {
    got <- aw_assess_cvpat_compare(m$one, m$two, nboot = 50, seed = 7, technique = cfg[[1L]], noFolds = cfg[[2L]],
                                   reps = cfg[[3L]], cores = cfg[[4L]], same_folds = TRUE)
    expect_equal(got[, 1L], own(m$one, cfg[[1L]], cfg[[2L]], cfg[[3L]]), tolerance = 1e-12)
    expect_equal(got[, 2L], own(m$two, cfg[[1L]], cfg[[2L]], cfg[[3L]]), tolerance = 1e-12)
    expect_equal(got[, 3L], got[, 1L] - got[, 2L], tolerance = 1e-9)
    expect_match(attr(got, "comment"), "same training cases")
  }
  # So a model does not differ from itself, and with folds of its own it does.
  expect_no_warning(self <- aw_assess_cvpat_compare(m$one, m$one, nboot = 50, noFolds = 5, same_folds = TRUE))
  expect_identical(unname(self[, 3L]), c(0, 0, 0))
  expect_true(all(is.na(self[, 4:5])))
  expect_true(all(aw_assess_cvpat_compare(m$one, m$one, nboot = 50, noFolds = 5, same_folds = FALSE)[, 3L] != 0))
  # Also where seminr makes the predictions.
  ints <- aw_pls_fit_interaction_models()[[1L]]
  self <- suppressMessages(aw_assess_cvpat_compare(ints, ints, nboot = 20, noFolds = 5, same_folds = TRUE))
  expect_true(all(self[, 3L] == 0))
  # The random numbers go on as if one model had been predicted.
  set.seed(4)
  a <- aw_assess_cvpat_compare(m$one, m$two, nboot = 20, seed = NULL, noFolds = 5, same_folds = TRUE)
  after <- .Random.seed
  expect_identical(a, aw_assess_cvpat_compare(m$one, m$two, nboot = 20, seed = 4, noFolds = 5, same_folds = TRUE))
  expect_identical(.Random.seed, after)
})

test_that("PAIR-5 with the same folds exchanging the models changes only the signs", {
  skip_if_no_engines()
  skip_if_not_installed("seminr")
  skip_if_not(arwad:::aw_seminr_260(), "seminr before 2.6.0")
  m <- cvpat_rivals()
  for (reps in 1:2) {
    a <- aw_assess_cvpat_compare(m$one, m$two, nboot = 100, noFolds = 10, reps = reps, same_folds = TRUE)
    b <- aw_assess_cvpat_compare(m$two, m$one, nboot = 100, noFolds = 10, reps = reps, same_folds = TRUE)
    expect_identical(unname(b[, 2:1]), unname(a[, 1:2]))
    expect_identical(unname(b[, 3:4]), -unname(a[, 3:4]))
    expect_identical(b[, 5L], a[, 5L])
  }
})

test_that("PAIR-2 with the same folds the rows of both models have to hold the same cases", {
  skip_if_no_engines()
  skip_if_not_installed("seminr")
  skip_if_not(arwad:::aw_seminr_260(), "seminr before 2.6.0")
  m <- cvpat_rivals()
  reason <- function(...) tryCatch(aw_assess_cvpat_compare(m$one, ..., nboot = 20, noFolds = 5), aw_cvpat_pair_error = function(e) e$reason)
  set.seed(1)
  before <- .Random.seed
  expect_identical(reason(m$shuffled, same_folds = TRUE), "target_values")
  expect_identical(reason(m$short, same_folds = TRUE), "row_count")
  expect_error(aw_assess_cvpat_compare(m$one, m$short, same_folds = TRUE), "different numbers of cases")
  for (x in list(NA, 1, "yes", c(TRUE, TRUE), NULL)) {
    expect_error(aw_assess_cvpat_compare(m$one, m$two, same_folds = x), "TRUE or FALSE")
  }
  expect_identical(.Random.seed, before)
  # Missing values are replaced in both models: the targets agree, so the comparison goes on.
  holes <- seminr::mobi
  holes[3, "CUSA1"] <- holes[5, "IMAG2"] <- -99
  refit <- function(model) suppressMessages(seminr::estimate_pls(holes, model$measurement_model, model$structural_model, missing_value = -99))
  expect_false(anyNA(aw_assess_cvpat_compare(refit(m$one), refit(m$two), nboot = 20, noFolds = 5, same_folds = TRUE)))
  # The engine reads rawdata, so it has to agree as well.
  other <- m$two
  other$rawdata <- other$rawdata[rev(seq_len(nrow(other$rawdata))), ]
  expect_identical(reason(other, same_folds = TRUE), "shared_values")
  other$rawdata <- other$rawdata[-1L, ]
  expect_identical(reason(other, same_folds = TRUE), "row_count")
  # Two cases with the same answers on the targets change places: another shared indicator shows it.
  mobi <- seminr::mobi
  targets <- grep("^(CUSA|PERV)", names(mobi))
  key <- do.call(paste, mobi[targets])
  pair <- which(key == key[anyDuplicated(key)])[1:2]
  stopifnot(any(mobi[pair[1L], paste0("IMAG", 1:5)] != mobi[pair[2L], paste0("IMAG", 1:5)]))
  swapped <- mobi
  swapped[pair, ] <- mobi[rev(pair), ]
  moved <- suppressMessages(seminr::estimate_pls(swapped, m$two$measurement_model, m$two$structural_model))
  expect_identical(reason(moved, same_folds = TRUE), "shared_values")
  # With identifiers the inputs of the two models may differ.
  ids <- list(established = seq_len(nrow(mobi)), alternative = seq_len(nrow(mobi)))
  expect_false(anyNA(aw_assess_cvpat_compare(m$one, moved, nboot = 20, noFolds = 5, same_folds = TRUE, case_ids = ids)))
})

test_that("PAIR-6 models that predict the same have nothing to test, in any unit of measurement", {
  skip_if_no_engines()
  skip_if_not_installed("seminr")
  skip_if_not(arwad:::aw_seminr_260(), "seminr before 2.6.0")
  block <- list(Image = seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
                Expectation = seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
                Value = seminr::composite("Value", seminr::multi_items("PERV", 1:2)),
                Satisfaction = seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)))
  build <- function(order, first, unit) {
    suppressMessages(seminr::estimate_pls(seminr::mobi * unit, do.call(seminr::constructs, unname(block[order])),
      seminr::relationships(seminr::paths(from = first, to = c("Value", "Satisfaction")),
                            seminr::paths(from = "Value", to = "Satisfaction"))))
  }
  for (unit in c(1e-3, 1, 1e3)) {
    # The same model with its constructs in another order: only the rounding differs.
    one <- build(c("Image", "Expectation", "Value", "Satisfaction"), c("Image", "Expectation"), unit)
    two <- build(c("Expectation", "Satisfaction", "Image", "Value"), c("Expectation", "Image"), unit)
    expect_no_warning(r <- aw_assess_cvpat_compare(one, two, nboot = 50, noFolds = 10, same_folds = TRUE))
    expect_identical(unname(r[, "Diff"]), c(0, 0, 0))
    expect_true(all(is.na(r[, 4:5])))
    # A real difference is still tested, and the unit does not matter.
    small <- build(c("Image", "Value", "Satisfaction"), "Image", unit)
    real <- aw_assess_cvpat_compare(small, one, nboot = 50, noFolds = 10, same_folds = TRUE)
    expect_false(anyNA(real))
    if (unit == 1e-3) first <- real
    expect_equal(real[, 4:5], first[, 4:5], tolerance = 1e-9)
  }
})

test_that("PAIR-6 a question with large numbers does not hide a difference in another one", {
  skip_if_no_engines()
  skip_if_not_installed("seminr")
  skip_if_not(arwad:::aw_seminr_260(), "seminr before 2.6.0")
  one <- function(name, item) seminr::composite(name, seminr::single_item(item))
  path <- function(...) seminr::relationships(seminr::paths(from = "A", to = "M"), seminr::paths(from = c(...), to = "Y"))
  fit <- function(d, ...) suppressMessages(seminr::estimate_pls(d, seminr::constructs(...), path(if (...length() == 3L) "M" else c("M", "B"))))
  compare <- function(a, b) aw_assess_cvpat_compare(a, b, nboot = 50, noFolds = 10, same_folds = TRUE)
  for (unit in c(1, 1e5, 1e7)) {
    d <- seminr::mobi
    d$PERV1 <- d$PERV1 * unit
    # Both models predict M from A alone. Only Y has one more predictor in the second.
    r <- compare(fit(d, one("A", "IMAG1"), one("M", "PERV1"), one("Y", "CUSA1")),
                 fit(d, one("A", "IMAG1"), one("B", "CUEX1"), one("M", "PERV1"), one("Y", "CUSA1")))
    expect_identical(unname(r["M", "Diff"]), 0)
    expect_true(all(is.na(r["M", 4:5])))
    expect_false(anyNA(r[c("Y", "Overall"), ]))
    expect_equal(r["Overall", "Diff"], r["Y", "Diff"] / 2, tolerance = 1e-12)
  }
  # One indicator of a target in another unit, and one case with an impossible value.
  m <- cvpat_rivals()
  refit <- function(model, d) suppressMessages(seminr::estimate_pls(d, model$measurement_model, model$structural_model))
  d <- seminr::mobi
  d$CUSA2 <- d$CUSA2 * 1e7
  expect_false(anyNA(compare(refit(m$one, d), refit(m$two, d))))
  d <- seminr::mobi
  d$CUSA1[10] <- 1e6
  expect_false(anyNA(compare(refit(m$one, d), refit(m$two, d))))
})

test_that("the user is told once that the second model gets folds of its own", {
  skip_if_no_engines()
  skip_if_not_installed("seminr")
  skip_if_not(arwad:::aw_seminr_260(), "seminr before 2.6.0")
  m <- cvpat_rivals()
  state <- arwad:::aw_state
  old <- state$told_folds
  on.exit(state$told_folds <- old)
  state$told_folds <- NULL
  expect_no_message(aw_assess_cvpat_compare(m$one, m$two, nboot = 20, noFolds = 5, same_folds = FALSE))
  expect_no_message(aw_assess_cvpat_compare(m$one, m$two, nboot = 20, noFolds = 5, same_folds = TRUE))
  expect_message(aw_assess_cvpat_compare(m$one, m$two, nboot = 20, noFolds = 5), "same_folds = TRUE")
  expect_no_message(aw_assess_cvpat_compare(m$one, m$two, nboot = 20, noFolds = 5))
})
