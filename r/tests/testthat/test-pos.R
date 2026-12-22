# aw_assess_pos(), aw_assess_pos_compare() and aw_pos_segments():
# docs/adr/0015-pls-pos.md.

pos_mobi <- function(data = seminr::mobi, ...) {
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
  suppressMessages(seminr::estimate_pls(data, mm, sm, ...))
}

# The first n cases of the ECSI data, with an indicator of Value on which only
# the cases `few` vary: a segment without any of them cannot be estimated.
pos_near_constant <- function(n, few) {
  d <- seminr::mobi[seq_len(n), ]
  d$PERV2 <- 5
  d$PERV2[few] <- rep_len(c(1, 9), length(few))
  suppressMessages(seminr::estimate_pls(d,
    seminr::constructs(
      seminr::composite("Image", seminr::multi_items("IMAG", 1:3)),
      seminr::composite("Value", seminr::multi_items("PERV", 1:2)),
      seminr::composite("Loyalty", seminr::multi_items("CUSL", 1:3))),
    seminr::relationships(
      seminr::paths(from = "Image", to = c("Value", "Loyalty")),
      seminr::paths(from = "Value", to = "Loyalty"))))
}

# The 159 test models, estimated once.
pos_fits <- local({
  fits <- NULL
  function() {
    if (is.null(fits)) fits <<- c(aw_pls_fit_models(), aw_pls_fit_interaction_models())
    fits
  }
})

# A call's value (or error), messages and warnings, and the random-number
# state after it.
pos_run <- function(f) {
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
    }), error = function(e) structure(conditionMessage(e), class = "pos_error"))
  list(value = v, messages = msg, warnings = w, seed = get(".Random.seed", envir = globalenv()))
}

# Which parts of two runs' outcomes differ, by name: seminr's models hold
# functions, which no test output should print.
pos_differences <- function(got, want) {
  if (identical(got, want)) return(character())
  parts <- c("messages", "warnings", "seed")
  out <- parts[!vapply(parts, function(p) identical(got[[p]], want[[p]]), NA)]
  a <- got$value
  b <- want$value
  if (is.list(a) && is.list(b)) {
    fields <- union(names(a), names(b))
    out <- c(out, fields[!vapply(fields, function(n) identical(a[[n]], b[[n]]), NA)])
  } else if (!identical(a, b)) {
    say <- function(v) if (is.list(v)) "a solution" else unclass(v)
    out <- c(out, paste("outcome:", say(a), "/", say(b)))
  }
  if (length(out)) out else "attributes"
}

expect_pos_same <- function(got, want, label) {
  expect_identical(pos_differences(got, want), character(), label = paste(label, "(differs in)"))
}

pos_unit_info <- function() {
  utils::capture.output(info <- aw_explain(arwad:::aw_pls_unit()))
  c(calls = sum(info$calls), bailouts = sum(info$bailouts))
}
# Other test files expect no bailout of the shared PLS kernel at all.
pos_unit_before <- pos_unit_info()

test_that("aw_assess_pos() is seminrExtras::assess_pos() bit for bit on the test models", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras", "1.0.4")
  skip_if_not(arwad:::aw_seminr_260(), "seminr before 2.6.0")
  fits <- pos_fits()
  solved <- 0L
  moved <- 0L
  for (k in seq_along(fits)) {
    args <- list(fits[[k]], K = if (k %% 4L == 0L) 3L else 2, nstart = 2, max_iter = 2, search_depth = 5, seed = k)
    theirs <- pos_run(function() do.call(seminrExtras::assess_pos, args))
    ours <- pos_run(function() do.call(aw_assess_pos, args))
    label <- paste0(names(fits)[k], " (model ", k, ")")
    # seminrExtras lost the call to a failing last segment (decision 5).
    lost <- inherits(theirs$value, "pos_error") && unclass(theirs$value) == "subscript out of bounds"
    if (lost || k %% 10L == 0L) {
      plain <- pos_run(function() do.call(arwad:::aw_pos_impl, c(args, list(min_segment_size = NULL, native = FALSE))))
      expect_pos_same(plain, ours, paste(label, "without the compiled kernel"))
    }
    if (lost) {
      expect_true(is.list(ours$value) || grepl("^PLS-POS failed to find a valid segmentation", ours$value), label = label)
      next
    }
    expect_pos_same(ours, theirs, label)
    if (is.list(theirs$value)) {
      solved <- solved + 1L
      moved <- moved + (theirs$value$iterations > 1L || !theirs$value$converged)
    }
  }
  # Solutions, most of them reached by moving cases one at a time.
  expect_gte(solved, 140L)
  expect_gte(moved, 100L)
  expect_gt(pos_unit_info()[["calls"]] - pos_unit_before[["calls"]], 1000)
})

test_that("the compiled and the plain search of PLS-POS give the same result", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  fits <- pos_fits()
  for (k in seq(3L, length(fits), by = 13L)) {
    run <- function(native) pos_run(function() {
      arwad:::aw_pos_impl(fits[[k]], K = 3, nstart = 1, max_iter = 2, search_depth = 6, min_segment_size = NULL, seed = k,
                          native = native)
    })
    expect_pos_same(run(TRUE), run(FALSE), paste0(names(fits)[k], " (model ", k, ")"))
  }
})

test_that("PLS-POS takes the arguments seminrExtras takes, and gives its result", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras", "1.0.4")
  m <- pos_mobi()
  cases <- list(
    `every candidate` = list(nstart = 1, max_iter = 4),
    `K integer` = list(K = 3L, nstart = 1L, max_iter = 1L),
    `four segments` = list(K = 4, nstart = 2, max_iter = 2, search_depth = 5),
    `fractional nstart` = list(nstart = 2.7, max_iter = 1),
    `fractional max_iter` = list(nstart = 1, max_iter = 2.7),
    `no iteration` = list(nstart = 2, max_iter = 0),
    `search_depth 0` = list(nstart = 1, max_iter = 3, search_depth = 0),
    `search_depth -1` = list(nstart = 1, max_iter = 3, search_depth = -1),
    `search_depth 1` = list(nstart = 1, max_iter = 10, search_depth = 1),
    `search_depth 1.5` = list(nstart = 1, max_iter = 10, search_depth = 1.5),
    `search_depth Inf` = list(nstart = 1, max_iter = 2, search_depth = Inf),
    `min_segment_size 0` = list(nstart = 1, max_iter = 2, min_segment_size = 0),
    `min_segment_size 2.7` = list(K = 3, nstart = 2, max_iter = 2, min_segment_size = 2.7),
    `min_segment_size 106` = list(nstart = 1, max_iter = 12, search_depth = 8, min_segment_size = 106, seed = 7),
    `min_segment_size 110.5` = list(nstart = 1, max_iter = 12, search_depth = 8, min_segment_size = 110.5, seed = 2),
    `fractional seed` = list(nstart = 1, max_iter = 1, seed = 1.9),
    `K 1` = list(K = 1), `K 2.5` = list(K = 2.5), `K NA` = list(K = NA), `K text` = list(K = "2"), `K TRUE` = list(K = TRUE),
    `K NULL` = list(K = NULL), `two K` = list(K = c(2, 3)), `K 1e5` = list(K = 1e5), `too many segments` = list(K = 26),
    `segments too large` = list(min_segment_size = 125.5), `segments far too large` = list(min_segment_size = 1e5),
    `every start fails` = list(nstart = 2.7, min_segment_size = 125), `seed text` = list(seed = "a"))
  for (nm in names(cases)) {
    args <- c(list(m), cases[[nm]])
    ours <- pos_run(function() do.call(aw_assess_pos, args))
    expect_pos_same(ours, pos_run(function() do.call(seminrExtras::assess_pos, args)), nm)
    # In these two a segment is as small as allowed: candidates were passed over.
    least <- c(`min_segment_size 106` = 106L, `min_segment_size 110.5` = 111L)[nm]
    if (!is.na(least)) expect_identical(min(ours$value$segment_sizes), unname(least), label = nm)
  }
})

test_that("PLS-POS handles models outside the compiled kernel's subset and treated data", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras", "1.0.4")
  holes <- seminr::mobi
  holes[cbind(c(3, 40, 77, 120, 200), c(2, 7, 11, 13, 5))] <- NA
  # The mean of IMAG1's other values is the code for missing values, 5: the
  # treated data hold it, and every segment is treated again.
  coded <- seminr::mobi
  coded$IMAG1 <- rep(c(3, 7, 5, 7, 3), 50)
  # A handler that changes data without missing values, by their quantiles.
  cap <- function(data, missing_value) {
    for (j in seq_along(data)) data[[j]] <- pmin(data[[j]], stats::quantile(data[[j]], 0.8))
    data
  }
  constructs3 <- function(term) seminr::constructs(
    seminr::composite("Image", seminr::multi_items("IMAG", 1:3)),
    seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
    term(iv = "Image", moderator = "Expectation"),
    seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)))
  paths3 <- seminr::relationships(seminr::paths(from = c("Image", "Expectation", "Image*Expectation"), to = "Satisfaction"))
  hoc <- function() suppressMessages(seminr::estimate_pls(seminr::mobi,
    seminr::constructs(
      seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
      seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
      seminr::higher_composite("Brand", c("Image", "Expectation"), method = seminr::two_stage),
      seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)),
      seminr::composite("Loyalty", seminr::multi_items("CUSL", 1:3))),
    seminr::relationships(
      seminr::paths(from = "Brand", to = c("Satisfaction", "Loyalty")),
      seminr::paths(from = "Satisfaction", to = "Loyalty"))))
  # `kernel`: whether the compiled kernel estimates the segments.
  cases <- list(
    `factorial scheme` = list(m = pos_mobi(inner_weights = seminr::path_factorial), kernel = FALSE),
    `higher-order construct` = list(m = hoc(), kernel = FALSE),
    `product indicators` = list(m = suppressMessages(seminr::estimate_pls(seminr::mobi, constructs3(function(iv, moderator)
      seminr::interaction_term(iv, moderator, method = seminr::product_indicator)), paths3)), kernel = FALSE),
    `orthogonal products` = list(m = suppressMessages(seminr::estimate_pls(seminr::mobi, constructs3(function(iv, moderator)
      seminr::interaction_term(iv, moderator, method = seminr::orthogonal)), paths3)), kernel = FALSE),
    `missing values` = list(m = pos_mobi(holes), kernel = TRUE),
    `missing values with a code` = list(m = suppressWarnings(pos_mobi(coded, missing_value = 5)), kernel = FALSE),
    `another handler of missing values` = list(m = pos_mobi(missing = cap), kernel = FALSE),
    `a matrix of data` = list(m = pos_mobi(as.matrix(seminr::mobi)), kernel = TRUE),
    `other settings` = list(m = pos_mobi(maxIt = 3000, stopCriterion = 5), kernel = TRUE))
  for (nm in names(cases)) {
    m <- cases[[nm]]$m
    expect_identical(!is.null(arwad:::aw_pos_setup(m, TRUE)$spec), cases[[nm]]$kernel, label = paste(nm, "in the kernel"))
    run <- function(f) pos_run(function() f(m, nstart = 1, max_iter = 2, search_depth = 5, seed = 3))
    expect_pos_same(run(aw_assess_pos), run(seminrExtras::assess_pos), nm)
  }
})

test_that("segments that cannot be estimated are handled as in seminrExtras", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras", "1.0.4")
  # Starts given up because a segment has a constant indicator; moves that
  # would leave one.
  m <- pos_near_constant(60, c(5, 25, 45))
  given_up <- 0L
  for (case in list(c(2, 1), c(2, 3), c(2, 5), c(2, 7), c(3, 8), c(3, 1))) {
    run <- function(f) pos_run(function() f(m, K = case[1L], nstart = 4, max_iter = 25, seed = case[2L]))
    ours <- run(aw_assess_pos)
    expect_pos_same(ours, run(seminrExtras::assess_pos), paste("constant indicator, K and seed", toString(case)))
    if (is.list(ours$value)) given_up <- given_up + sum(ours$value$all_objectives == -Inf)
  }
  expect_gt(given_up, 0L)
  # The last segment alone cannot be estimated after the reassignment:
  # seminrExtras 1.0.4 stops with an error of its own, Arwad gives the start
  # up and returns the best of the others (decision 5).
  m <- pos_near_constant(90, c(10, 30, 50, 70))
  run <- function(f, ...) pos_run(function() f(m, K = 2, nstart = 4, max_iter = 25, seed = 1, ...))
  ours <- run(aw_assess_pos)
  expect_s3_class(ours$value, "pos_analysis")
  expect_true(any(ours$value$all_objectives == -Inf))
  expect_pos_same(run(arwad:::aw_pos_impl, search_depth = NULL, min_segment_size = NULL, native = FALSE), ours, "plain search")
  theirs <- run(seminrExtras::assess_pos)
  if (inherits(theirs$value, "pos_error")) expect_identical(unclass(theirs$value), "subscript out of bounds")
  else expect_pos_same(ours, theirs, "seminrExtras without its error")

  # Consistent PLS undefined for small segments. In the second model a move
  # is accepted although the segment that receives the case cannot be
  # estimated with it: its old estimate stays, one case short.
  skip_if_not(arwad:::aw_seminr_260(), "seminr before 2.6.0")
  fits <- pos_fits()
  for (k in c(40L, 33L)) {
    run <- function(f) pos_run(function() f(fits[[k]], nstart = 2, max_iter = 3, seed = k))
    ours <- run(aw_assess_pos)
    expect_pos_same(ours, run(seminrExtras::assess_pos), names(fits)[k])
  }
  cases <- vapply(ours$value$segment_models, function(s) nrow(s$data), 0L)
  expect_identical(unname(ours$value$segment_sizes - cases), c(0L, 1L))
  # With warnings as errors, an inadmissible solution is a failed estimation.
  old <- options(warn = 2)
  on.exit(options(old))
  run <- function(f) tryCatch(f(fits[[19L]], K = 2, nstart = 2, max_iter = 1, search_depth = 10, seed = 2),
                              error = function(e) conditionMessage(e))
  ours <- run(aw_assess_pos)
  theirs <- run(seminrExtras::assess_pos)
  options(old)
  expect_true(identical(ours, theirs), label = "the outcome under options(warn = 2)")
})

test_that("ties are resolved as in seminrExtras", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras", "1.0.4")
  # Every case twice: each candidate has a twin with the same margin.
  m <- pos_mobi(seminr::mobi[rep(1:125, times = 2), ])
  for (K in 2:3) {
    run <- function(f) pos_run(function() f(m, K = K, nstart = 1, max_iter = 4, seed = 4))
    expect_pos_same(run(aw_assess_pos), run(seminrExtras::assess_pos), paste("duplicated cases, K", K))
  }
  # Two groups with opposite paths: several starts reach the same optimum,
  # and the first of them gives the result.
  set.seed(7)
  g <- rep(1:2, each = 30)
  x <- stats::rnorm(60)
  y <- ifelse(g == 1, 1, -1) * x + stats::rnorm(60, 0, 0.15)
  d <- data.frame(x1 = x + stats::rnorm(60, 0, 0.05), x2 = x + stats::rnorm(60, 0, 0.05),
                  y1 = y + stats::rnorm(60, 0, 0.05), y2 = y + stats::rnorm(60, 0, 0.05))
  m <- suppressMessages(seminr::estimate_pls(d,
    seminr::constructs(seminr::composite("X", c("x1", "x2")), seminr::composite("Y", c("y1", "y2"))),
    seminr::relationships(seminr::paths("X", "Y"))))
  run <- function(f) pos_run(function() f(m, K = 2, nstart = 5, seed = 1))
  ours <- run(aw_assess_pos)
  expect_pos_same(ours, run(seminrExtras::assess_pos), "tied starts")
  expect_gt(sum(ours$value$all_objectives == ours$value$objective), 1L)
  # The segments are the groups, but for a few cases near x = 0, and their
  # paths are close to -1 and 1 (pooled: 0.39).
  found <- sum(ours$value$segment_assignment == g)
  expect_gte(max(found, 60L - found), 54L)
  expect_equal(sort(vapply(ours$value$segment_paths, function(b) b["X", "Y"], 0)), c(-1, 1), tolerance = 0.05)
})

test_that("a PLS-POS solution is what its fields say", {
  skip_if_not_installed("seminr")
  m <- pos_mobi()
  set.seed(1)
  p <- aw_assess_pos(m, K = 3, nstart = 2, max_iter = 2, search_depth = 4, seed = 11)
  state <- .Random.seed
  expect_identical(class(p), c("pos_analysis", "list"))
  expect_identical(names(p), c("K", "segment_assignment", "segment_sizes", "segment_models", "segment_rsquared",
                               "segment_paths", "objective", "converged", "iterations", "nstart", "all_objectives",
                               "endogenous", "pls_model", "n_obs"))
  expect_identical(p$endogenous, c("Expectation", "Satisfaction", "Loyalty", "Value"))
  expect_identical(p$segment_sizes, stats::setNames(tabulate(p$segment_assignment, 3L), paste("Segment", 1:3)))
  expect_true(all(p$segment_sizes >= 10L))
  for (k in 1:3) {
    s <- suppressMessages(seminr::estimate_pls(m$data[p$segment_assignment == k, ], m$measurement_model, m$structural_model))
    expect_identical(p$segment_paths[[k]], s$path_coef)
    expect_identical(p$segment_models[[k]]$construct_scores, s$construct_scores)
    expect_identical(p$segment_rsquared[, k], s$rSquared["Rsq", p$endogenous])
  }
  expect_equal(p$objective, sum(p$segment_rsquared), tolerance = 1e-14)
  expect_identical(p$objective, max(p$all_objectives))
  expect_identical(aw_pos_segments(p), p$segment_models)
  # The random numbers: for each start, a segment for every case beyond the
  # segments' minimum sizes, then the shuffle of the labels.
  set.seed(11)
  for (s in 1:2) {
    free <- sample(1:3, 250 - 30, replace = TRUE)
    sample(c(rep(1:3, each = 10), free))
  }
  expect_identical(state, .Random.seed)
  # Only a finished search has converged: no later iteration changes it.
  long <- aw_assess_pos(m, nstart = 1, max_iter = 60, search_depth = 3, seed = 2)
  expect_true(long$converged)
  expect_lt(long$iterations, 60L)
  again <- aw_assess_pos(m, nstart = 1, max_iter = long$iterations, search_depth = 3, seed = 2)
  expect_identical(again$segment_assignment, long$segment_assignment)
  expect_true(again$converged)
  short <- aw_assess_pos(m, nstart = 1, max_iter = long$iterations - 1, search_depth = 3, seed = 2)
  expect_false(short$converged)
  expect_identical(short$objective, long$objective)
})

test_that("aw_assess_pos_compare() and aw_pos_segments() are seminrExtras' bit for bit", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras", "1.0.4")
  m <- pos_mobi()
  cases <- list(
    `two to five` = list(K_range = 2:5, nstart = 2, max_iter = 2, search_depth = 5),
    `out of order` = list(K_range = c(3, 2), nstart = 1, max_iter = 1, min_segment_size = 20, seed = 9),
    `twice the same` = list(K_range = c(2, 2), nstart = 1, max_iter = 0),
    `some fail` = list(K_range = c(1, 2, 2.5, 30), nstart = 1, max_iter = 0),
    `all fail` = list(K_range = 2:3, nstart = 1, min_segment_size = 125),
    `not a number` = list(K_range = "2", nstart = 1),
    `nothing to compare` = list(K_range = NULL))
  for (nm in names(cases)) {
    args <- c(list(m), cases[[nm]])
    theirs <- pos_run(function() do.call(seminrExtras::assess_pos_compare, args))
    expect_pos_same(pos_run(function() do.call(aw_assess_pos_compare, args)), theirs, nm)
  }
  # The table's average on the last bits, over more solutions.
  fits <- pos_fits()
  for (k in c(5L, 46L, 130L)) {
    run <- function(f) pos_run(function() f(fits[[k]], K_range = 3:6, nstart = 1, max_iter = 0, seed = k))
    expect_pos_same(run(aw_assess_pos_compare), run(seminrExtras::assess_pos_compare), names(fits)[k])
  }
  p <- aw_assess_pos(m, nstart = 1, max_iter = 0)
  expect_true(identical(aw_pos_segments(p), seminrExtras::pos_segments(p)))
  # seminrExtras' methods apply to Arwad's objects.
  expect_match(paste(utils::capture.output(print(p)), collapse = " "), "POS")
})

test_that("a start whose compiled estimates are not seminr's is climbed again with seminr", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  skip_if_not(arwad:::aw_seminr_260(), "seminr before 2.6.0")
  # A model with consistent PLS, whose inadmissible segments give warnings;
  # the kernel gets slightly other data.
  st <- arwad:::aw_pos_setup(pos_fits()[[19L]], TRUE)
  set.seed(3)
  lab <- sample(rep(1:2, length.out = st$N))
  plain <- st
  plain["spec"] <- list(NULL)
  other <- st
  other$spec$X <- other$spec$X * (1 + 1e-6 * stats::rnorm(length(other$spec$X)))
  climb <- function(s) pos_run(function() arwad:::aw_pos_start(s, lab, 2L, 3, 10, 10))
  want <- climb(plain)
  expect_type(want$value, "list")
  expect_gt(length(want$warnings), 0L)
  expect_pos_same(climb(other), want, "other data in the kernel")
  expect_pos_same(climb(st), want, "the kernel")
})

test_that("a segment that the kernel hands back is estimated by seminr", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  skip_if_not_installed("seminrExtras", "1.0.4")
  # The indicators of a Mode B construct are equal but for three cases: a
  # segment without those is singular. The searches get a unit of their own,
  # because other test files expect no bailout of the shared one.
  state <- arwad:::aw_state
  shared <- state$pls
  on.exit(state$pls <- shared)
  state$pls <- NULL
  d <- seminr::mobi[1:80, ]
  few <- c(11, 38, 67)
  d$IMAG2 <- replace(d$IMAG1, few, 11 - d$IMAG1[few])
  m <- suppressMessages(seminr::estimate_pls(d,
    seminr::constructs(
      seminr::composite("Image", c("IMAG1", "IMAG2"), weights = seminr::mode_B),
      seminr::composite("Value", seminr::multi_items("PERV", 1:2)),
      seminr::composite("Loyalty", seminr::multi_items("CUSL", 1:3))),
    seminr::relationships(
      seminr::paths(from = "Image", to = c("Value", "Loyalty")),
      seminr::paths(from = "Value", to = "Loyalty"))))
  for (seed in c(1, 2, 9)) {
    run <- function(f) pos_run(function() f(m, nstart = 2, max_iter = 3, search_depth = 10, seed = seed))
    expect_pos_same(run(aw_assess_pos), run(seminrExtras::assess_pos), paste("equal Mode B indicators, seed", seed))
  }
  expect_gt(pos_unit_info()[["bailouts"]], 0L)
})

test_that("PLS-POS refuses what it cannot use, before drawing random numbers", {
  skip_if_not_installed("seminr")
  m <- pos_mobi()
  set.seed(5)
  state <- .Random.seed
  no_model <- "needs a model estimated by seminr::estimate_pls\\(\\)"
  expect_error(aw_assess_pos(list()), paste("aw_assess_pos\\(\\)", no_model))
  expect_error(aw_assess_pos(NULL), no_model)
  expect_error(aw_assess_pos_compare(1:3), paste("aw_assess_pos_compare\\(\\)", no_model))
  for (f in list(aw_assess_pos, aw_assess_pos_compare)) {
    refused <- function(text, name, values) {
      for (v in values) expect_error(do.call(f, c(list(m), stats::setNames(list(v), name))), text, fixed = TRUE)
    }
    refused("nstart must be an integer >= 1.", "nstart", list(0, -1, NA, Inf, "2", c(1, 2), NULL))
    refused("max_iter must be a number >= 0.", "max_iter", list(-1, NA, Inf, "2", c(1, 2), NULL))
    refused("search_depth must be NULL or a number.", "search_depth", list(NA, "5", c(1, 2)))
    refused("min_segment_size must be NULL or a number >= 0.", "min_segment_size", list(-1, NA, "20", c(10, 20)))
  }
  expect_error(aw_assess_pos(m, K = Inf), "K must be an integer >= 2.", fixed = TRUE)
  expect_error(aw_assess_pos(m, K = 26), "Sample size (250) is too small for K=26 segments with min_segment_size=10.",
               fixed = TRUE)
  expect_error(aw_pos_segments(list()), "pos_result must be a pos_analysis object from aw_assess_pos().", fixed = TRUE)
  expect_identical(.Random.seed, state)
})

test_that("PLS-POS segments the model behind a bootstrapped one", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  m <- pos_mobi()
  b <- suppressMessages(aw_boot_pls(m, nboot = 5, cores = 1, seed = 1))
  expect_s3_class(b, "boot_seminr_model")
  expect_false(is.null(arwad:::aw_pos_setup(b, TRUE)$spec))
  run <- function(f, model) pos_run(function() f(model, nstart = 2, max_iter = 1, search_depth = 3))
  want <- run(aw_assess_pos, m)
  want$value$pls_model <- b
  expect_pos_same(run(aw_assess_pos, b), want, "a bootstrapped model")
  # seminrExtras gives up every start (decision 5).
  skip_if_not_installed("seminrExtras", "1.0.4")
  expect_match(unclass(run(seminrExtras::assess_pos, b)$value), "^PLS-POS failed to find a valid segmentation")
})

test_that("PLS-POS leaves the shared PLS kernel without a bailout", {
  skip_if_no_toolchain()
  skip_if_not_installed("seminr")
  expect_identical(pos_unit_info()[["bailouts"]], pos_unit_before[["bailouts"]])
})
