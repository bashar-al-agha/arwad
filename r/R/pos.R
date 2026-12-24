# PLS-POS, prediction-oriented segmentation (Becker, Rai, Ringle and
# Voelckner, 2013): docs/adr/0015-pls-pos.md. aw_assess_pos(),
# aw_assess_pos_compare() and aw_pos_segments() are drop-ins for
# seminrExtras::assess_pos(), assess_pos_compare() and pos_segments() 1.0.4;
# the rules below are those the black-box probes of ADR-0015 established. The
# hill climbing re-estimates two segments for every case it tries to move:
# those estimations run in the compiled PLS kernel (aw_pls_kernel(), wonly =
# 3), everything else in R, written as the reference computes it. seminr
# estimates the final segments of every start, which the result reports and
# which must be the kernel's estimates bit for bit.

# What the search needs from the model: the structural equations on the full
# sample's construct scores (one per endogenous construct, in the order the
# targets first appear in smMatrix, each with its predictors in smMatrix's
# order), the data the reference re-estimates (the model's `data`, with
# missing values already treated), and the kernel's specification (NULL when
# seminr has to estimate the segments).
aw_pos_setup <- function(seminr_model, native) {
  G <- seminr_model$construct_scores
  sm <- seminr_model$smMatrix
  targets <- unique(sm[, "target"])
  preds <- lapply(targets, function(t) unname(sm[sm[, "target"] == t, "source"]))
  st <- list(model = seminr_model, N = nrow(seminr_model$data), targets = targets, preds = preds,
             y = lapply(targets, function(t) unname(G[, t])),
             X = lapply(preds, function(p) unname(G[, p, drop = FALSE])),
             spec = if (native && aw_can_run("aw_pls")) aw_pos_spec(seminr_model))
  if (!is.null(st$spec)) {
    cons <- st$spec$cons
    J <- length(cons)
    # Where the kernel's row holds each equation's coefficients and R-squared.
    st$b_at <- lapply(seq_along(targets), function(q) (match(targets[q], cons) - 1L) * J + match(preds[[q]], cons))
    st$r2_at <- J * J + match(targets, cons)
    # A segment of fewer than `least` cases leaves some regression or Mode B
    # block without full rank; one of more than `modal` cases, the largest
    # count of one value in an observed indicator, has no constant indicator.
    st$least <- max(3L, lengths(preds) + 2L, st$spec$nb[st$spec$mode == 2L] + 1L)
    st$obs <- which(st$spec$ix == 0L)
    st$modal <- max(vapply(st$obs, function(k) max(tabulate(match(st$spec$X[, k], unique(st$spec$X[, k])))), 1L))
  }
  st
}

# The kernel's specification for segments of the model's `data`; NULL when the
# model is outside the native subset. An interaction term's column of `data`
# is left out: the kernel computes the term in every segment, as seminr does.
# Consistent PLS is native from seminr 2.6.0 on (before, seminr estimates an
# undefined solution instead of stopping). The reference passes every segment
# through the model's missing-value handler again: seminr's own changes
# nothing in treated data, unless a value in them equals the model's code for
# missing values.
aw_pos_spec <- function(model) {
  s <- model$settings
  if (!identical(s$missing, seminr::mean_replacement) || any(unlist(model$data) %in% s$missing_value)) return(NULL)
  # A bootstrapped model has everything of the model it was made from.
  if (inherits(model, "boot_seminr_model")) class(model) <- c("pls_model", "seminr_model")
  mm <- model$mmMatrix
  terms <- mm[grepl("*", mm[, "construct"], fixed = TRUE), "measurement"]
  model$rawdata <- as.data.frame(model$data[, !colnames(model$data) %in% terms, drop = FALSE])
  spec <- tryCatch(aw_pls_spec(model), error = function(e) NULL)
  if (is.null(spec) || (any(spec$mode >= 3L) && !aw_seminr_260())) return(NULL)
  spec$wonly <- 3L
  spec
}

# One segment estimated by seminr as the reference does it: the segment's rows
# of the model's `data`, the model's own settings, no messages; warnings reach
# the caller; NULL when seminr stops.
aw_pos_seminr <- function(model, rows) {
  s <- model$settings
  tryCatch(suppressMessages(seminr::estimate_pls(
    data = model$data[rows, ], measurement_model = model$measurement_model, structural_model = model$structural_model,
    inner_weights = s$inner_weights, missing = s$missing, missing_value = s$missing_value, maxIt = s$maxIt,
    stopCriterion = s$stopCriterion)), error = function(e) NULL)
}

# TRUE for a segment the kernel should not see: one with too few cases or a
# constant indicator, where seminr stops (or returns what rounding leaves of
# a singular system).
aw_pos_degenerate <- function(st, rows) {
  n <- length(rows)
  if (n < st$least) return(TRUE)
  if (n > st$modal) return(FALSE)
  x <- st$spec$X[rows, st$obs, drop = FALSE]
  any(colSums(x != rep(x[1L, ], each = n)) == 0)
}

# One segment's estimate: its rows, each equation's path coefficients (`b`)
# and R-squared (`r2`), and seminr's model when seminr estimated it; NULL when
# the estimation fails. An inadmissible consistent-PLS solution (status 2) is
# estimated by seminr, whose warning says why, and so is whatever the kernel
# cannot settle.
aw_pos_fit <- function(st, rows) {
  if (!is.null(st$spec) && !aw_pos_degenerate(st, rows)) {
    o <- aw_pls_run(st$spec, matrix(rows, ncol = 1L))
    if (!is.null(o)) {
      status <- o[length(o)]
      if (status == 1) return(NULL)
      if (status == 0 && all(is.finite(o))) {
        return(list(rows = rows, b = lapply(st$b_at, function(i) o[i]), r2 = o[st$r2_at]))
      }
    }
  }
  m <- aw_pos_seminr(st$model, rows)
  if (is.null(m)) NULL else aw_pos_from_model(st, rows, m)
}

aw_pos_from_model <- function(st, rows, m) {
  list(rows = rows, b = lapply(seq_along(st$targets), function(q) unname(m$path_coef[st$preds[[q]], st$targets[q]])),
       r2 = unname(m$rSquared["Rsq", st$targets]), model = m)
}

# Every case's distance to one segment: over the equations, the case's
# residual on the full sample's construct scores with the segment's path
# coefficients, as a share of the residuals' root sum of squares over all
# cases, sqrt(e^2 / sum(e^2)), added in the equations' order.
aw_pos_distance <- function(st, fit) {
  d <- 0
  for (q in seq_along(st$y)) {
    e2 <- (st$y[[q]] - drop(st$X[[q]] %*% fit$b[[q]]))^2
    d <- d + sqrt(e2 / sum(e2))
  }
  d
}

# The objective: each segment's R-squared values summed by sum(), the
# segments added one after the other.
aw_pos_objective <- function(fits) {
  s <- 0
  for (f in fits) s <- s + sum(f$r2)
  s
}

# The cases to try, best first: those nearer to another segment than to their
# own, by how much nearer, each with the nearest other segment (the first of
# equals).
aw_pos_candidates <- function(D, lab) {
  own <- cbind(seq_along(lab), lab)
  d_own <- D[own]
  D[own] <- Inf
  to <- max.col(-D, ties.method = "first")
  gain <- d_own - D[cbind(seq_along(lab), to)]
  i <- which(gain > 0)
  i <- i[order(gain[i], decreasing = TRUE)]
  list(case = i, to = to[i])
}

# One start from its random partition `lab`: the segments are estimated, every
# case moves to its nearest segment at once, and from there the hill climbing
# moves one case per iteration, the first of the candidates that raises the
# objective. NULL when the start is given up: a segment cannot be estimated,
# or the reassignment leaves one below min_size.
aw_pos_climb <- function(st, lab, K, max_iter, depth, min_size) {
  estimate <- function() {
    fits <- lapply(seq_len(K), function(k) aw_pos_fit(st, which(lab == k)))
    if (any(vapply(fits, is.null, NA))) NULL else fits
  }
  fits <- estimate()
  if (is.null(fits)) return(NULL)
  D <- vapply(fits, function(f) aw_pos_distance(st, f), numeric(st$N))
  lab <- apply(D, 1L, which.min)
  if (any(tabulate(lab, K) < min_size)) return(NULL)
  fits <- estimate()
  if (is.null(fits)) return(NULL)
  obj <- aw_pos_objective(fits)
  D <- vapply(fits, function(f) aw_pos_distance(st, f), numeric(st$N))
  converged <- FALSE
  iterations <- 0
  for (it in seq_len(max_iter)) {
    iterations <- it
    cand <- aw_pos_candidates(D, lab)
    size <- tabulate(lab, K)
    moved <- FALSE
    # A candidate whose segment is at the minimum size is passed over, but
    # counts toward the search depth.
    for (r in seq_len(min(length(cand$case), max(0, ceiling(depth))))) {
      i <- cand$case[r]
      from <- lab[i]
      to <- cand$to[r]
      if (size[from] - 1 < min_size) next
      new_lab <- lab
      new_lab[i] <- to
      a <- aw_pos_fit(st, which(new_lab == from))
      if (is.null(a)) next
      # A receiving segment that cannot be estimated keeps its old estimate,
      # as in the reference.
      b <- aw_pos_fit(st, which(new_lab == to))
      new_fits <- fits
      new_fits[[from]] <- a
      if (!is.null(b)) new_fits[[to]] <- b
      new_obj <- aw_pos_objective(new_fits)
      if (isTRUE(new_obj > obj)) {
        fits <- new_fits
        lab <- new_lab
        obj <- new_obj
        D[, from] <- aw_pos_distance(st, a)
        if (!is.null(b)) D[, to] <- aw_pos_distance(st, b)
        moved <- TRUE
        break
      }
    }
    if (!moved) {
      converged <- TRUE
      break
    }
  }
  list(lab = lab, fits = fits, converged = converged, iterations = iterations)
}

# A start's solution with seminr's models of its final segments and the
# objective from their R-squared values; FALSE when seminr does not give the
# kernel's estimate of one of them bit for bit, without a warning.
aw_pos_finish <- function(st, run) {
  for (k in seq_along(run$fits)) {
    f <- run$fits[[k]]
    if (!is.null(f$model)) next
    m <- tryCatch(aw_pos_seminr(st$model, f$rows), warning = function(w) NULL)
    if (is.null(m)) return(FALSE)
    g <- aw_pos_from_model(st, f$rows, m)
    if (!identical(g[c("b", "r2")], f[c("b", "r2")])) return(FALSE)
    run$fits[[k]] <- g
  }
  run$objective <- aw_pos_objective(run$fits)
  run
}

# One start, climbed with the compiled kernel. When its final estimates are
# not seminr's (the last bits of a product can depend on the BLAS), the start
# is climbed again with seminr alone, and only that climb's warnings reach the
# caller. NULL when the start is given up.
aw_pos_start <- function(st, lab, K, max_iter, depth, min_size) {
  if (!is.null(st$spec)) {
    # Under options(warn = 2) a warning is an error, and the estimation fails.
    held <- list()
    run <- withCallingHandlers(aw_pos_climb(st, lab, K, max_iter, depth, min_size), warning = function(w) {
      if (getOption("warn") >= 2) return()
      held[[length(held) + 1L]] <<- w
      invokeRestart("muffleWarning")
    })
    if (!is.null(run)) run <- aw_pos_finish(st, run)
    if (!isFALSE(run)) {
      for (w in held) warning(w)
      return(run)
    }
    st["spec"] <- list(NULL)
  }
  run <- aw_pos_climb(st, lab, K, max_iter, depth, min_size)
  if (is.null(run)) NULL else aw_pos_finish(st, run)
}

aw_pos_check_model <- function(seminr_model, fun) {
  parts <- c("construct_scores", "smMatrix", "mmMatrix", "data", "measurement_model", "structural_model", "settings")
  if (!inherits(seminr_model, "seminr_model") || !all(parts %in% names(seminr_model))) {
    stop(sprintf("%s() needs a model estimated by seminr::estimate_pls().", fun), call. = FALSE)
  }
  if (!requireNamespace("seminr", quietly = TRUE)) stop(fun, "() needs the seminr package")
}

aw_pos_check_args <- function(nstart, max_iter, search_depth, min_segment_size) {
  number <- function(x) is.numeric(x) && length(x) == 1L && !is.na(x)
  if (!number(nstart) || !is.finite(nstart) || nstart < 1) stop("nstart must be an integer >= 1.", call. = FALSE)
  if (!number(max_iter) || !is.finite(max_iter) || max_iter < 0) stop("max_iter must be a number >= 0.", call. = FALSE)
  if (!is.null(search_depth) && !number(search_depth)) stop("search_depth must be NULL or a number.", call. = FALSE)
  if (!is.null(min_segment_size) && (!number(min_segment_size) || min_segment_size < 0)) {
    stop("min_segment_size must be NULL or a number >= 0.", call. = FALSE)
  }
}

aw_pos_impl <- function(seminr_model, K, nstart, max_iter, search_depth, min_segment_size, seed, native) {
  if (!aw_fimix_k_ok(K)) stop("K must be an integer >= 2.", call. = FALSE)
  st <- aw_pos_setup(seminr_model, native)
  N <- st$N
  if (is.null(min_segment_size)) min_segment_size <- max(10, max(lengths(st$preds)) + 2)
  if (K * min_segment_size > N) {
    stop("Sample size (", N, ") is too small for K=", sprintf("%.0f", K), " segments with min_segment_size=",
         min_segment_size, ".", call. = FALSE)
  }
  depth <- if (is.null(search_depth)) N else search_depth
  K <- as.integer(K)
  set.seed(seed)
  runs <- vector("list", length(seq_len(nstart)))
  for (s in seq_along(runs)) {
    # Every segment gets its minimum size, the other cases a segment at
    # random; then the labels are shuffled over the cases.
    free <- sample(seq_len(K), N - K * min_segment_size, replace = TRUE)
    lab <- sample(c(rep(seq_len(K), each = min_segment_size), free))
    run <- aw_pos_start(st, lab, K, max_iter, depth, min_segment_size)
    if (!is.null(run)) runs[[s]] <- run
  }
  all_obj <- vapply(runs, function(r) if (is.null(r)) -Inf else r$objective, 0)
  if (all(vapply(runs, is.null, NA))) {
    stop("PLS-POS failed to find a valid segmentation across all ", nstart,
         " random starts. Consider increasing min_segment_size or decreasing K.", call. = FALSE)
  }
  best <- runs[[which.max(all_obj)]]
  segn <- paste("Segment", seq_len(K))
  models <- lapply(best$fits, function(f) f$model)
  r2 <- matrix(unlist(lapply(best$fits, function(f) f$r2)), length(st$targets), K, dimnames = list(st$targets, segn))
  out <- list(K = K, segment_assignment = best$lab, segment_sizes = stats::setNames(tabulate(best$lab, K), segn),
              segment_models = models, segment_rsquared = r2, segment_paths = lapply(models, function(m) m$path_coef),
              objective = best$objective, converged = best$converged, iterations = best$iterations, nstart = nstart,
              all_objectives = all_obj, endogenous = st$targets, pls_model = seminr_model, n_obs = N)
  class(out) <- c("pos_analysis", "list")
  out
}

#' PLS-POS: prediction-oriented segmentation of a PLS-SEM model
#'
#' Runs PLS-POS (Becker, Rai, Ringle and Voelckner, 2013) on a model
#' estimated by `seminr`, as `seminrExtras::assess_pos()` 1.0.4 does, with the
#' same arguments, defaults and result, bit for bit (class `pos_analysis`).
#' The search re-estimates the model on two segments for every case it tries
#' to move; those estimations run as compiled native code.
#'
#' PLS-POS assigns every case to one of `K` segments, each with its own PLS
#' path model, so that the sum of the endogenous constructs' R-squared values
#' over the segments is as large as a hill-climbing search can make it. It
#' assumes no distribution, unlike FIMIX-PLS ([aw_assess_fimix()]), and
#' re-estimates the measurement models too, so it also responds to
#' heterogeneity in formative measurement models.
#'
#' Following `seminrExtras` 1.0.4: `set.seed(seed)`, then `nstart` starts,
#' each from a random partition with at least `min_segment_size` cases per
#' segment. Every case then moves to its nearest segment at once. A case's
#' distance to a segment adds, over the endogenous constructs, the size of its
#' residual relative to all cases' residuals, from the full sample's construct
#' scores and the segment's path coefficients. From there each iteration tries
#' the cases that are nearer to another segment than to their own, in the
#' order of the difference, re-estimates both segments, and keeps the first
#' move that raises the objective; an iteration without such a move ends the
#' start (`converged`). A move that would leave a segment below
#' `min_segment_size` is passed over. A start is given up (`-Inf` in
#' `all_objectives`) when the first reassignment leaves a segment below
#' `min_segment_size` or when a segment cannot be estimated before or after
#' it. During the search, a move out of a segment that cannot be estimated
#' without the case is not made, while a segment that cannot be estimated with
#' the case it receives keeps its old estimate (it then has one case more than
#' its model). The best start is returned, the first of equals.
#'
#' The objective adds up over the segments, so it grows with `K`, and the
#' search finds local optima: use several starts, compare numbers of segments
#' ([aw_assess_pos_compare()]), and explain the segments with variables
#' outside the model before interpreting them. In a model with `reflective()`
#' constructs, a segment's consistent-PLS solution can be inadmissible, with
#' an R-squared above one; a search that maximizes R-squared can end in such a
#' solution, so check `segment_rsquared` and `seminr`'s warnings, one per
#' inadmissible estimation.
#'
#' Models outside the compiled engine's subset (see [aw_boot_pls()]) are
#' estimated by `seminr` throughout and give the same result, more slowly.
#'
#' Load `seminrExtras` for its `print()`, `summary()` and `plot()` methods.
#'
#' @param seminr_model A model estimated by [seminr::estimate_pls()].
#' @param K The number of segments, a whole number of at least 2.
#' @param nstart The number of random starts.
#' @param max_iter The maximum number of iterations (moves of one case) per
#'   start.
#' @param search_depth The number of candidate cases to try in an iteration;
#'   `NULL` tries all of them.
#' @param min_segment_size The minimum number of cases per segment; `NULL` is
#'   `max(10, p + 2)`, with `p` the largest number of predictors of an
#'   endogenous construct.
#' @param seed The seed given to [set.seed()] before the first start.
#' @return An object of class `pos_analysis`, as `seminrExtras::assess_pos()`
#'   returns it: `K`, `segment_assignment`, `segment_sizes`, `segment_models`
#'   (the `seminr` model of each segment), `segment_rsquared`,
#'   `segment_paths`, `objective`, `converged`, `iterations`, `nstart`,
#'   `all_objectives`, `endogenous`, `pls_model` and `n_obs`. An error when
#'   every start was given up.
#' @references Becker, J.-M., Rai, A., Ringle, C. M., & Voelckner, F. (2013).
#'   Discovering unobserved heterogeneity in structural equation models to
#'   avert validity threats. *MIS Quarterly*, 37(3), 665-694.
#' @seealso [aw_assess_pos_compare()] for several numbers of segments,
#'   [aw_pos_segments()] for the segments' models, [aw_assess_fimix()] for
#'   FIMIX-PLS.
#' @examples
#' \donttest{
#' if (requireNamespace("seminr", quietly = TRUE)) {
#'   mm <- seminr::constructs(
#'     seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
#'     seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
#'     seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)),
#'     seminr::composite("Loyalty", seminr::multi_items("CUSL", 1:3)))
#'   sm <- seminr::relationships(
#'     seminr::paths(from = "Image", to = c("Expectation", "Satisfaction", "Loyalty")),
#'     seminr::paths(from = "Expectation", to = "Satisfaction"),
#'     seminr::paths(from = "Satisfaction", to = "Loyalty"))
#'   pls <- seminr::estimate_pls(seminr::mobi, mm, sm)
#'   pos <- aw_assess_pos(pls, K = 2, nstart = 2, max_iter = 10)
#'   pos$segment_sizes
#'   pos$segment_rsquared
#' }
#' }
#' @export
aw_assess_pos <- function(seminr_model, K = 2, nstart = 10, max_iter = 100, search_depth = NULL,
                          min_segment_size = NULL, seed = 123) {
  aw_pos_check_model(seminr_model, "aw_assess_pos")
  aw_pos_check_args(nstart, max_iter, search_depth, min_segment_size)
  aw_pos_impl(seminr_model, K, nstart, max_iter, search_depth, min_segment_size, seed, native = TRUE)
}

#' PLS-POS for several numbers of segments
#'
#' Runs [aw_assess_pos()] for each number of segments in `K_range`, as
#' `seminrExtras::assess_pos_compare()` 1.0.4 does, and returns the same
#' object bit for bit (class `pos_comparison`): the solutions and a table with
#' the objective (the sum of the R-squared values), its average per segment,
#' and whether and when the best start converged. Each K starts from
#' `set.seed(seed)`. A K without a solution (too few cases, or every start
#' given up) is reported in a message and has `NA` in the table. The objective
#' grows with K, so it does not choose the number of segments by itself; the
#' information criteria of [aw_assess_fimix_compare()] and the segments' sizes
#' help to choose.
#'
#' @inheritParams aw_assess_pos
#' @param K_range The numbers of segments to compare.
#' @return An object of class `pos_comparison` with `solutions` (named
#'   `"K2"`, `"K3"`, ...), `fit_table` (`K`, `Sum_R2`, `Avg_R2_per_segment`,
#'   `Converged`, `Iterations`), `K_range` and `pls_model`.
#' @references Becker, J.-M., Rai, A., Ringle, C. M., & Voelckner, F. (2013).
#'   Discovering unobserved heterogeneity in structural equation models to
#'   avert validity threats. *MIS Quarterly*, 37(3), 665-694.
#' @seealso [aw_assess_pos()].
#' @export
aw_assess_pos_compare <- function(seminr_model, K_range = 2:5, nstart = 10, max_iter = 100, search_depth = NULL,
                                  min_segment_size = NULL, seed = 123) {
  aw_pos_check_model(seminr_model, "aw_assess_pos_compare")
  aw_pos_check_args(nstart, max_iter, search_depth, min_segment_size)
  sols <- list()
  rows <- list()
  for (k in K_range) {
    f <- tryCatch(aw_pos_impl(seminr_model, k, nstart, max_iter, search_depth, min_segment_size, seed, native = TRUE),
                  error = function(e) {
                    message("K=", k, ": ", conditionMessage(e))
                    NULL
                  })
    # A number of segments given twice keeps one solution and one row.
    key <- paste0("K", k)
    row <- list(NA_real_, NA_real_, NA, NA_integer_)
    if (!is.null(f)) {
      sols[[key]] <- f
      row <- list(f$objective, mean(colSums(f$segment_rsquared)), f$converged, f$iterations)
    }
    rows[[key]] <- data.frame(K = k, Sum_R2 = row[[1L]], Avg_R2_per_segment = row[[2L]], Converged = row[[3L]],
                              Iterations = row[[4L]])
  }
  out <- list(solutions = sols, fit_table = do.call(rbind, unname(rows)), K_range = K_range, pls_model = seminr_model)
  class(out) <- c("pos_comparison", "list")
  out
}

#' The segments' models of a PLS-POS solution
#'
#' Returns the `seminr` model of each segment of a PLS-POS solution, as
#' `seminrExtras::pos_segments()` 1.0.4 does, for further analysis segment by
#' segment, for example with [aw_boot_pls()].
#'
#' @param pos_result An object returned by [aw_assess_pos()] (or by
#'   `seminrExtras::assess_pos()`).
#' @return The list of the K models, `pos_result$segment_models`, without
#'   names, as `seminrExtras` 1.0.4 returns it.
#' @seealso [aw_assess_pos()].
#' @export
aw_pos_segments <- function(pos_result) {
  if (!inherits(pos_result, "pos_analysis")) {
    stop("pos_result must be a pos_analysis object from aw_assess_pos().", call. = FALSE)
  }
  pos_result$segment_models
}
