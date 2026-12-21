# Measurement invariance of composites (MICOM; Henseler, Ringle and Sarstedt,
# 2016) for two groups of cases: docs/adr/0009-micom-and-mga.md, decisions 4
# and 4a. Both groups and every permutation of the group labels are estimated
# as seminr::estimate_pls() estimates them, by the compiled PLS-SEM kernel
# (weights only) or, outside its subset, by seminr itself; the statistics are
# computed by the same R code on both paths.

# The weights of the indicators `items`, each on its construct in `owner`, from
# a weights matrix with one row per indicator and one column per construct.
aw_micom_pick <- function(W, items, owner) {
  W[cbind(match(items, rownames(W)), match(owner, colnames(W)))]
}

# The measurement model MICOM estimates the pooled sample and the groups with:
# the model's own, with each reflective construct as a Mode A composite of its
# indicators, in the model's order. MICOM compares composites: the PLS weights
# are the same (the kernel iterates both alike), while consistent PLS, which
# corrects only loadings and paths, makes seminr refuse a permuted group whose
# rho_A is not positive (decision 4).
aw_micom_measurement <- function(pls_model) {
  mm <- pls_model$mmMatrix
  if (!any(mm[, "type"] == "C")) return(pls_model$measurement_model)
  specs <- lapply(unique(mm[, "construct"]), function(j) {
    rows <- mm[, "construct"] == j
    seminr::composite(j, unname(mm[rows, "measurement"]),
                      weights = if (all(mm[rows, "type"] == "B")) seminr::mode_B else seminr::mode_A)
  })
  do.call(seminr::constructs, specs)
}

# What MICOM works on: the model's indicators (in the order of mmVariables),
# each one's construct (blk) and each construct's indicator columns (blocks),
# the data (X) and the data standardized over all cases (Z), and the
# measurement model of the estimations (mmodel).
aw_micom_layout <- function(pls_model) {
  items <- as.vector(pls_model$mmVariables)
  cons <- pls_model$constructs
  mm <- pls_model$mmMatrix
  blk <- match(mm[match(items, mm[, "measurement"]), "construct"], cons)
  X <- as.matrix(pls_model$rawdata[, items, drop = FALSE])
  storage.mode(X) <- "double"
  attributes(X) <- list(dim = dim(X))
  Z <- scale(X)
  attributes(Z) <- list(dim = dim(X))
  blocks <- lapply(seq_along(cons), function(j) which(blk == j))
  list(items = items, cons = cons, blk = blk, blocks = blocks, X = X, Z = Z, mmodel = aw_micom_measurement(pls_model))
}

# Each construct's composite scores in the standardized pooled data under the
# weights w, one column per construct: one matrix-vector product of the
# construct's own block (ADR-0008: a wider product can round differently).
aw_micom_scores <- function(lay, w) {
  S <- matrix(0, nrow(lay$Z), length(lay$cons))
  for (j in seq_along(lay$cons)) S[, j] <- drop(lay$Z[, lay$blocks[[j]], drop = FALSE] %*% w[lay$blocks[[j]]])
  S
}

# TRUE for each column of `conds` (a group-1 indicator per permutation) in
# which an indicator is constant within one of the two groups: such a group
# cannot be standardized, so the permutation is left out of Step 2 on both
# paths before any estimation. Only an indicator whose most frequent value
# covers a whole group can be constant within one.
aw_micom_degenerate <- function(X, conds) {
  out <- logical(ncol(conds))
  n1 <- sum(conds[, 1L])
  small <- min(n1, nrow(X) - n1)
  for (k in seq_len(ncol(X))) {
    v <- X[, k]
    if (max(tabulate(match(v, unique(v)))) < small) next
    for (g in list(conds, !conds)) {
      first <- v[apply(g, 2L, which.max)]
      out <- out | colSums(g & outer(v, first, "!=")) == 0
    }
  }
  out
}

# One group's outer weights (in the layout's indicator order) as
# seminr::estimate_pls() estimates them on the model's raw data rows `rows`,
# with the layout's measurement model and the model's structural model, inner
# weighting scheme and settings (as estimate_pls_mga() estimates its groups,
# decision 2).
# `quiet` (the permutations): NULL instead of an error, and no warnings.
# NULL also when a weight is not finite.
aw_micom_group <- function(pls_model, lay, rows, quiet) {
  s <- pls_model$settings
  fit <- function() {
    suppressMessages(seminr::estimate_pls(data = pls_model$rawdata[rows, , drop = FALSE],
                                          measurement_model = lay$mmodel,
                                          structural_model = pls_model$smMatrix,
                                          inner_weights = pls_model$inner_weights,
                                          missing = s$missing, missing_value = s$missing_value,
                                          maxIt = s$maxIt, stopCriterion = s$stopCriterion))
  }
  est <- if (quiet) tryCatch(suppressWarnings(fit()), error = function(e) NULL) else fit()
  if (is.null(est)) return(NULL)
  w <- aw_micom_pick(est$outer_weights, lay$items, lay$cons[lay$blk])
  if (all(is.finite(w))) w else NULL
}

# The kernel's rows (`width` columns: the weights for wonly = 1) for the
# samples in the columns of idx, one row each; when the run fails, each sample
# is tried on its own, and attribute "failed" marks those the kernel could not
# estimate.
aw_micom_kernel <- function(spec, idx, width = length(spec$items)) {
  out <- aw_pls_run(spec, idx)
  failed <- logical(ncol(idx))
  if (is.null(out)) {
    out <- matrix(NA_real_, ncol(idx), width)
    for (u in seq_len(ncol(idx))) {
      r <- aw_pls_run(spec, idx[, u, drop = FALSE])
      if (is.null(r)) failed[u] <- TRUE else out[u, ] <- r
    }
  }
  attr(out, "failed") <- failed
  out
}

# Both groups' weights for each permuted condition (the columns of `conds`),
# from the compiled kernel: one index matrix per group, one column per
# permutation, the rows of each group in increasing order. A permutation the
# kernel could not estimate goes to seminr (counted in `seminr`), so the
# result is the plain path's. `ok` is FALSE for a permutation in which a
# group's weights are not finite.
aw_micom_native <- function(spec, pls_model, lay, conds) {
  m <- ncol(conds)
  n1 <- sum(conds[, 1L])
  idx1 <- matrix(0L, n1, m)
  idx2 <- matrix(0L, nrow(conds) - n1, m)
  for (u in seq_len(m)) {
    idx1[, u] <- which(conds[, u])
    idx2[, u] <- which(!conds[, u])
  }
  w1 <- aw_micom_kernel(spec, idx1)
  w2 <- aw_micom_kernel(spec, idx2)
  need <- attr(w1, "failed") | attr(w2, "failed")
  attr(w1, "failed") <- NULL
  attr(w2, "failed") <- NULL
  ok <- apply(is.finite(w1), 1L, all) & apply(is.finite(w2), 1L, all)
  if (any(need)) {
    p <- aw_micom_plain(pls_model, lay, conds[, need, drop = FALSE])
    w1[need, ] <- p$w1
    w2[need, ] <- p$w2
    ok[need] <- p$ok
  }
  list(w1 = w1, w2 = w2, ok = ok, seminr = sum(need))
}

# The same from seminr::estimate_pls(), one permutation and group at a time.
aw_micom_plain <- function(pls_model, lay, conds) {
  m <- ncol(conds)
  w1 <- w2 <- matrix(NA_real_, m, length(lay$items))
  ok <- logical(m)
  for (u in seq_len(m)) {
    a <- aw_micom_group(pls_model, lay, conds[, u], TRUE)
    b <- if (is.null(a)) NULL else aw_micom_group(pls_model, lay, !conds[, u], TRUE)
    if (!is.null(b)) {
      w1[u, ] <- a
      w2[u, ] <- b
      ok[u] <- TRUE
    }
  }
  list(w1 = w1, w2 = w2, ok = ok)
}

# Step 2: for each construct, the correlation of its composite scores in the
# standardized pooled data under the two groups' weights. A construct with one
# indicator has the standardized indicator as its composite in both groups:
# c = 1 exactly, so that rounding cannot decide its test.
aw_micom_c <- function(lay, w1, w2) {
  vapply(lay$blocks, function(b) {
    if (length(b) == 1L) return(1)
    Zb <- lay$Z[, b, drop = FALSE]
    stats::cor(drop(Zb %*% w1[b]), drop(Zb %*% w2[b]))
  }, numeric(1))
}

# Step 3: for each construct, group 1's mean of the pooled composite scores
# minus group 2's, then the log of group 1's variance minus that of group 2's
# (the log of the variance ratio).
aw_micom_moments <- function(lay, g) {
  K <- length(lay$cons)
  out <- numeric(2L * K)
  for (j in seq_len(K)) {
    s <- lay$S[, j]
    out[j] <- mean(s[g]) - mean(s[!g])
    out[K + j] <- log(stats::var(s[g])) - log(stats::var(s[!g]))
  }
  out
}

# A permutation test of one statistic, from the finite permutation values:
# "lower" (Step 2, H0 c = 1): p = #{c_u <= c} / R and the alpha quantile;
# "two" (Step 3, H0 difference 0): p = #{|d_u| >= |d|} / R and the alpha / 2
# and 1 - alpha / 2 quantiles (R's default quantile type). R is the number of
# finite values.
aw_micom_ptest <- function(obs, perm, kind, alpha) {
  x <- perm[is.finite(perm)]
  R <- length(x)
  if (!R || !is.finite(obs)) return(c(p = NA_real_, lo = NA_real_, hi = NA_real_, R = R))
  if (kind == "lower") {
    c(p = sum(x <= obs) / R, lo = stats::quantile(x, alpha, names = FALSE), hi = NA_real_, R = R)
  } else {
    q <- stats::quantile(x, c(alpha / 2, 1 - alpha / 2), names = FALSE)
    c(p = sum(abs(x) >= abs(obs)) / R, lo = q[1L], hi = q[2L], R = R)
  }
}

# The checks, the observed statistics, the permutations and the tables.
# native = FALSE estimates every permutation with seminr (the plain-R path,
# which the tests compare with the compiled one).
# The checks shared by aw_test_micom() and aw_test_mga_perm() (`fun`, for
# the messages). Interaction terms are allowed when `interactions` is TRUE.
aw_mg_check <- function(pls_model, condition, nperm, alpha, seed, fun, interactions) {
  if (!requireNamespace("seminr", quietly = TRUE)) stop(fun, " needs the seminr package")
  if (!inherits(pls_model, "pls_model") || !is.data.frame(pls_model$rawdata)) {
    stop("'pls_model' must be a model estimated by seminr::estimate_pls()")
  }
  if (isTRUE(pls_model$hoc)) stop(fun, " does not support higher-order constructs")
  if (!interactions && length(Filter(function(e) inherits(e, "interaction"), pls_model$measurement_model))) {
    stop(fun, " does not support interaction terms; test the invariance of the model without them")
  }
  s <- pls_model$settings
  if (!is.list(s) || !all(c("missing", "missing_value", "maxIt", "stopCriterion") %in% names(s))) {
    stop("'pls_model' lacks the settings seminr::estimate_pls() stores with a model")
  }
  items <- as.vector(pls_model$mmVariables)
  obs <- items[items %in% names(pls_model$rawdata)]
  # Only the single indicator of a two-stage interaction term (the term's name
  # and "_intxn") is computed rather than taken from the data.
  absent <- setdiff(items, obs)
  if (length(absent) && (!interactions || !all(endsWith(absent, "_intxn")))) {
    stop("Every indicator of the model must be a column of its data")
  }
  X <- pls_model$rawdata[, obs, drop = FALSE]
  if (!all(vapply(X, is.numeric, NA)) || anyNA(X) || !all(is.finite(as.matrix(X)))) {
    stop(paste(fun, "needs complete numeric data in the model's indicators;",
               "replace or remove the missing values, then estimate the model again"))
  }
  n <- nrow(pls_model$rawdata)
  if (!is.logical(condition) || anyNA(condition) || length(condition) != n) {
    stop("'condition' must be a logical vector without NA, one element per case of the model's data")
  }
  if (sum(condition) < 3L || sum(!condition) < 3L) stop("Each group needs at least 3 cases")
  whole <- function(v) {
    is.numeric(v) && length(v) == 1L && is.finite(v) && v >= 1 && v == round(v) && v <= .Machine$integer.max
  }
  if (!whole(nperm)) stop("'nperm' must be a whole number of at least 1")
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("'alpha' must be a number between 0 and 1")
  }
  if (!is.null(seed) && !(is.numeric(seed) && length(seed) == 1L && is.finite(seed) &&
                          abs(seed) + nperm <= .Machine$integer.max)) {
    stop("'seed' must be NULL or one number, with seed + nperm a valid seed")
  }
  obs
}

# Stops when an indicator has one value for all cases of an observed group
# (the columns of X are the indicators `items`).
aw_mg_flat <- function(X, items, condition) {
  for (g in 1:2) {
    rows <- if (g == 1L) condition else !condition
    flat <- items[apply(X[rows, , drop = FALSE], 2L, function(v) all(v == v[1L]))]
    if (length(flat)) {
      stop(sprintf("Group %d cannot be estimated: %s %s the same value for all its cases", g,
                   paste(flat, collapse = ", "), if (length(flat) == 1L) "has" else "have"), call. = FALSE)
    }
  }
}

# The permutations of MICOM and the permutation MGA, as aw_boot_pls() draws
# its resamples: the seed from the caller's stream when not given; run u is
# condition[sample.int(n)] (the same as sample(condition)) after
# set.seed(seed + u); the caller's state is restored afterwards, also on an
# error. `each(runs, conds)` receives the runs in blocks of at most about
# four million cells, one permuted condition per column. Returns the seed.
aw_mg_permutations <- function(condition, nperm, seed, each) {
  if (is.null(seed)) seed <- sample.int(100000, 1)
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit(if (had) {
    assign(".Random.seed", old, envir = globalenv())
  } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    rm(".Random.seed", envir = globalenv())
  })
  n <- length(condition)
  R <- as.integer(nperm)
  chunk <- max(1L, min(R, as.integer(4e6 %/% n)))
  for (start in seq(1L, R, by = chunk)) {
    runs <- start:min(R, start + chunk - 1L)
    conds <- matrix(FALSE, n, length(runs))
    for (i in seq_along(runs)) {
      set.seed(seed + runs[i])
      conds[, i] <- condition[sample.int(n)]
    }
    each(runs, conds)
  }
  seed
}

aw_micom_impl <- function(pls_model, condition, nperm, alpha, seed, native) {
  aw_mg_check(pls_model, condition, nperm, alpha, seed, "aw_test_micom()", FALSE)
  n <- nrow(pls_model$rawdata)
  lay <- aw_micom_layout(pls_model)
  K <- length(lay$cons)
  aw_mg_flat(lay$X, lay$items, condition)
  # The pooled sample and the observed groups, with seminr on both paths; its
  # errors and warnings reach the caller.
  obs <- lapply(list(rep(TRUE, n), condition, !condition), function(rows) {
    tryCatch(aw_micom_group(pls_model, lay, rows, FALSE), error = function(e) e)
  })
  what <- c("The pooled sample", "Group 1", "Group 2")
  for (g in 1:3) {
    if (inherits(obs[[g]], "error") || is.null(obs[[g]])) {
      stop(sprintf("%s cannot be estimated%s", what[g],
                   if (inherits(obs[[g]], "error")) paste0(": ", conditionMessage(obs[[g]])) else " (a weight is not finite)"),
           call. = FALSE)
    }
  }
  lay$S <- aw_micom_scores(lay, obs[[1L]])
  c_obs <- aw_micom_c(lay, obs[[2L]], obs[[3L]])
  m_obs <- aw_micom_moments(lay, condition)
  spec <- if (native) aw_pls_spec(pls_model) else NULL
  if (!is.null(spec) && (!is.null(spec$stage1) || !identical(spec$items, lay$items))) spec <- NULL
  if (!is.null(spec)) {
    spec$wonly <- 1L
    # One run on the observed group 1 first: when the engine cannot run this
    # model at all, every permutation goes to seminr at once instead of being
    # retried one at a time.
    if (is.null(aw_pls_run(spec, matrix(which(condition), ncol = 1L)))) spec <- NULL
  }
  if (native && is.null(spec)) {
    message("aw_test_micom(): the compiled engine cannot estimate this model, so seminr estimates every permuted group; this takes longer.")
  }
  R <- as.integer(nperm)
  Cp <- matrix(NA_real_, R, K)
  Mp <- Vp <- matrix(0, R, K)
  all_native <- !is.null(spec)
  seed <- aw_mg_permutations(condition, nperm, seed, function(runs, conds) {
    # Permutations with an indicator constant within a group are left out of
    # Step 2 without estimation, on both paths.
    est <- which(!aw_micom_degenerate(lay$X, conds))
    if (length(est)) {
      if (is.null(spec)) {
        w <- aw_micom_plain(pls_model, lay, conds[, est, drop = FALSE])
      } else {
        w <- aw_micom_native(spec, pls_model, lay, conds[, est, drop = FALSE])
        if (w$seminr > 0L) all_native <<- FALSE
      }
      for (i in seq_along(est)) {
        if (w$ok[i]) Cp[runs[est[i]], ] <<- aw_micom_c(lay, w$w1[i, ], w$w2[i, ])
      }
    }
    for (i in seq_along(runs)) {
      mo <- aw_micom_moments(lay, conds[, i])
      Mp[runs[i], ] <<- mo[seq_len(K)]
      Vp[runs[i], ] <<- mo[K + seq_len(K)]
    }
  })
  t2 <- vapply(seq_len(K), function(j) aw_micom_ptest(c_obs[j], Cp[, j], "lower", alpha), numeric(4))
  t3m <- vapply(seq_len(K), function(j) aw_micom_ptest(m_obs[j], Mp[, j], "two", alpha), numeric(4))
  t3v <- vapply(seq_len(K), function(j) aw_micom_ptest(m_obs[K + j], Vp[, j], "two", alpha), numeric(4))
  step2 <- data.frame(construct = lay$cons, c = c_obs, c_quantile = t2["lo", ], p_value = t2["p", ],
                      invariant = t2["p", ] >= alpha, stringsAsFactors = FALSE)
  step3 <- data.frame(construct = lay$cons,
                      mean_diff = m_obs[seq_len(K)], mean_lower = t3m["lo", ], mean_upper = t3m["hi", ],
                      mean_p = t3m["p", ], equal_mean = t3m["p", ] >= alpha,
                      logvar_ratio = m_obs[K + seq_len(K)], logvar_lower = t3v["lo", ], logvar_upper = t3v["hi", ],
                      logvar_p = t3v["p", ], equal_variance = t3v["p", ] >= alpha, stringsAsFactors = FALSE)
  verdict <- ifelse(!step2$invariant, "none", ifelse(step3$equal_mean & step3$equal_variance, "full", "partial"))
  invariance <- data.frame(construct = lay$cons, compositional = step2$invariant, equal_mean = step3$equal_mean,
                           equal_variance = step3$equal_variance, invariance = verdict, stringsAsFactors = FALSE)
  colnames(Cp) <- colnames(Mp) <- colnames(Vp) <- lay$cons
  structure(list(step2 = step2, step3 = step3, invariance = invariance,
                 permutations = list(c = Cp, mean_diff = Mp, logvar_ratio = Vp),
                 groups = c(group1 = sum(condition), group2 = sum(!condition)), nperm = R,
                 kept = c(step2 = min(t2["R", ]), step3 = min(t3m["R", ], t3v["R", ])),
                 alpha = alpha, seed = seed, native = all_native),
            class = "aw_micom")
}

#' Measurement invariance of composites (MICOM), compiled
#'
#' Henseler, Ringle and Sarstedt's (2016) three-step test of measurement
#' invariance for two groups of cases, which the PLS-SEM Primer asks for
#' before any multigroup analysis. Step 1 (configural invariance) holds for the
#' estimation by construction: the pooled sample and both groups are estimated
#' as `seminr::estimate_pls()` estimates them, with the model's indicators,
#' measurement and structural model, inner weighting scheme and settings; that
#' the data were collected and treated alike in both groups is for the
#' researcher to confirm. Steps 2 and 3 are permutation tests. MICOM compares
#' composites, so a reflective construct enters as the Mode A composite of its
#' indicators: its weights are those of the PLS algorithm, which the
#' consistent-PLS correction of loadings and paths leaves unchanged.
#'
#' **Step 2, compositional invariance.** For each construct, `c` is the
#' correlation of its composite scores in the pooled data, standardized over
#' all cases, under group 1's and under group 2's outer weights. The test asks
#' whether `c` is significantly below 1: `p_value` is the share of permutations
#' whose correlation `c_u` is at most `c`, and `c_quantile` the `alpha`
#' quantile of the `c_u` (the 5% quantile by default). A construct with one
#' indicator has `c = 1` (its composite is the indicator in both groups).
#'
#' **Step 3, equal composite means and variances.** With the pooled sample's
#' weights, each construct's composite scores in the
#' standardized pooled data are compared between the groups: `mean_diff`,
#' group 1's mean minus group 2's, and `logvar_ratio`, the log of group 1's
#' variance divided by group 2's. Each has a two-sided permutation p-value (the
#' share of permutations at least as far from zero) and the `alpha / 2` and
#' `1 - alpha / 2` quantiles of its permutation values (2.5% and 97.5% by
#' default).
#'
#' **Verdict.** For each construct, `"full"` when Step 2 and both Step 3
#' equalities hold (the groups' data can be pooled), `"partial"` when Step 2
#' holds but a Step 3 equality does not (their standardized path coefficients
#' can be compared in a multigroup analysis), `"none"` when Step 2 fails. A
#' test fails when its p-value is below `alpha`.
#'
#' Each permutation shuffles the group labels and re-estimates both permuted
#' groups, with the compiled PLS-SEM engine when the model is in its subset
#' (as for [aw_boot_pls()]) and with `seminr::estimate_pls()` otherwise, with
#' identical results. A permutation in which a group cannot be estimated (for
#' example an indicator that is constant within it) is left out of Step 2;
#' `kept` reports the numbers used.
#'
#' The model needs complete data in its indicators; higher-order constructs and
#' interaction terms are not supported. Step 2 can differ from
#' `cSEM::testMICOM()`, which applies the weights to unstandardized data, so
#' that its `c` changes with the units of the indicators; before version
#' 0.7.1, `cSEM` also compared other cases in Step 3 when the data were not
#' sorted by group (`docs/adr/0009-micom-and-mga.md`).
#'
#' @param pls_model A model estimated by `seminr::estimate_pls()` on the cases
#'   of both groups.
#' @param condition A logical vector, `TRUE` for the cases of group 1, one
#'   element per case.
#' @param nperm The number of permutations (default 5,000, as Henseler, Ringle
#'   and Sarstedt (2016) advise).
#' @param alpha The significance level (default 0.05); it also sets the
#'   reported permutation quantiles.
#' @param seed The seed; when `NULL`, one is drawn with
#'   `sample.int(100000, 1)`, as `aw_boot_pls()` does. Permutation `u` is drawn
#'   after `set.seed(seed + u)`, and the caller's random-number state is
#'   restored afterwards, so a call advances it by that one draw at most.
#' @return An object of class `aw_micom`, a list: `step2` (`construct`, `c`,
#'   `c_quantile`, `p_value`, `invariant`); `step3` (`construct`,
#'   `mean_diff`, `mean_lower`, `mean_upper`, `mean_p`, `equal_mean`,
#'   `logvar_ratio`, `logvar_lower`, `logvar_upper`, `logvar_p`,
#'   `equal_variance`); `invariance` (each construct's verdict); `permutations`
#'   (matrices `c`, `mean_diff` and `logvar_ratio`, one row per permutation;
#'   `NA` where a group could not be estimated); `groups` (the group sizes);
#'   `nperm`; `kept` (permutations used in Step 2 and Step 3); `alpha`; `seed`;
#'   and `native` (`TRUE` when the compiled engine estimated every permutation).
#' @references
#' Henseler, J., Ringle, C. M., & Sarstedt, M. (2016). Testing measurement
#' invariance of composites using partial least squares. *International
#' Marketing Review, 33*(3), 405-431. \doi{10.1108/IMR-09-2014-0304}
#' @seealso [aw_estimate_pls_mga()] for the multigroup analysis that follows.
#' @export
#' @examplesIf requireNamespace("seminr", quietly = TRUE)
#' library(seminr)
#' mm <- constructs(composite("Image", multi_items("IMAG", 1:5)),
#'                  composite("Value", multi_items("PERV", 1:2)),
#'                  composite("Satisfaction", multi_items("CUSA", 1:3)))
#' sm <- relationships(paths(from = "Image", to = c("Value", "Satisfaction")),
#'                     paths(from = "Value", to = "Satisfaction"))
#' model <- estimate_pls(mobi, mm, sm)
#' aw_test_micom(model, mobi$CUEX1 < 8, nperm = 200, seed = 123)
aw_test_micom <- function(pls_model, condition, nperm = 5000, alpha = 0.05, seed = NULL) {
  aw_micom_impl(pls_model, condition, nperm, alpha, seed, TRUE)
}

#' @export
print.aw_micom <- function(x, digits = 4L, ...) {
  f <- function(v) formatC(v, digits = digits, format = "f")
  yes <- function(v) ifelse(v, "yes", "no")
  cat("MICOM: measurement invariance of composites (Henseler, Ringle & Sarstedt, 2016)\n")
  cat(sprintf("Group 1 (condition TRUE): %d cases; group 2: %d cases. %d permutations, seed %s%s.\n",
              x$groups[[1L]], x$groups[[2L]], x$nperm, format(x$seed),
              if (x$kept[["step2"]] < x$nperm) sprintf("; %d used in Step 2 (a group could not be estimated in the others)", x$kept[["step2"]]) else ""))
  cat("\nStep 1, configural invariance: both groups were estimated with the same indicators, model,\n",
      "settings and algorithm; that the data were collected and treated alike is for you to confirm.\n", sep = "")
  pct <- function(q) paste0(format(100 * q), "%")
  q2 <- paste(pct(x$alpha), "quantile")
  lo <- pct(x$alpha / 2)
  hi <- pct(1 - x$alpha / 2)
  cat(sprintf("\nStep 2, compositional invariance (H0: c = 1; rejected when p < %s)\n", format(x$alpha)))
  s2 <- x$step2
  t2 <- data.frame(Construct = s2$construct, c = f(s2$c), q = f(s2$c_quantile), p = f(s2$p_value),
                   Invariant = yes(s2$invariant), check.names = FALSE)
  names(t2)[3L] <- q2
  print(t2, row.names = FALSE)
  s3 <- x$step3
  step3 <- function(label, d, l, u, p, eq) {
    out <- data.frame(Construct = s3$construct, d = f(d), l = f(l), u = f(u), p = f(p), Equal = yes(eq), check.names = FALSE)
    names(out)[2:4] <- c(label, lo, hi)
    print(out, row.names = FALSE)
  }
  cat("\nStep 3a, equal composite means (H0: difference = 0)\n")
  step3("Difference", s3$mean_diff, s3$mean_lower, s3$mean_upper, s3$mean_p, s3$equal_mean)
  cat("\nStep 3b, equal composite variances (H0: log variance ratio = 0)\n")
  step3("Log ratio", s3$logvar_ratio, s3$logvar_lower, s3$logvar_upper, s3$logvar_p, s3$equal_variance)
  cat("\nMeasurement invariance by construct:\n")
  iv <- x$invariance
  print(data.frame(Construct = iv$construct, Invariance = iv$invariance, check.names = FALSE), row.names = FALSE)
  cat("Full: the groups' data can be pooled. Partial: their standardized path coefficients can be compared\n",
      "(multigroup analysis). None: compare neither.\n", sep = "")
  invisible(x)
}
