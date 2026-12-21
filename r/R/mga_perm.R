# The permutation test of multigroup differences in path coefficients (Chin
# and Dibbern, 2010): docs/adr/0009-micom-and-mga.md, decision 5. The
# permutations, checks and kernel hand-over are those of MICOM (micom.R).

# The data the permutations draw from: the model's raw data with each observed
# indicator (`obs`) standardized within each original group (scale(), n - 1),
# as cSEM 0.7.1 does (decision 5).
aw_mgaperm_data <- function(pls_model, obs, condition) {
  d <- pls_model$rawdata
  for (g in list(condition, !condition)) {
    x <- scale(as.matrix(d[g, obs, drop = FALSE]))
    attributes(x) <- list(dim = dim(x))
    d[g, obs] <- x
  }
  d
}

# One group's path coefficients (the paths src -> tgt) as
# seminr::estimate_pls() estimates them on the rows `rows` of `data`, with the
# model's own measurement and structural model, inner weighting scheme and
# settings. `quiet` (the permutations): NULL instead of an error, and no
# warnings. NULL also when a coefficient is not finite.
aw_mgaperm_group <- function(pls_model, data, rows, src, tgt, quiet) {
  s <- pls_model$settings
  fit <- function() {
    suppressMessages(seminr::estimate_pls(data = data[rows, , drop = FALSE],
                                          measurement_model = pls_model$measurement_model,
                                          structural_model = pls_model$smMatrix,
                                          inner_weights = pls_model$inner_weights,
                                          missing = s$missing, missing_value = s$missing_value,
                                          maxIt = s$maxIt, stopCriterion = s$stopCriterion))
  }
  est <- if (quiet) tryCatch(suppressWarnings(fit()), error = function(e) NULL) else fit()
  if (is.null(est)) return(NULL)
  B <- est$path_coef
  b <- B[cbind(match(src, rownames(B)), match(tgt, colnames(B)))]
  if (all(is.finite(b))) b else NULL
}

# The differences group 1 minus group 2 for each permuted condition (the
# columns of `conds`), from seminr, one permutation and group at a time.
aw_mgaperm_plain <- function(pls_model, data, src, tgt, conds) {
  m <- ncol(conds)
  D <- matrix(NA_real_, m, length(src))
  ok <- logical(m)
  for (u in seq_len(m)) {
    a <- aw_mgaperm_group(pls_model, data, conds[, u], src, tgt, TRUE)
    b <- if (is.null(a)) NULL else aw_mgaperm_group(pls_model, data, !conds[, u], src, tgt, TRUE)
    if (!is.null(b)) {
      D[u, ] <- a - b
      ok[u] <- TRUE
    }
  }
  list(D = D, ok = ok)
}

# The same from the compiled kernel (spec with wonly = 2): `cols` are the
# columns of the paths in its rows, the last column the status (1 when
# consistent PLS is undefined). A permutation the kernel could not estimate
# goes to seminr (counted in `seminr`), so the result is the plain path's.
aw_mgaperm_native <- function(spec, pls_model, data, src, tgt, cols, conds) {
  m <- ncol(conds)
  n1 <- sum(conds[, 1L])
  idx1 <- matrix(0L, n1, m)
  idx2 <- matrix(0L, nrow(conds) - n1, m)
  for (u in seq_len(m)) {
    idx1[, u] <- which(conds[, u])
    idx2[, u] <- which(!conds[, u])
  }
  J <- length(spec$cons)
  width <- length(spec$items) * (1L + J) + J * J + 1L
  o1 <- aw_micom_kernel(spec, idx1, width)
  o2 <- aw_micom_kernel(spec, idx2, width)
  need <- attr(o1, "failed") | attr(o2, "failed")
  D <- o1[, cols, drop = FALSE] - o2[, cols, drop = FALSE]
  attributes(D) <- list(dim = c(m, length(cols)))
  ok <- !need
  ok[ok] <- o1[ok, width] != 1 & o2[ok, width] != 1 & apply(is.finite(D[ok, , drop = FALSE]), 1L, all)
  D[!ok, ] <- NA_real_
  if (any(need)) {
    p <- aw_mgaperm_plain(pls_model, data, src, tgt, conds[, need, drop = FALSE])
    D[need, ] <- p$D
    ok[need] <- p$ok
  }
  list(D = D, ok = ok, seminr = sum(need))
}

# The kernel spec on the transformed data: its observed indicators replaced by
# their columns of `data` (in the second stage and, with interaction terms,
# the first), and wonly = 2 (weights, loadings, paths and status).
aw_mgaperm_spec <- function(spec, data) {
  obs <- if (is.null(spec$stage1)) spec$items else spec$stage1$items
  X <- as.matrix(data[, obs, drop = FALSE])
  storage.mode(X) <- "double"
  attributes(X) <- list(dim = dim(X))
  if (is.null(spec$stage1)) {
    spec$X <- X
  } else {
    spec$X[, spec$k1] <- X
    spec$stage1$X <- X
  }
  spec$wonly <- 2L
  spec
}

aw_mgaperm_impl <- function(pls_model, condition, nperm, alpha, seed, native) {
  obs <- aw_mg_check(pls_model, condition, nperm, alpha, seed, "aw_test_mga_perm()", TRUE)
  X <- as.matrix(pls_model$rawdata[, obs, drop = FALSE])
  aw_mg_flat(X, obs, condition)
  src <- unname(pls_model$smMatrix[, "source"])
  tgt <- unname(pls_model$smMatrix[, "target"])
  # The observed groups, with seminr on both paths; its errors and warnings
  # reach the caller.
  est <- lapply(list(condition, !condition), function(rows) {
    tryCatch(aw_mgaperm_group(pls_model, pls_model$rawdata, rows, src, tgt, FALSE), error = function(e) e)
  })
  for (g in 1:2) {
    if (inherits(est[[g]], "error") || is.null(est[[g]])) {
      stop(sprintf("Group %d cannot be estimated%s", g,
                   if (inherits(est[[g]], "error")) paste0(": ", conditionMessage(est[[g]])) else " (a path coefficient is not finite)"),
           call. = FALSE)
    }
  }
  d_obs <- est[[1L]] - est[[2L]]
  data <- aw_mgaperm_data(pls_model, obs, condition)
  Xt <- as.matrix(data[, obs, drop = FALSE])
  attributes(Xt) <- list(dim = dim(Xt))
  spec <- if (native) aw_pls_spec(pls_model) else NULL
  if (!is.null(spec)) {
    spec <- aw_mgaperm_spec(spec, data)
    if (is.null(aw_pls_run(spec, matrix(which(condition), ncol = 1L)))) spec <- NULL
  }
  if (native && is.null(spec)) {
    message("aw_test_mga_perm(): the compiled engine cannot estimate this model, so seminr estimates every permuted group; this takes longer.")
  }
  cols <- if (is.null(spec)) NULL else {
    p <- length(spec$items)
    J <- length(spec$cons)
    p + p * J + (match(tgt, spec$cons) - 1L) * J + match(src, spec$cons)
  }
  R <- as.integer(nperm)
  P <- length(src)
  Dp <- matrix(NA_real_, R, P)
  all_native <- !is.null(spec)
  seed <- aw_mg_permutations(condition, nperm, seed, function(runs, conds) {
    est <- which(!aw_micom_degenerate(Xt, conds))
    if (!length(est)) return(invisible())
    sub <- conds[, est, drop = FALSE]
    if (is.null(spec)) {
      w <- aw_mgaperm_plain(pls_model, data, src, tgt, sub)
    } else {
      w <- aw_mgaperm_native(spec, pls_model, data, src, tgt, cols, sub)
      if (w$seminr > 0L) all_native <<- FALSE
    }
    for (i in seq_along(est)) if (w$ok[i]) Dp[runs[est[i]], ] <<- w$D[i, ]
  })
  tests <- vapply(seq_len(P), function(k) {
    x <- Dp[is.finite(Dp[, k]), k]
    Rk <- length(x)
    if (!Rk || !is.finite(d_obs[k])) return(c(NA_real_, NA_real_, NA_real_, Rk))
    q <- stats::quantile(x, c(alpha / 2, 1 - alpha / 2), names = FALSE)
    c((sum(abs(x) >= abs(d_obs[k])) + 1) / (Rk + 1), q[1L], q[2L], Rk)
  }, numeric(4))
  paths <- data.frame(source = src, target = tgt, group1 = est[[1L]], group2 = est[[2L]], diff = d_obs,
                      lower = tests[2L, ], upper = tests[3L, ], p_value = tests[1L, ], significant = tests[1L, ] < alpha,
                      stringsAsFactors = FALSE)
  rownames(paths) <- paste(src, "->", tgt)
  colnames(Dp) <- rownames(paths)
  structure(list(paths = paths, permutations = Dp, groups = c(group1 = sum(condition), group2 = sum(!condition)),
                 nperm = R, kept = if (P) min(tests[4L, ]) else 0, alpha = alpha, seed = seed, native = all_native),
            class = "aw_mga_perm")
}

#' Permutation test of multigroup differences in path coefficients, compiled
#'
#' The permutation test of Chin and Dibbern (2010), which the PLS-SEM Primer
#' uses to compare the path coefficients of two groups once MICOM
#' ([aw_test_micom()]) has established at least partial measurement
#' invariance. Both groups are estimated as `seminr::estimate_pls()` estimates
#' them, with the model's measurement and structural model, inner weighting
#' scheme and settings; for each path, `diff` is group 1's coefficient minus
#' group 2's.
#'
#' Each permutation shuffles the group labels and re-estimates both permuted
#' groups, with the compiled PLS-SEM engine when the model is in its subset
#' (as for [aw_boot_pls()]) and with `seminr::estimate_pls()` otherwise, with
#' identical results. As in `cSEM::testMGD()`, the permuted groups are drawn
#' from the data with each group's indicators standardized within that group,
#' so that group differences in indicator means and variances, which partial
#' invariance allows, do not enter the test. The two-sided p-value is the share
#' of permutations whose difference is at least as large in absolute value,
#' with the correction of Phipson and Smyth (2010) that keeps it above zero:
#' `(k + 1) / (R + 1)`. A permutation in which a group cannot be estimated (an
#' indicator constant within it, or consistent PLS undefined) is left out;
#' `kept` reports the number used.
#'
#' The model needs complete data in its indicators; higher-order constructs are
#' not supported. Models with two-stage interaction terms are supported.
#'
#' @param pls_model A model estimated by `seminr::estimate_pls()` on the cases
#'   of both groups.
#' @param condition A logical vector, `TRUE` for the cases of group 1, one
#'   element per case.
#' @param nperm The number of permutations (default 5,000).
#' @param alpha The significance level (default 0.05); it also sets the
#'   reported permutation quantiles.
#' @param seed The seed; when `NULL`, one is drawn with
#'   `sample.int(100000, 1)`, as `aw_boot_pls()` does. Permutation `u` is drawn
#'   after `set.seed(seed + u)`, and the caller's random-number state is
#'   restored afterwards, so a call advances it by that one draw at most.
#' @return An object of class `aw_mga_perm`, a list: `paths`, one row per path
#'   (`source`, `target`, `group1`, `group2`, `diff`, `lower` and `upper` (the
#'   `alpha / 2` and `1 - alpha / 2` quantiles of the permutation
#'   differences), `p_value`, `significant`); `permutations` (the permutation
#'   differences, one row per permutation, `NA` where a group could not be
#'   estimated); `groups`; `nperm`; `kept`; `alpha`; `seed`; and `native`
#'   (`TRUE` when the compiled engine estimated every permutation).
#' @references
#' Chin, W. W., & Dibbern, J. (2010). An introduction to a permutation based
#' procedure for multi-group PLS analysis: Results of tests of differences on
#' simulated data and a cross cultural analysis of the sourcing of information
#' system services between Germany and the USA. In V. Esposito Vinzi, W. W.
#' Chin, J. Henseler, & H. Wang (Eds.), *Handbook of partial least squares*
#' (pp. 171-193). Springer. \doi{10.1007/978-3-540-32827-8_8}
#'
#' Phipson, B., & Smyth, G. K. (2010). Permutation p-values should never be
#' zero: Calculating exact p-values when permutations are randomly drawn.
#' *Statistical Applications in Genetics and Molecular Biology, 9*(1), Article
#' 39. \doi{10.2202/1544-6115.1585}
#' @seealso [aw_test_micom()], which must come first; [aw_estimate_pls_mga()]
#'   for the bootstrap multigroup analysis.
#' @export
#' @examplesIf requireNamespace("seminr", quietly = TRUE)
#' library(seminr)
#' mm <- constructs(composite("Image", multi_items("IMAG", 1:5)),
#'                  composite("Value", multi_items("PERV", 1:2)),
#'                  composite("Satisfaction", multi_items("CUSA", 1:3)))
#' sm <- relationships(paths(from = "Image", to = c("Value", "Satisfaction")),
#'                     paths(from = "Value", to = "Satisfaction"))
#' model <- estimate_pls(mobi, mm, sm)
#' aw_test_mga_perm(model, mobi$CUEX1 < 8, nperm = 200, seed = 123)
aw_test_mga_perm <- function(pls_model, condition, nperm = 5000, alpha = 0.05, seed = NULL) {
  aw_mgaperm_impl(pls_model, condition, nperm, alpha, seed, TRUE)
}

#' @export
print.aw_mga_perm <- function(x, digits = 4L, ...) {
  f <- function(v) formatC(v, digits = digits, format = "f")
  pct <- function(q) paste0(format(100 * q), "%")
  cat("Permutation multigroup analysis (Chin & Dibbern, 2010)\n")
  cat(sprintf("Group 1 (condition TRUE): %d cases; group 2: %d cases. %d permutations, seed %s%s.\n",
              x$groups[[1L]], x$groups[[2L]], x$nperm, format(x$seed),
              if (x$kept < x$nperm) sprintf("; %d used (a group could not be estimated in the others)", x$kept) else ""))
  cat("Compare path coefficients only after MICOM (aw_test_micom()) has shown at least partial invariance.\n\n")
  p <- x$paths
  out <- data.frame(Path = rownames(p), `Group 1` = f(p$group1), `Group 2` = f(p$group2), Difference = f(p$diff),
                    lo = f(p$lower), hi = f(p$upper), p = f(p$p_value), Sig. = ifelse(p$significant, "yes", "no"),
                    check.names = FALSE)
  names(out)[5:6] <- c(pct(x$alpha / 2), pct(1 - x$alpha / 2))
  print(out, row.names = FALSE)
  cat(sprintf("Two-sided p-values, (k + 1) / (R + 1); a difference is significant when p < %s.\n", format(x$alpha)))
  invisible(x)
}
