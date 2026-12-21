# PLS multigroup analysis (PLS-MGA; Henseler, Ringle & Sinkovics, 2009), as
# seminr::estimate_pls_mga() computes it. Each rule below was matched to
# seminr 2.6.0 by black-box tests on its outputs and on the argument values it
# passes to seminr's exported functions (help pages, results and those values
# only; docs/adr/0009-micom-and-mga.md):
# - each group is estimated by seminr::estimate_pls() on the model's raw data
#   rows of that group (group 1: condition TRUE; group 1 first), with the
#   model's measurement and structural models, inner weighting scheme and
#   settings (missing-value treatment, maxIt, stopCriterion);
# - each group model is then bootstrapped (group 1 first) with nboot resamples
#   and the seed and cores given in `...` (NULL when not given); other
#   arguments in `...` change nothing;
# - for each path, both groups' bootstrap draws are cut to the first
#   min(B1, B2) resamples kept (fewer than nboot when resamples are left out);
#   the reported bootstrap means are mean() of those draws, and the p-value is
#   1 - k / B^2, where k counts the pairs (j, i) with
#   2 * m1 - t1[j] - 2 * m2 + t2[i] > 0: the one-sided probability that
#   group 1's path is not larger than group 2's.
# Two cases where seminr 2.6.0 stops with an R error from inside its code are
# handled on purpose (ADR-0009): a model with a single path ("dim(X) must have
# a positive length") gets its one-row table by the rules above; a group whose
# bootstrap kept no resample ("argument of length 0") stops, after the same
# estimation and bootstraps, with a message that says why.

# The compiled count of the B * B pairs (j, i) with
# 2 * m1 - t1[j] - 2 * m2 + t2[i] > 0, the terms in R's order of evaluation.
aw_mga_count_kernel <- function(t1, t2, m1, m2) {
  n <- length(t1)
  cnt <- 0
  for (j in seq_len(n)) {
    a <- 2 * m1 - t1[j]
    for (i in seq_len(n)) {
      if (a - 2 * m2 + t2[i] > 0) cnt <- cnt + 1
    }
  }
  cnt
}

aw_mga_count_unit <- function() {
  if (is.null(aw_state$mga_count)) aw_state$mga_count <- aw_compile(aw_mga_count_kernel, name = "aw_mga_count")
  aw_state$mga_count
}

# One path's bootstrap mean and p-value from two groups' draws of equal length.
aw_mga_path <- function(t1, t2) {
  m1 <- mean(t1)
  m2 <- mean(t2)
  n <- length(t1)
  k <- if (!all(is.finite(t1)) || !all(is.finite(t2))) {
    sum(outer(t1, t2, function(a, b) 2 * m1 - a - 2 * m2 + b) > 0)
  } else {
    aw_mga_count_unit()(as.double(t1), as.double(t2), m1, m2)
  }
  # as.double() avoids integer overflow beyond 46,340 resamples; below it the
  # value is that of seminr's integer length of the B * B comparison.
  c(m1, m2, 1 - k / (as.double(n) * n))
}

#' PLS multigroup analysis (PLS-MGA), compiled
#'
#' A compiled replacement for `seminr::estimate_pls_mga()`: it compares the
#' path coefficients of two groups of cases with the PLS-MGA test of Henseler,
#' Ringle and Sinkovics (2009). Each group is estimated as
#' `seminr::estimate_pls()` estimates it and bootstrapped with the compiled
#' PLS-SEM engine of [aw_boot_pls()], so the result is the data frame
#' `seminr::estimate_pls_mga()` returns, bit for bit, and the random-number
#' state after the call is the same.
#'
#' For each path the test compares every bootstrap estimate of group 1 with
#' every bootstrap estimate of group 2, each centred on its group's bootstrap
#' mean; `pls_mga_p` is the one-sided probability that group 1's path is not
#' larger than group 2's. When resamples are left out (inadmissible
#' consistent-PLS solutions, or cases lost to missing data), both groups use
#' their first `min(B1, B2)` bootstrap estimates, as seminr does.
#'
#' Calls outside the native subset go to `seminr::estimate_pls_mga()` itself:
#' `seminr` before 2.6.0, higher-order models, a `condition` that is not a
#' logical vector without `NA` with one element per case, an `nboot` that is
#' not a whole number of at least one, and arguments in `...` other than one
#' `seed` and one `cores`.
#'
#' Two differences from `seminr` 2.6.0, where it stops with an internal R
#' error: a model with a single path gets its one-row table (seminr fails with
#' "dim(X) must have a positive length"), and when a group's bootstrap keeps
#' no resample the error says so (seminr: "argument of length 0").
#'
#' @param pls_model A model estimated by `seminr::estimate_pls()` on the full
#'   sample.
#' @param condition A logical vector, `TRUE` for the cases of group 1.
#' @param nboot The number of bootstrap resamples per group (default `2000`).
#' @param ... `seed` and `cores` for the bootstraps, as in
#'   `seminr::bootstrap_model()`; the results do not depend on `cores`.
#' @return A data frame of class `seminr_pls_mga`, one row per path:
#'   `source`, `target`, `estimate` (full sample), `group1_beta`,
#'   `group2_beta`, `diff` (group 1 minus group 2), `group1_beta_mean`,
#'   `group2_beta_mean` (bootstrap means) and `pls_mga_p`.
#' @references
#' Henseler, J., Ringle, C. M., & Sinkovics, R. R. (2009). The use of partial
#' least squares path modeling in international marketing. In R. R. Sinkovics
#' & P. N. Ghauri (Eds.), *New challenges to international marketing*
#' (Advances in International Marketing, Vol. 20, pp. 277-319). Emerald.
#' @export
#' @examplesIf requireNamespace("seminr", quietly = TRUE)
#' library(seminr)
#' mm <- constructs(composite("Image", multi_items("IMAG", 1:5)),
#'                  composite("Value", multi_items("PERV", 1:2)),
#'                  composite("Satisfaction", multi_items("CUSA", 1:3)))
#' sm <- relationships(paths(from = "Image", to = c("Value", "Satisfaction")),
#'                     paths(from = "Value", to = "Satisfaction"))
#' model <- estimate_pls(mobi, mm, sm)
#' aw_estimate_pls_mga(model, mobi$CUEX1 < 8, nboot = 100, seed = 123, cores = 1)
aw_estimate_pls_mga <- function(pls_model, condition, nboot = 2000, ...) {
  if (!requireNamespace("seminr", quietly = TRUE)) stop("aw_estimate_pls_mga() needs the seminr package")
  dots <- list(...)
  s <- if (is.list(pls_model)) pls_model$settings else NULL
  whole <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v) && v >= 1 && v == round(v)
  dots_ok <- length(dots) == 0L ||
    (!is.null(names(dots)) && all(names(dots) %in% c("seed", "cores")) && !anyDuplicated(names(dots)) &&
       (is.null(dots[["cores"]]) || whole(dots[["cores"]])) &&
       (is.null(dots[["seed"]]) || (is.numeric(dots[["seed"]]) && length(dots[["seed"]]) == 1L && is.finite(dots[["seed"]]))))
  native <- aw_seminr_260() && inherits(pls_model, "pls_model") && !isTRUE(pls_model$hoc) &&
    is.data.frame(pls_model$rawdata) && is.logical(condition) && !anyNA(condition) &&
    length(condition) == nrow(pls_model$rawdata) && is.list(s) &&
    all(c("missing", "missing_value", "maxIt", "stopCriterion") %in% names(s)) && whole(nboot) && dots_ok
  if (!native) return(seminr::estimate_pls_mga(pls_model, condition, nboot = nboot, ...))
  est <- function(rows) {
    seminr::estimate_pls(data = pls_model$rawdata[rows, , drop = FALSE],
                         measurement_model = pls_model$measurement_model,
                         structural_model = pls_model$smMatrix,
                         inner_weights = pls_model$inner_weights,
                         missing = s$missing, missing_value = s$missing_value,
                         maxIt = s$maxIt, stopCriterion = s$stopCriterion)
  }
  g1 <- est(condition)
  g2 <- est(!condition)
  seed <- dots[["seed"]]
  cores <- if (is.null(dots[["cores"]])) 1L else dots[["cores"]]
  b1 <- aw_boot_pls(g1, nboot = nboot, seed = seed, cores = cores)
  b2 <- aw_boot_pls(g2, nboot = nboot, seed = seed, cores = cores)
  kept <- function(b) if (is.null(b$boot_paths)) 0L else dim(b$boot_paths)[3L]
  if (kept(b1) == 0L || kept(b2) == 0L) {
    stop(sprintf(paste0("PLS-MGA needs bootstrap estimates of both groups, but the bootstrap of group %s kept no resample ",
                        "(every resample was left out, for example as an inadmissible consistent-PLS solution); ",
                        "use more cases per group or more resamples"),
                 if (kept(b1) == 0L && kept(b2) == 0L) "1 and that of group 2" else if (kept(b1) == 0L) "1" else "2"),
         call. = FALSE)
  }
  src <- unname(pls_model$smMatrix[, "source"])
  tgt <- unname(pls_model$smMatrix[, "target"])
  B <- min(kept(b1), kept(b2))
  P <- length(src)
  est_full <- beta1 <- beta2 <- mean1 <- mean2 <- p <- numeric(P)
  for (k in seq_len(P)) {
    est_full[k] <- pls_model$path_coef[src[k], tgt[k]]
    beta1[k] <- g1$path_coef[src[k], tgt[k]]
    beta2[k] <- g2$path_coef[src[k], tgt[k]]
    r <- aw_mga_path(as.numeric(b1$boot_paths[src[k], tgt[k], seq_len(B)]),
                     as.numeric(b2$boot_paths[src[k], tgt[k], seq_len(B)]))
    mean1[k] <- r[1L]
    mean2[k] <- r[2L]
    p[k] <- r[3L]
  }
  out <- data.frame(source = src, target = tgt, estimate = est_full, group1_beta = beta1, group2_beta = beta2,
                    diff = beta1 - beta2, group1_beta_mean = mean1, group2_beta_mean = mean2, pls_mga_p = p,
                    stringsAsFactors = FALSE)
  rownames(out) <- paste(src, "->", tgt)
  class(out) <- c("seminr_pls_mga", "data.frame")
  out
}
