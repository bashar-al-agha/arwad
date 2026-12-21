# See research/measurement/path-design.md for assumptions and derivations.
# The upper bound uses reciprocal cycles. Every within edge is a lower
# limit and every cross edge is an upper limit, reversing aw_lr_cycle().
aw_path_positive_cap <- function(lo, hi, same) {
  if (any(hi[!same] <= 0)) return(0)
  keep <- same & lo > 0
  if (!any(keep)) return(1)
  a <- b <- matrix(-Inf, nrow(lo), ncol(lo))
  a[keep] <- log(lo[keep])
  b[!same] <- -log(hi[!same])
  best <- aw_lr_walk(a, b, trace = FALSE)
  if (best <= 0) 1 else min(1, exp(-best) + 1e-12)
}

# The two signs are handled separately so a weak sign never forces the
# absolute value to be positive. The diagonal encodes 0 <= loading^2 <= 1.
aw_path_pair <- function(lo, hi, group) {
  same <- outer(group, group, "==")
  diag(lo) <- 0
  diag(hi) <- 1
  if (any(hi[same] <= 0)) return(c(NA_real_, NA_real_))
  upper <- aw_path_positive_cap(lo, hi, same)
  pos <- hi
  pos[!same] <- lo[!same]
  left <- aw_lr_cycle(pos, group, 0)$lower
  tmp <- lo[!same]
  lo[!same] <- -hi[!same]
  hi[!same] <- -tmp
  lower <- -aw_path_positive_cap(lo, hi, same)
  neg <- hi
  neg[!same] <- lo[!same]
  right <- -aw_lr_cycle(neg, group, 0)$lower
  interval <- c(max(left, lower), min(right, upper))
  if (anyNA(interval) || interval[1L] > interval[2L]) return(c(NA_real_, NA_real_))
  interval
}

# Three correlations are cosines of angles between unit vectors.
aw_path_psd <- function(box) {
  if (anyNA(box)) return(NULL)
  angles <- acos(box[, 2:1, drop = FALSE])
  ans <- box
  for (i in 1:3) {
    a <- angles[-i, 1L]
    b <- angles[-i, 2L]
    near <- max(0, a[1L] - b[2L], a[2L] - b[1L])
    far <- pi - max(0, sum(a) - pi, pi - sum(b))
    ans[i, 1L] <- max(box[i, 1L], cos(far) - 1e-11)
    ans[i, 2L] <- min(box[i, 2L], cos(near) + 1e-11)
  }
  if (any(ans[, 1L] > ans[, 2L])) return(NULL)
  ans
}

# Optimize (p + q*a + r*a^2) / (1-a^2). The roots of the derivative
# numerator are reciprocal. Only the smaller magnitude root can be inside.
aw_path_extrema <- function(a, p, q, r) {
  h <- p + r
  if (h != 0 && abs(h) >= abs(q)) {
    ratio <- q / h
    root <- -ratio / (1 + sqrt(max(0, 1 - ratio^2)))
    if (root > a[1L] && root < a[2L]) a <- c(a, root)
  }
  range((p + a * (q + a * r)) / ((1 - a) * (1 + a)))
}

aw_path_effects <- function(box) {
  a <- box[1L, ]
  ans <- rbind(first = a, mediator = c(-Inf, Inf), direct = c(-Inf, Inf),
               indirect = c(-Inf, Inf), total = box[2L, ])
  colnames(ans) <- c("lower", "upper")
  if (max(abs(a)) >= 1 - 1e-9) return(ans)
  extremes <- matrix(numeric(), nrow = 3L, ncol = 0L)
  for (t in box[2L, ]) {
    for (u in box[3L, ]) {
      extremes <- cbind(extremes, rbind(aw_path_extrema(a, u, -t, 0),
                                         aw_path_extrema(a, t, -u, 0),
                                         aw_path_extrema(a, 0, u, -t)))
    }
  }
  ans[2:4, 1L] <- apply(extremes, 1L, min)
  ans[2:4, 2L] <- apply(extremes, 1L, max)
  ans
}

aw_path_envelope <- function(ranges, selected, k) {
  effects <- dimnames(ranges)[[1L]]
  out <- data.frame(budget = k, effect = effects, lower = NA_real_, upper = NA_real_,
                    sign = "indeterminate", lower_id = NA_integer_, upper_id = NA_integer_)
  if (!length(selected)) return(out)
  for (i in seq_along(effects)) {
    l <- selected[which.min(ranges[i, 1L, selected])]
    u <- selected[which.max(ranges[i, 2L, selected])]
    out$lower_id[i] <- l
    out$upper_id[i] <- u
    out$lower[i] <- ranges[i, 1L, l]
    out$upper[i] <- ranges[i, 2L, u]
    out$sign[i] <- if (!is.finite(out$lower[i]) || !is.finite(out$upper[i])) {
      "unbounded"
    } else if (out$lower[i] > 0) {
      "positive"
    } else if (out$upper[i] < 0) {
      "negative"
    } else "unresolved"
  }
  out
}

#' Robustness intervals for a standardized three-factor path model
#'
#' Experimental simultaneous outer intervals for the linear projections
#' M on X and Y on X and M. Item errors may be correlated, and a specified
#' number of indicators may be arbitrary. These are associational parameters.
#'
#' @param data Data frame of iid rows with finite numeric, already keyed items.
#' @param blocks Named list of three disjoint character vectors of item names.
#'   Name the predictor \code{X}, mediator \code{M} and outcome \code{Y}.
#'   Each must have at least \code{max_invalid + 2} items.
#' @param method Explicitly specify \code{"gaussian"} for bivariate Gaussian
#'   valid item pairs or \code{"bounded"} for known scale endpoints.
#' @param max_invalid Maximum total number of arbitrary items across all blocks.
#' @param error_cor Upper bound on absolute residual correlations between
#'   valid items, within and across blocks, from zero to one.
#' @param alpha Joint error level, at least 0.0001 and below 0.5.
#' @param bounds Required for bounded inference. Common prespecified response
#'   endpoints such as \code{c(1, 7)}. Bounded ratings are scored numerically.
#' @details
#' Each valid indicator measures only its own factor with a positive
#' loading. Its error must be orthogonal to all three factors. The factors
#' are standardized and X and M must not be perfectly correlated.
#' Simultaneous two-sided limits use Bonferroni across item pairs and tails.
#' Closed paths of item ratios bound each factor correlation in both
#' directions. The three intervals are checked for compatibility with a
#' positive semidefinite correlation matrix. A single candidate exclusion
#' is used for all three pairs and all five coefficients.
#'
#' With a, t and u the XM, XY and MY correlations, the first coefficient
#' is a, the mediator coefficient is (u - a t)/(1 - a squared), the direct
#' coefficient is (t - a u)/(1 - a squared), the indirect coefficient is
#' the product of the first and mediator coefficients, and the total is t.
#' Endpoints optimize over the correlation rectangle, which may contain
#' infeasible triples. Intervals may be conservative. Adjusted quantities
#' are unbounded if the XM range reaches within 1e-9 of either singularity.
#' No compatible candidate gives an indeterminate result. A compatible
#' candidate need not be a correctly specified model.
#'
#' Coverage requires the prespecified budget and residual allowance to
#' include the actual contamination. No causal conclusion follows from
#' these intervals. The computation allows at most 24 items, 10000
#' candidate sets and a work limit on the number and size of submodels.
#' Bounded inference permits 1500 distinct response pairs per item pair.
#' @return An object of class \code{aw_path_robustness}. \code{intervals}
#'   contains the joint envelopes, signs and the candidate IDs attaining
#'   each endpoint. \code{candidates} identifies exclusions and conflicts.
#'   \code{correlations} and \code{coefficients} are arrays indexed by
#'   parameter, endpoint and candidate. \code{settings} records the design.
#' @seealso [aw_latent_robustness()] for a two-factor lower bound.
#' @examples
#' set.seed(417)
#' x <- rnorm(800)
#' m <- 0.5 * x + sqrt(0.75) * rnorm(800)
#' y <- 0.6 * m + 0.8 * rnorm(800)
#' items <- function(z) replicate(3, z + 0.45 * rnorm(length(z)))
#' d <- as.data.frame(cbind(items(x), items(m), items(y)))
#' blocks <- list(X = names(d)[1:3], M = names(d)[4:6], Y = names(d)[7:9])
#' fit <- aw_path_robustness(d, blocks, "gaussian", max_invalid = 1)
#' fit$intervals[fit$intervals$effect == "indirect", ]
#' @export
aw_path_robustness <- function(data, blocks, method, max_invalid = 1L,
                               error_cor = 0, alpha = 0.05, bounds = NULL) {
  roles <- c("X", "M", "Y")
  if (!is.list(blocks) || length(blocks) != 3L || !setequal(names(blocks), roles)) {
    stop("Name the three blocks X, M and Y.", call. = FALSE)
  }
  blocks <- blocks[roles]
  if (missing(method) || !is.character(method) || length(method) != 1L ||
      !method %in% c("gaussian", "bounded")) {
    stop("Choose method = 'gaussian' or 'bounded'.", call. = FALSE)
  }
  if (!is.numeric(max_invalid) || length(max_invalid) != 1L || !is.finite(max_invalid) ||
      max_invalid < 0 || max_invalid != floor(max_invalid) ||
      max_invalid > min(lengths(blocks)) - 2L) {
    stop("max_invalid must be a whole number leaving at least two items per block.",
         call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha < 1e-4 || alpha >= 0.5) {
    stop("alpha must be at least 0.0001 and below 0.5.", call. = FALSE)
  }
  error_cor <- aw_mr_unit(error_cor, "error_cor")
  links <- data.frame(x = c("X", "X", "M"), y = c("M", "Y", "Y"), direction = 1L)
  z <- aw_mr_design(data, blocks, links, 1, max_invalid, method, bounds)$z
  max_invalid <- as.integer(max_invalid)
  p <- ncol(z)
  count <- sum(choose(p, 0:max_invalid))
  if (p > 24L || count > 10000 || count * p^4 > 5e7) {
    stop("Too many items or candidate sets for exhaustive analysis.", call. = FALSE)
  }
  count <- as.integer(round(count))
  tail_alpha <- alpha / (2 * choose(p, 2))
  # Distinct labels request lower limits for every item pair. Negating
  # the second item gives upper limits without changing pair membership.
  lo <- aw_lr_limits(z, seq_len(p), 1, method, tail_alpha) - error_cor
  hi <- -aw_lr_limits(z, seq_len(p), -1, method, tail_alpha) + error_cor
  lo <- pmax(lo, -1)
  hi <- pmin(hi, 1)
  diag(lo) <- 0
  diag(hi) <- 1
  group <- rep(roles, lengths(blocks))
  endpoints <- c("lower", "upper")
  params <- c("first", "mediator", "direct", "indirect", "total")
  correlations <- array(NA_real_, c(3L, 2L, count),
                        list(c("XM", "XY", "MY"), endpoints, NULL))
  coefficients <- array(NA_real_, c(5L, 2L, count), list(params, endpoints, NULL))
  memo <- new.env(parent = emptyenv())
  pair <- function(k, excluded) {
    idx <- which(group %in% c(links$x[k], links$y[k]))
    idx <- setdiff(idx, excluded)
    key <- paste(idx, collapse = ",")
    if (is.null(memo[[key]])) {
      memo[[key]] <- aw_path_pair(lo[idx, idx], hi[idx, idx], group[idx])
    }
    memo[[key]]
  }
  id <- 0L
  removed <- integer(count)
  invalid <- vector("list", count)
  status <- rep("conflict", count)
  for (k in 0:max_invalid) {
    sets <- if (k == 0L) list(integer()) else utils::combn(p, k, simplify = FALSE)
    for (exclude in sets) {
      id <- id + 1L
      invalid[[id]] <- colnames(z)[exclude]
      removed[id] <- k
      box <- aw_path_psd(t(vapply(1:3, pair, numeric(2), excluded = exclude)))
      if (is.null(box)) next
      correlations[, , id] <- box
      coefficients[, , id] <- aw_path_effects(box)
      status[id] <- if (all(is.finite(coefficients[, , id]))) "bounded" else "singular_range"
    }
  }
  intervals <- do.call(rbind, lapply(0:max_invalid, function(k) {
    aw_path_envelope(coefficients, which(removed <= k & status != "conflict"), k)
  }))
  candidates <- data.frame(id = seq_len(count), removed = removed,
                           invalid = I(invalid), status = status)
  settings <- list(n = nrow(z), blocks = blocks, method = method, max_invalid = max_invalid,
                   error_cor = error_cor, alpha = alpha, tail_alpha = tail_alpha, bounds = bounds)
  structure(list(intervals = intervals, candidates = candidates, correlations = correlations,
                 coefficients = coefficients, settings = settings), class = "aw_path_robustness")
}

#' @export
print.aw_path_robustness <- function(x, ...) {
  s <- x$settings
  cat("Experimental standardized associations for X, M and Y\n")
  cat(sprintf("n = %d, %s, %.3g%% joint confidence, |residual correlation| <= %g\n",
              s$n, s$method, 100 * (1 - s$alpha), s$error_cor))
  print(x$intervals, row.names = FALSE, ...)
  cat(sprintf("%d candidate sets, %d conflicting, %d with possible singularity\n",
              nrow(x$candidates), sum(x$candidates$status == "conflict"),
              sum(x$candidates$status == "singular_range")))
  invisible(x)
}
