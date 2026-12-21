# Experimental congeneric model. See research/measurement/latent-design.md.
# W is a product of normalized row differences. Compute its empirical
# distribution over ALL unordered row pairs, using repeated cells once.
aw_lr_pairs <- function(x, y) {
  n <- length(x)
  key <- match(x, unique(x)) + as.double(n) * (match(y, unique(y)) - 1)
  row <- !duplicated(key)
  count <- as.double(tabulate(match(key, key[row])))
  x <- x[row]
  y <- y[row]
  m <- length(count)
  if (m > 1500L) {
    stop("Bounded inference supports at most 1500 distinct response pairs per item pair.",
         call. = FALSE)
  }
  # Canonical order keeps floating-point sums invariant to respondent order.
  j <- order(x, y)
  x <- x[j]
  y <- y[j]
  count <- count[j]
  idx <- which(upper.tri(matrix(FALSE, m, m)), arr.ind = TRUE)
  a <- idx[, 1L]
  b <- idx[, 2L]
  w <- c(0, (x[a] - x[b]) * (y[a] - y[b]))
  freq <- c(sum(count * (count - 1)) / 2, count[a] * count[b])
  list(w = w, share = freq / choose(n, 2), pairs = n %/% 2L)
}

aw_lr_evidence <- function(h, pairs) {
  z <- (pairs$w - h / 2) / (1 + h / 2)
  values <- vapply(c(0.1, 0.25, 0.5, 0.75, 0.95), function(b) {
    pairs$pairs * sum(pairs$share * log1p(b * z))
  }, numeric(1))
  peak <- max(values)
  peak + log(mean(exp(values - peak)))
}

aw_lr_bounded <- function(x, y, alpha) {
  pairs <- aw_lr_pairs(x, y)
  f <- function(h) aw_lr_evidence(h, pairs) + log(alpha)
  if (f(-1) <= 0) return(-1)
  if (f(1) >= 0) return(1)
  max(-1, stats::uniroot(f, c(-1, 1), tol = 1e-11, check.conv = TRUE)$root - 1e-10)
}

aw_lr_limits <- function(z, group, direction, method, alpha) {
  m <- ncol(z)
  bound <- matrix(NA_real_, m, m, dimnames = list(colnames(z), colnames(z)))
  for (i in seq_len(m - 1L)) {
    for (j in (i + 1L):m) {
      within <- group[i] == group[j]
      x <- z[, i]
      y <- z[, j] * (if (within) -1 else direction)
      if (method == "bounded") {
        lo <- aw_lr_bounded(x, y, alpha)
      } else {
        r <- if (diff(range(x)) == 0 || diff(range(y)) == 0) NA_real_ else stats::cor(x, y)
        lo <- if (!is.finite(r) || abs(r) >= 1 - 1e-10) -1 else {
          aw_mr_gaussian(r, nrow(z), alpha)
        }
      }
      bound[i, j] <- bound[j, i] <- if (within) -lo else lo
    }
  }
  diag(bound) <- 1
  bound
}

# Maximum sums of paths formed by concatenating one edge from each matrix.
aw_lr_product <- function(a, b) {
  best <- matrix(-Inf, nrow(a), ncol(b))
  for (i in seq_len(ncol(a))) {
    best <- pmax(best, outer(a[, i], b[i, ], "+"))
  }
  best
}

aw_lr_cycle <- function(bound, group, d) {
  m <- nrow(bound)
  same <- outer(group, group, "==")
  upper <- pmin(bound + d, 1)
  diag(upper) <- 1
  if (any(upper[same] <= 0)) {
    return(list(lower = NA_real_, status = "within_conflict", witness = NULL))
  }
  lower <- bound - d
  positive <- !same & lower > 0
  if (!any(positive)) return(list(lower = -1, status = "uninformative", witness = NULL))
  a <- b <- matrix(-Inf, m, m)
  a[same] <- -log(upper[same])
  b[positive] <- log(lower[positive])
  walk <- aw_lr_walk(a, b)
  best <- walk$best
  from <- walk$from
  mid <- walk$mid
  to <- walk$to
  ids <- rownames(bound)
  witness <- data.frame(from = ids[from], via = ids[mid], to = ids[to],
                        numerator = lower[cbind(mid, to)],
                        denominator = upper[cbind(from, mid)])
  if (best > 1e-10) {
    return(list(lower = NA_real_, status = "cycle_conflict", witness = witness))
  }
  # best can lie in (1e-12, 1e-10]; a correlation bound must stay within [0, 1].
  list(lower = min(1, max(0, exp(best) - 1e-12)), status = "bounded", witness = witness)
}

# Both the original and the reciprocal inequalities alternate between
# within-block and cross-block edges. A reciprocal graph can lack cycles.
aw_lr_walk <- function(a, b, trace = TRUE) {
  m <- nrow(a)
  edge <- aw_lr_product(a, b)
  paths <- vector("list", m + 1L)
  paths[[1L]] <- matrix(-Inf, m, m)
  diag(paths[[1L]]) <- 0
  best <- -Inf
  for (len in seq_len(m)) {
    paths[[len + 1L]] <- aw_lr_product(paths[[len]], edge)
    if (len %% 2L == 1L) next
    means <- diag(paths[[len + 1L]]) / len
    if (max(means) > best) {
      best <- max(means)
      first <- which.max(means)
      steps <- len
    }
  }
  if (!trace) return(best)
  # A positive cross pair always supplies a two-edge cycle via the diagonal.
  stopifnot(is.finite(best))
  v <- integer(steps + 1L)
  v[steps + 1L] <- first
  mid <- integer(steps)
  for (k in steps:1L) {
    dest <- v[k + 1L]
    v[k] <- which.max(paths[[k]][first, ] + edge[, dest])
    mid[k] <- which.max(a[v[k], ] + b[, dest])
  }
  list(best = best, from = v[-length(v)], mid = mid, to = v[-1L])
}

#' Lower bound for a latent correlation with potentially invalid indicators
#'
#' Experimental. Protect a directed two-factor correlation claim against
#' unknown invalid items and bounded residual correlations. No external
#' reliability floor is required. Read the model assumptions before use.
#'
#' @param data Data frame with independent, identically distributed rows of
#'   finite, numeric, already keyed items. Use at least four rows.
#' @param blocks Named list of two disjoint character vectors of item names.
#'   Each block must have at least \code{max_invalid + 2} items.
#' @param method Explicitly choose \code{"gaussian"} for bivariate normal
#'   valid item pairs or \code{"bounded"} for items with known endpoints.
#' @param max_invalid Maximum number of arbitrary indicators across both
#'   blocks. All possible invalid sets up to this size are considered.
#' @param error_cor Upper bound from zero to one on absolute residual
#'   correlations between valid items, within and across blocks.
#' @param target Prespecified minimum directed factor correlation, from
#'   zero to strictly below one.
#' @param direction Use 1 for a positive association or -1 for a negative one.
#' @param alpha Family error level, at least 0.0001 and below 0.5.
#' @param bounds Required for bounded inference. Supply common prespecified
#'   lower and upper scale endpoints such as \code{c(1, 7)}.
#' @details
#' Valid items must follow a congeneric model with positive loadings on
#' their own factor, zero cross-loadings and errors uncorrelated with both
#' factors. Invalid items may have arbitrary dependence. The method uses
#' one-sided Bonferroni limits for item pairs. These are correlation limits
#' for Gaussian items and limits on four times the covariance after scaling
#' to the unit interval for bounded items. The bounded method averages log
#' evidence over all row pairs. It treats ordered responses as numeric.
#'
#' Within-block upper limits and cross-block lower limits imply inequalities
#' for the factor correlation and unknown loadings. The products of ratios
#' around closed paths eliminate the loadings. Maximizing the geometric
#' mean yields a conservative lower bound. The minimum across compatible
#' candidate sets covers every budget at least as large as the actual
#' number of invalid items when the residual bound holds. A bound of -1
#' is uninformative. Conflicting candidates violate necessary inequalities.
#' If every candidate conflicts, support is unknown. Compatibility alone
#' does not establish model fit, identify invalid items or imply causality.
#'
#' At most 24 items, 10000 candidate sets and 50000000 candidate-weighted
#' fourth powers of the item count are supported. Bounded inference permits
#' 1500 distinct response combinations per pair. Gaussian pairs that are
#' constant or nearly perfectly correlated receive uninformative limits.
#' @return A list of class \code{aw_latent_robustness}. \code{frontier}
#'   reports the lower bound, support, conflicts and limiting candidate at
#'   each budget. \code{candidates} lists proposed invalid sets and results.
#'   \code{witness} gives each candidate's sequence of item ratios, or
#'   \code{NULL} when none exists. \code{limits} stores pair limits before
#'   the residual allowance. \code{settings} records the analysis design.
#' @seealso [aw_measurement_robustness()] for marginal score associations.
#' @examples
#' set.seed(341)
#' x <- rnorm(400)
#' y <- 0.65 * x + sqrt(1 - 0.65^2) * rnorm(400)
#' dat <- as.data.frame(cbind(replicate(3, x + rnorm(400)),
#'                            replicate(3, y + rnorm(400))))
#' blocks <- list(X = names(dat)[1:3], Y = names(dat)[4:6])
#' fit <- aw_latent_robustness(dat, blocks, "gaussian", error_cor = 0.03)
#' fit
#' fit$witness[[fit$frontier$limiting[2]]]
#' @export
aw_latent_robustness <- function(data, blocks, method, max_invalid = 1L,
                                 error_cor = 0, target = 0, direction = 1,
                                 alpha = 0.05, bounds = NULL) {
  if (missing(method) || !is.character(method) || length(method) != 1L ||
      !method %in% c("gaussian", "bounded")) {
    stop("Choose method = 'gaussian' or 'bounded'.", call. = FALSE)
  }
  if (length(blocks) != 2L) stop("Specify exactly two blocks.", call. = FALSE)
  if (!is.list(blocks) || !all(vapply(blocks, function(b) is.character(b) && length(b) > 0L && !anyNA(b), logical(1)))) {
    stop("Each block must be a character vector of item names.", call. = FALSE)
  }
  if (!is.numeric(direction) || length(direction) != 1L || !direction %in% c(-1, 1)) {
    stop("direction must be 1 or -1.", call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha < 1e-4 || alpha >= 0.5) {
    stop("alpha must be at least 0.0001 and below 0.5.", call. = FALSE)
  }
  if (!is.numeric(max_invalid) || length(max_invalid) != 1L || !is.finite(max_invalid) ||
      max_invalid < 0 || max_invalid != floor(max_invalid) ||
      max_invalid > min(lengths(blocks)) - 2L) {
    stop("max_invalid must be a whole number leaving at least two items per block.",
         call. = FALSE)
  }
  target <- aw_mr_unit(target, "target", open_right = TRUE)
  error_cor <- aw_mr_unit(error_cor, "error_cor")
  # aw_mr_design() words its scenario limit for aw_measurement_robustness();
  # give this function's own message instead.
  design <- tryCatch(aw_mr_design(data, blocks, NULL, 1, max_invalid, method, bounds), error = function(e) {
    if (grepl("Reduce max_drop", conditionMessage(e), fixed = TRUE)) {
      stop("Too many items or candidate sets for exhaustive analysis.", call. = FALSE)
    }
    stop(e)
  })
  m <- ncol(design$z)
  if (m > 24L || design$size * m^4 > 5e7) {
    stop("Too many items or candidate sets for exhaustive analysis.", call. = FALSE)
  }
  max_invalid <- as.integer(max_invalid)
  group <- rep(1:2, lengths(blocks))
  level <- alpha / choose(m, 2L)
  limits <- aw_lr_limits(design$z, group, direction, method, level)
  count <- integer(design$size)
  invalid <- witness <- vector("list", design$size)
  lower <- numeric(design$size)
  status <- character(design$size)
  j <- 0L
  for (k in 0:max_invalid) {
    sets <- if (k == 0L) list(integer()) else utils::combn(m, k, simplify = FALSE)
    for (remove in sets) {
      j <- j + 1L
      keep <- setdiff(seq_len(m), remove)
      fit <- aw_lr_cycle(limits[keep, keep, drop = FALSE], group[keep], error_cor)
      count[j] <- k
      invalid[[j]] <- colnames(limits)[remove]
      witness[j] <- list(fit$witness)
      lower[j] <- fit$lower
      status[j] <- fit$status
    }
  }
  candidates <- data.frame(id = seq_len(j), removed = count, invalid = I(invalid),
                           lower = lower, status = status)
  frontier <- do.call(rbind, lapply(0:max_invalid, function(k) {
    ok <- which(count <= k & !is.na(lower))
    i <- if (length(ok)) ok[which.min(lower[ok])] else NA_integer_
    data.frame(budget = k, candidates = sum(count <= k),
               conflicts = sum(count <= k & is.na(lower)), lower = lower[i],
               supported = lower[i] > target, limiting = i)
  }))
  settings <- list(n = nrow(data), blocks = blocks, method = method, bounds = bounds,
                   direction = direction, alpha = alpha, pair_alpha = level,
                   max_invalid = max_invalid, error_cor = error_cor, target = target)
  structure(list(frontier = frontier, candidates = candidates, witness = witness,
                 limits = limits, settings = settings), class = "aw_latent_robustness")
}

#' @export
print.aw_latent_robustness <- function(x, ...) {
  s <- x$settings
  cat("Experimental lower bound for a directed factor correlation\n")
  cat(sprintf("n = %d, %s, %.3g%% confidence, direction %+d, target > %g, |residual correlation| <= %g\n",
              s$n, s$method, 100 * (1 - s$alpha), s$direction, s$target, s$error_cor))
  print(x$frontier, row.names = FALSE, ...)
  if (anyNA(x$frontier$supported)) cat("NA means every candidate conflicts at that budget.\n")
  for (i in unique(x$frontier$limiting[!is.na(x$frontier$limiting)])) {
    items <- x$candidates$invalid[[i]]
    cat(sprintf("  #%d  excluded %s\n", i, if (length(items)) paste(items, collapse = ", ") else "none"))
  }
  invisible(x)
}
