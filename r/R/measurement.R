# The null concerns a directed true-score correlation, not a structural path.
# See research/measurement/design.md for the model, proof and validation plan.

aw_mr_envelope <- function(d, a, b, target) {
  if (target == 0) return(d * sqrt((1 - a) * (1 - b)))
  if (d <= target || a == 1 || b == 1) return(target)
  edge <- function(u, floor_v) {
    x <- target * sqrt(u)
    y <- d * sqrt(1 - u)
    v <- max(floor_v, x^2 / (x^2 + y^2))
    x * sqrt(v) + y * sqrt(1 - v)
  }
  max(target, edge(a, b), edge(b, a))
}

# A boundary denotes the first unsupported value. NA has two distinct
# meanings, encoded by the status. The internal ordering uses +/- Inf.
aw_mr_boundary <- function(lower, a, b, target) {
  if (lower <= target) return(-Inf)
  if (lower > aw_mr_envelope(1, a, b, target)) return(Inf)
  if (target == 0) return(lower / sqrt((1 - a) * (1 - b)))
  stats::uniroot(function(d) aw_mr_envelope(d, a, b, target) - lower,
                 c(target, 1), tol = 1e-12, check.conv = TRUE)$root
}

# Under a common reliability floor f, the null envelope is
# target + (d - target)_+ * (1 - f). Equality never suffices.
aw_mr_floor <- function(lower, d, target) {
  if (lower <= target) return(NA_real_)
  if (d <= target || lower >= d) return(0)
  (d - lower) / (d - target)
}

# Condition on the ratio of two independent chi-squares in the regression
# representation of Pearson's r. Integrate against the density directly.
# On the probability scale qbeta() can have near-vertical endpoint slopes
# and quadrature can reject a finite, very small tail as divergent.
aw_mr_tail <- function(x, rho, n) {
  if (rho <= -1) return(0)
  if (rho >= 1) return(1)
  g <- function(r) r / sqrt((1 - r) * (1 + r))
  gx <- g(x)
  if (rho == 0) return(stats::pt(-gx * sqrt(n - 2), n - 2))
  m <- 2 * n - 3
  gr <- g(rho)
  a <- (n - 1) / 2
  b <- (n - 2) / 2
  integrand <- function(u) {
    stats::dbeta(u, a, b) * stats::pt(sqrt(m) * (gr * sqrt(u) - gx * sqrt(1 - u)), m)
  }
  # Bound the omitted probability by 2e-18 in exact arithmetic and split
  # near the peak, even when the beta density is highly concentrated.
  segment <- function(lo, hi) {
    stats::integrate(integrand, lo, hi, abs.tol = 1e-14, rel.tol = 1e-10,
                     subdivisions = 250L)$value
  }
  center <- a / (a + b)
  segment(stats::qbeta(1e-18, a, b), center) +
    segment(center, stats::qbeta(1e-18, a, b, lower.tail = FALSE))
}

aw_mr_gaussian <- function(r, n, alpha) {
  if (abs(r) >= 1 - 1e-10) {
    stop("Nearly perfect correlation. Gaussian inference requires nonsingular scores.",
         call. = FALSE)
  }
  root <- stats::uniroot(function(rho) aw_mr_tail(r, rho, n) - alpha,
                         c(-1, 1), tol = 1e-11, check.conv = TRUE)
  # Do not certify an effect at the numerical resolution of the inversion.
  max(-1, root$root - 1e-10)
}

aw_mr_matchings <- function(n) {
  ring <- seq_len(n + n %% 2L)
  half <- length(ring) %/% 2L
  out <- vector("list", min(8L, length(ring) - 1L))
  for (i in seq_along(out)) {
    p <- cbind(ring[seq_len(half)], rev(ring)[seq_len(half)])
    out[[i]] <- p[p[, 1L] <= n & p[, 2L] <= n, , drop = FALSE]
    ring <- c(1L, ring[2L * half], ring[2L:(2L * half - 1L)])
  }
  do.call(rbind, out)
}

# Columns index matchings. Pair dependence across columns is harmless for
# the arithmetic mean of e-values. Within a column every row is used once
# at most. Work in logs so a strong signal cannot overflow the product.
aw_mr_log_e <- function(h, xy, ss) {
  w <- pmax((xy - h * ss) / (1 + h), -1)
  bets <- c(0.25, 0.5, 0.9, 1)
  values <- vapply(bets, function(f) colSums(log1p(f * w)), numeric(ncol(w)))
  peak <- max(values)
  peak + log(mean(exp(values - peak)))
}

aw_mr_bounded <- function(x, y, pairs, alpha) {
  difference <- function(z) {
    matrix(z[pairs[, 1L]] - z[pairs[, 2L]], nrow = length(z) %/% 2L)
  }
  dx <- difference(x)
  dy <- difference(y)
  xy <- dx * dy
  ss <- (dx^2 + dy^2) / 2
  f <- function(h) aw_mr_log_e(h, xy, ss) + log(alpha)
  if (f(0) <= 0) return(-1)
  max(0, stats::uniroot(f, c(0, 1), tol = 1e-11, check.conv = TRUE)$root - 1e-10)
}

aw_mr_unit <- function(x, name, open_left = FALSE, open_right = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < 0 || x > 1 || (open_left && x == 0) || (open_right && x == 1)) {
    stop(name, " is outside its allowed range.", call. = FALSE)
  }
  unname(x)
}

aw_mr_design <- function(data, blocks, links, reliability, max_drop, method, bounds) {
  if (!is.data.frame(data) || nrow(data) < 4L || anyDuplicated(names(data))) {
    stop("Supply a data frame with unique column names and at least four rows.",
         call. = FALSE)
  }
  valid_names <- function(x) {
    is.character(x) && is.null(dim(x)) && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
  }
  ids <- names(blocks)
  if (!is.list(blocks) || length(blocks) < 2L || !valid_names(ids) ||
      !all(vapply(blocks, valid_names, logical(1)))) {
    stop("blocks must name at least two non-overlapping sets of item names.", call. = FALSE)
  }
  items <- unlist(blocks, use.names = FALSE)
  if (anyDuplicated(items) || !all(items %in% names(data))) {
    stop("Item names must exist in data and occur only once across blocks.", call. = FALSE)
  }
  if (!is.numeric(max_drop) || length(max_drop) != 1L || !is.finite(max_drop) ||
      max_drop < 0 || max_drop != floor(max_drop) || max_drop > min(lengths(blocks)) - 2) {
    stop("max_drop must be a nonnegative integer leaving at least two items per block.",
         call. = FALSE)
  }
  if (!is.numeric(reliability) || !is.null(dim(reliability)) ||
      any(!is.finite(reliability)) || any(reliability <= 0 | reliability > 1)) {
    stop("Reliability floors must be in (0, 1].", call. = FALSE)
  }
  if (length(reliability) == 1L && is.null(names(reliability))) {
    reliability <- stats::setNames(rep(reliability, length(ids)), ids)
  } else if (!valid_names(names(reliability)) || !setequal(names(reliability), ids)) {
    stop("Supply one unnamed reliability floor or one named floor per block.", call. = FALSE)
  }
  if (is.null(links) && length(ids) == 2L) {
    links <- data.frame(x = ids[1L], y = ids[2L], direction = 1L)
  }
  if (!is.data.frame(links) || !nrow(links) || anyDuplicated(names(links)) ||
      !all(c("x", "y", "direction") %in% names(links)) ||
      !is.character(links$x) || !is.character(links$y) ||
      !is.numeric(links$direction) || !all(links$direction %in% c(-1, 1)) ||
      !all(links$x %in% ids & links$y %in% ids) || any(links$x == links$y) ||
      any(lengths(links[c("x", "y", "direction")]) != nrow(links))) {
    stop("links must give distinct block names in x and y and direction 1 or -1.",
         call. = FALSE)
  }
  ix <- match(links$x, ids)
  iy <- match(links$y, ids)
  if (anyDuplicated(data.frame(i = pmin(ix, iy), j = pmax(ix, iy)))) {
    stop("Specify each pair only once.", call. = FALSE)
  }
  counts <- lengths(blocks)[ix] + lengths(blocks)[iy]
  # Stop before combn() can materialize a huge set. No random subsampling.
  sizes <- vapply(counts, function(p) sum(choose(p, 0:max_drop)), numeric(1))
  if (sum(sizes) > 10000) {
    stop("More than 10000 scenarios. Reduce max_drop or the number of links.",
         call. = FALSE)
  }
  cols <- lapply(items, function(item) data[[item]])
  numeric_item <- function(z) is.numeric(z) && is.null(dim(z)) && all(is.finite(z))
  if (!all(vapply(cols, numeric_item, logical(1)))) {
    stop("Use finite numeric items on a common set of rows. No automatic imputation.",
         call. = FALSE)
  }
  z <- do.call(cbind, cols)
  colnames(z) <- items
  if (method == "bounded") {
    if (!is.numeric(bounds) || length(bounds) != 2L || !all(is.finite(bounds)) ||
        !is.finite(diff(bounds)) || bounds[1L] >= bounds[2L] ||
        any(z < bounds[1L] | z > bounds[2L])) {
      stop("bounds must be increasing finite scale endpoints covering every item.",
           call. = FALSE)
    }
    z <- (z - bounds[1L]) / diff(bounds)
  } else if (!is.null(bounds)) {
    stop("bounds are only used with method = 'bounded'.", call. = FALSE)
  }
  list(z = z, links = links[c("x", "y", "direction")], reliability = reliability[ids],
       size = as.integer(round(sum(sizes))))
}

#' Sensitivity of score correlations to item omissions and correlated errors
#'
#' Experimental. Tests a single joint claim about prespecified pairs of
#' equally weighted scores. Each directed true-score correlation must exceed
#' a target across every allowed omission and measurement-error scenario.
#'
#' @param data Data frame of independent observations with already keyed,
#'   finite numeric items. Supply the same complete rows in every block.
#' @param blocks Named list of disjoint character vectors of column names.
#'   Each block needs at least \code{max_drop + 2} items.
#' @param reliability External lower bounds on score reliability in (0, 1].
#'   Supply one unnamed number or a vector named by block. Floors must be
#'   defensible for every subset, including the shortest retained score.
#' @param error_cor Maximum absolute correlation of the two score errors,
#'   from zero to one inclusive. This is a sensitivity assumption.
#' @param method Explicitly choose \code{"gaussian"} for iid nonsingular
#'   bivariate Gaussian scores, or \code{"bounded"} for iid numeric scores
#'   on a known scale in a fixed, response-independent row order.
#' @param max_drop Largest total number of items omitted, across blocks.
#'   All budgets from zero through this integer are evaluated.
#' @param links Data frame with character columns \code{x}, \code{y} giving
#'   block names and numeric \code{direction} (1 or -1). With exactly two
#'   blocks the default is one positive association.
#' @param target Minimum directed true-score correlation in [0, 1).
#' @param alpha Family error level from 0.0001 to below 0.5.
#' @param bounds Required for bounded inference. Supply the prespecified lower
#'   and upper endpoints common to all items, such as \code{c(1, 7)}.
#' @details
#' For standardized scores assume additive errors uncorrelated with both true
#' components. The directed observed correlation is the true correlation
#' times the geometric mean reliability plus the directed error correlation
#' times the geometric mean unreliability. The function maximizes this
#' expression under the null over all allowed reliabilities. Support requires
#' a strictly higher one-sided lower confidence limit for every scenario.
#'
#' Gaussian limits invert the Pearson correlation distribution numerically.
#' Bounded limits invert a conservative test based on products of bets on
#' paired differences. It averages over up to eight fixed round-robin
#' matchings. Row order can affect power. Never select the order using
#' responses. Failure to establish a positive bounded limit returns -1.
#' Numeric ordinal scores retain their supplied coding.
#'
#' An intersection-union test covers all links and omissions for one budget.
#' Bonferroni across budgets protects the joint frontier at level 1 - alpha.
#' Individual rows are diagnostics. Do not select links, directions, target
#' or reliability assumptions after seeing results. Omitting an item may
#' change what a score means. These are marginal associations and provide
#' no test of structural paths, causal effects or item validity.
#' At most 10000 distinct link and omission scenarios are allowed.
#' @return An object of class \code{aw_measurement_robustness}. In
#'   \code{frontier}, \code{supported} refers to the requested error bound.
#'   \code{first_failure} is the boundary where support ceases, with
#'   \code{NA} when \code{status} is \code{unsupported_at_zero} or
#'   \code{through_one}. \code{weakest} indexes the smallest margin at the
#'   requested bound and \code{limiting} indexes the earliest failure.
#'   With a common reliability floor, \code{floor_above} is the strict
#'   minimum required floor at the requested error bound. Zero permits
#'   any positive floor. An unavailable threshold (\code{NA}) means
#'   that even perfect reliability would not suffice, or that the input
#'   floors differ. This diagnostic does not estimate reliability.
#'   \code{scenarios} contains directed correlations, lower limits, null
#'   maxima, margins and omitted items. \code{settings} records the design
#'   without the respondent data.
#' @examples
#' set.seed(119)
#' x <- rnorm(150)
#' y <- 0.55 * x + rnorm(150)
#' dat <- data.frame(x1 = x, x2 = x + rnorm(150), x3 = x + rnorm(150),
#'                   y1 = y, y2 = y + rnorm(150), y3 = y + rnorm(150))
#' blocks <- list(X = c("x1", "x2", "x3"), Y = c("y1", "y2", "y3"))
#' fit <- aw_measurement_robustness(dat, blocks, 0.6, 0.2, "gaussian")
#' fit
#' fit$scenarios[fit$frontier$weakest, ]
#' @export
aw_measurement_robustness <- function(data, blocks, reliability, error_cor,
                                      method, max_drop = 1L, links = NULL,
                                      target = 0, alpha = 0.05, bounds = NULL) {
  if (missing(method) || !is.character(method) || length(method) != 1L ||
      !method %in% c("gaussian", "bounded")) {
    stop("Choose method = 'gaussian' or 'bounded'.", call. = FALSE)
  }
  target <- aw_mr_unit(target, "target", open_right = TRUE)
  error_cor <- aw_mr_unit(error_cor, "error_cor")
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha < 1e-4 || alpha >= 0.5) {
    stop("alpha must be at least 0.0001 and below 0.5.", call. = FALSE)
  }
  design <- aw_mr_design(data, blocks, links, reliability, max_drop, method, bounds)
  n <- nrow(data)
  links <- design$links
  max_drop <- as.integer(max_drop)
  level <- alpha / (max_drop + 1L)
  if (method == "bounded") pairs <- aw_mr_matchings(n)

  # Reusing the entire score matrix for unaffected blocks would duplicate
  # the same pair many times. Only enumerate omissions that touch the link.
  link <- dropped <- integer(design$size)
  omitted <- vector("list", design$size)
  r <- lower <- null <- boundary <- numeric(design$size)
  j <- 0L
  for (i in seq_len(nrow(links))) {
    left <- blocks[[links$x[i]]]
    right <- blocks[[links$y[i]]]
    a <- design$reliability[[links$x[i]]]
    b <- design$reliability[[links$y[i]]]
    ceiling_r <- aw_mr_envelope(error_cor, a, b, target)
    for (k in 0:max_drop) {
      subsets <- if (k == 0L) list(character()) else {
        utils::combn(c(left, right), k, simplify = FALSE)
      }
      for (omit in subsets) {
        j <- j + 1L
        link[j] <- i
        dropped[j] <- k
        omitted[[j]] <- omit
        x <- rowMeans(design$z[, setdiff(left, omit), drop = FALSE])
        y <- rowMeans(design$z[, setdiff(right, omit), drop = FALSE]) * links$direction[i]
        if (diff(range(x)) == 0 || diff(range(y)) == 0) {
          stop("Constant score at link ", i, " with omissions [",
               paste(omit, collapse = ", "), "].", call. = FALSE)
        }
        r[j] <- stats::cor(x, y)
        if (!is.finite(r[j])) stop("Undefined score correlation at link ", i, ".", call. = FALSE)
        lower[j] <- if (method == "bounded") {
          aw_mr_bounded(x, y, pairs, level)
        } else {
          aw_mr_gaussian(r[j], n, level)
        }
        null[j] <- ceiling_r
        boundary[j] <- aw_mr_boundary(lower[j], a, b, target)
      }
    }
  }
  status <- ifelse(is.finite(boundary), "boundary",
                   ifelse(boundary < 0, "unsupported_at_zero", "through_one"))
  failure <- replace(boundary, !is.finite(boundary), NA_real_)
  scenarios <- data.frame(id = seq_len(j), link = link, x = links$x[link],
                          y = links$y[link], direction = links$direction[link],
                          dropped = dropped, omitted = I(omitted), directed_r = r,
                          lower = lower, null_max = null, margin = lower - null,
                          first_failure = failure, status = status)
  frontier <- do.call(rbind, lapply(0:max_drop, function(k) {
    rows <- which(dropped <= k)
    weak <- rows[which.min(scenarios$margin[rows])]
    limit <- rows[which.min(boundary[rows])]
    required <- if (length(unique(design$reliability)) == 1L) {
      aw_mr_floor(lower[weak], error_cor, target)
    } else NA_real_
    data.frame(budget = k, scenarios = length(rows), supported = lower[weak] > null[weak],
               margin = lower[weak] - null[weak], weakest = weak, limiting = limit,
               first_failure = failure[limit], status = status[limit], floor_above = required)
  }))
  settings <- list(n = n, method = method, blocks = blocks, links = links,
                   reliability = design$reliability, target = target, error_cor = error_cor,
                   alpha = alpha, component_alpha = level, max_drop = max_drop, bounds = bounds)
  structure(list(frontier = frontier, scenarios = scenarios, settings = settings),
            class = "aw_measurement_robustness")
}

#' @export
print.aw_measurement_robustness <- function(x, ...) {
  s <- x$settings
  cat("Experimental measurement robustness for fixed scores\n")
  cat(sprintf("n = %d, %s, joint confidence %.3g%%, target > %g, |error correlation| <= %g\n",
              s$n, s$method, 100 * (1 - s$alpha), s$target, s$error_cor))
  print(x$frontier, row.names = FALSE, ...)
  for (i in unique(c(x$frontier$weakest, x$frontier$limiting))) {
    z <- x$scenarios[i, ]
    omit <- if (z$dropped) paste(z$omitted[[1L]], collapse = ", ") else "none"
    cat(sprintf("  #%d  %s %s %s, omitted %s\n", i, z$x,
                if (z$direction == 1) "(+)" else "(-)", z$y, omit))
  }
  invisible(x)
}
