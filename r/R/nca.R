# Necessary condition analysis (NCA; Dul, 2016) on PLS-SEM construct scores,
# as seminrExtras::assess_nca() 1.0.4 computes it, rebuilt from its help
# page and outputs (ADR-0014); its source was not read.

# The CE-FDH ceiling: with x sorted, the step function of the running
# maximum of y, one value per distinct x (its largest).
aw_nca_step <- function(xs, ys) {
  cm <- cummax(ys)
  ux <- unique(xs)
  last <- c(which(diff(xs) != 0), length(xs))
  list(ux = ux, cu = cm[last])
}

aw_nca_d_ce <- function(x, y, o) {
  s <- aw_nca_step(x[o], y[o])
  area <- sum((max(y) - s$cu[-length(s$cu)]) * diff(s$ux))
  area / ((max(x) - min(x)) * (max(y) - min(y)))
}

# The CR-FDH ceiling: OLS of the CE-FDH peers (each case that raises the
# running maximum of y, in increasing x), NULL with fewer than two.
aw_nca_line <- function(x, y, o) {
  xs <- x[o]
  ys <- y[o]
  # One point per distinct x, its largest y; a peer where that maximum
  # rises above all to its left.
  ux <- unique(xs)
  my <- vapply(ux, function(v) max(ys[xs == v]), 1)
  pk <- c(TRUE, my[-1L] > cummax(my)[-length(my)])
  if (sum(pk) < 2L) return(NULL)
  cf <- stats::coef(stats::lm(y ~ x, data = data.frame(x = ux[pk], y = my[pk])))
  if (anyNA(cf)) return(NULL)
  unname(cf)
}

# The area above the line a + b t and below max(y) within the scope, over
# the scope: full height left of where the line meets min(y), then the
# integral of max(y) - (a + b t) up to where it meets max(y).
aw_nca_d_cr <- function(x, y, o) {
  cf <- aw_nca_line(x, y, o)
  if (is.null(cf) || cf[2] <= 0) return(0)
  a <- cf[1]
  b <- cf[2]
  xmin <- min(x)
  xmax <- max(x)
  ymin <- min(y)
  ymax <- max(y)
  lo <- min(max(xmin, (ymin - a) / b), xmax)
  hi <- max(min(xmax, (ymax - a) / b), lo)
  F <- function(t) ymax * t - (a * t + b * t^2 / 2)
  area <- (ymax - ymin) * (lo - xmin) + (F(hi) - F(lo))
  area / ((xmax - xmin) * (ymax - ymin))
}

# Bottleneck table: for each level of y from 0 to 100 percent of its range
# (steps + 1 levels), the level of x the ceiling requires, in percent of the
# range of x, rounded to one decimal; NA where x is not necessary (the
# ceiling line lies below the scope).
aw_nca_bottleneck <- function(x, y, o, ceiling, steps) {
  pct <- seq(0, 100, length.out = steps + 1L)
  xmin <- min(x)
  xmax <- max(x)
  ymin <- min(y)
  ymax <- max(y)
  yl <- ymin + pct / 100 * (ymax - ymin)
  if (ceiling == "ce_fdh") {
    s <- aw_nca_step(x[o], y[o])
    req <- vapply(yl, function(v) s$ux[which(s$cu >= v)[1L]], 1)
  } else {
    cf <- aw_nca_line(x, y, o)
    # A single peer (the case with the largest y has the smallest x): the
    # CE-FDH requirements.
    if (is.null(cf) || cf[2] <= 0) return(aw_nca_bottleneck(x, y, o, "ce_fdh", steps))
    req <- (yl - cf[1]) / cf[2]
  }
  xp <- (req - xmin) / (xmax - xmin) * 100
  # NA where x is not necessary (below the scope) or the level cannot be
  # reached within it (above), judged before rounding.
  out <- !is.na(xp) & (xp < 0 | xp > 100)
  xp <- round(xp, 1)
  xp[out] <- NA
  list(pct = pct, x = xp)
}

aw_nca_impl <- function(model, target, predictors, ceilings, test.rep, steps, seed) {
  sm <- model$smMatrix
  if (is.null(predictors)) predictors <- unname(sm[sm[, "target"] == target, "source"])
  S <- model$construct_scores
  y <- S[, target]
  set.seed(seed)
  d <- matrix(NA_real_, length(predictors), length(ceilings), dimnames = list(predictors, ceilings))
  p <- if (test.rep > 0) d else NULL
  bn <- list()
  for (k in seq_along(ceilings)) {
    bn[[ceilings[k]]] <- data.frame(seq(0, 100, length.out = steps + 1L))
    names(bn[[ceilings[k]]]) <- target
  }
  # Ceilings outer, predictors inner: the order of the permutation draws.
  for (k in seq_along(ceilings)) {
    fd <- if (ceilings[k] == "ce_fdh") aw_nca_d_ce else aw_nca_d_cr
    for (i in seq_along(predictors)) {
      x <- S[, predictors[i]]
      o <- order(x)
      d[i, k] <- fd(x, y, o)
      if (test.rep > 0) {
        dp <- vapply(seq_len(test.rep), function(r) fd(x, sample(y), o), 1)
        p[i, k] <- mean(dp >= d[i, k])
      }
      bn[[ceilings[k]]][[predictors[i]]] <- aw_nca_bottleneck(x, y, o, ceilings[k], steps)$x
    }
  }
  attr(d, "comment") <- "NCA Effect Sizes (d >= 0.1 indicates a necessary condition)"
  class(d) <- c("table_output", "matrix", "array")
  if (!is.null(p)) {
    attr(p, "comment") <- "NCA Significance (permutation test p-values)"
    class(p) <- c("table_output", "matrix", "array")
  }
  nec <- predictors[vapply(seq_along(predictors), function(i) {
    ok <- unclass(d)[i, ] >= 0.1
    if (!is.null(p)) ok <- ok & unclass(p)[i, ] < 0.05
    any(ok)
  }, NA)]
  out <- list(nca_raw = NULL, effect_sizes = d, significance = p, bottleneck = bn, necessary_predictors = nec,
              pls_model = model, target = target, predictors = predictors, ceilings = ceilings)
  class(out) <- c("nca_analysis", "list")
  out
}

#' Necessary condition analysis (NCA) on PLS-SEM construct scores
#'
#' Runs NCA (Dul, 2016) for the predictors of `target`, as
#' `seminrExtras::assess_nca()` 1.0.4 does, with the same arguments,
#' defaults and result (class `nca_analysis`), bit for bit except the last
#' bits of the CR-FDH effect sizes (equal within 1e-13; ADR-0014).
#'
#' Following `seminrExtras`: the CE-FDH ceiling is the step function of the
#' running maximum of the target's scores over the predictor's; its effect
#' size is the empty area above it over the scope (the rectangle of the
#' observed ranges). The CR-FDH ceiling is the OLS line through the CE-FDH
#' peers (the largest y at each distinct x, where it rises above all to its
#' left). `set.seed(seed)`, then, for each ceiling and within it each
#' predictor, `test.rep` permutations of the target's scores; the p-value is
#' the share of permuted effect sizes at least the observed one. A predictor
#' is necessary with d >= 0.1 and p < 0.05 for a ceiling. The bottleneck
#' tables give, for each level of the target from 0 to 100 percent of its
#' range, the level of the predictor the ceiling requires, in percent of its
#' range, rounded to one decimal; `NA` where it is below or above the
#' scope. Load `seminrExtras` for its `print()`, `summary()` and `plot()`
#' methods.
#'
#' @param seminr_model A model estimated by [seminr::estimate_pls()].
#' @param target The outcome construct.
#' @param predictors The predictor constructs; `NULL` takes the direct
#'   predictors of `target`.
#' @param ceilings Ceiling techniques: `"ce_fdh"` and/or `"cr_fdh"`.
#' @param test.rep Permutations of the significance test; 0 skips it.
#' @param steps Steps of the bottleneck tables.
#' @param seed The seed given to [set.seed()] before the permutations.
#' @param ... Unused, as in `seminrExtras`.
#' @return An object of class `nca_analysis`.
#' @references Dul, J. (2016). Necessary condition analysis (NCA): Logic and
#'   methodology of "necessary but not sufficient" causality. *Organizational
#'   Research Methods*, 19(1), 10-52.
#' @export
aw_assess_nca <- function(seminr_model, target, predictors = NULL, ceilings = c("ce_fdh", "cr_fdh"), test.rep = 1000,
                          steps = 10, seed = 123, ...) {
  if (!inherits(seminr_model, "seminr_model") || is.null(seminr_model$construct_scores)) {
    stop("aw_assess_nca() needs a model estimated by seminr::estimate_pls().", call. = FALSE)
  }
  aw_nca_impl(seminr_model, target, predictors, ceilings, test.rep, steps, seed)
}
