# Does a conclusion from a panel hold in every defensible model (ADR-0019)? The
# same weights of the units serve the wild cluster bootstrap of all models, so
# that the search for the best-looking one can be allowed for.

# ---- Models ----------------------------------------------------------------

# The rows of prepared data that `keep` selects, with units and periods counted
# anew, and the columns of the design in `cols`.
aw_panel_subset <- function(d, keep = rep(TRUE, length(d$y)), cols = rep(TRUE, ncol(d$X))) {
  uk <- sort(unique(d$u[keep]))
  tk <- sort(unique(d$t[keep]))
  d$y <- d$y[keep]
  d$X <- d$X[keep, cols, drop = FALSE]
  d$part <- d$part[cols]
  d$u <- match(d$u[keep], uk)
  d$t <- match(d$t[keep], tk)
  d$units <- d$units[uk]
  d$times <- d$times[tk]
  d$rows <- d$rows[keep]
  d$at <- d$at[keep]
  d
}

# The models: x and `also`, each with every subset of the optional terms left
# out. A model that occurs twice counts once.
aw_panel_versions <- function(models, term, optional) {
  out <- list()
  for (i in seq_along(models)) {
    m <- models[[i]]
    d <- m$data
    own <- intersect(optional, d$part)
    for (k in seq_len(2^length(own)) - 1L) {
      gone <- own[bitwAnd(k, 2L^(seq_along(own) - 1L)) > 0L]
      v <- if (length(gone)) aw_panel_fit(aw_panel_subset(d, cols = !d$part %in% gone), m$effect, m$model, m$formula) else m
      label <- paste0(names(models)[i], if (length(gone)) paste0(" without ", paste(gone, collapse = ", ")))
      if (!term %in% names(v$coefficients)) stop(term, " has no estimate in the model \"", label, "\".", call. = FALSE)
      same <- vapply(out, function(o) {
        identical(o$model, v$model) && identical(o$effect, v$effect) && identical(names(o$coefficients), names(v$coefficients)) &&
          identical(o$data$rows, v$data$rows) && identical(o$data$y, v$data$y) && identical(o$data$X, v$data$X)
      }, NA)
      if (!any(same)) {
        v$without <- paste(gone, collapse = ", ")
        v$kind <- names(models)[i]
        out[[label]] <- v
      }
    }
  }
  out
}

aw_panel_kind <- function(x) {
  c(within = switch(x$effect, individual = "fixed effects", time = "time effects", "two-way fixed effects"), random = "random effects",
    between = "between units", pooling = "pooled")[[x$model]]
}

# ---- Choice of the model ---------------------------------------------------

# For the sample (first) and each draw, how many of them have a t value at least
# as large. `ratio` is relative to the sample's. Neighbours in the sorted order
# that differ only by rounding are equal.
aw_panel_counts <- function(ratio) {
  v <- c(1, ratio)
  o <- order(v, decreasing = TRUE)
  v <- v[o]
  last <- which(c(v[-1L] < v[-length(v)] * (1 - 1e-10), TRUE))
  out <- integer(length(v))
  out[o] <- rep(last, diff(c(0L, last)))
  out
}

# p-values adjusted for the choice among models. P has one column per model and
# one row per draw, the sample first: the number of draws whose t value is at
# least as large, which is the p-value the draw would have had. Step-down with
# the smallest number among the remaining models (Westfall and Young, 1993;
# Romano and Wolf, 2005).
aw_panel_stepdown <- function(P) {
  p <- P[1L, ]
  o <- order(p)
  out <- numeric(length(p))
  least <- rep(Inf, nrow(P))
  for (i in rev(seq_along(o))) {
    least <- pmin(least, P[, o[i]])
    out[i] <- mean(least <= p[o[i]])
  }
  out <- cummax(out)
  out[o] <- out
  out
}

# ---- Clusters that carry the sign ------------------------------------------

# Leaves out one cluster after the other, always the one without which the
# estimate comes closest to the hypothesis, until the difference changes its
# sign or half of the clusters are gone. S and s are the clusters' crossproducts
# and scores in the orthonormal basis, gap is estimate - null; `check` estimates
# the model without the clusters found.
aw_panel_turn <- function(S, s, c, gap, check) {
  G <- nrow(s)
  K <- ncol(s)
  most <- G %/% 2L
  A <- diag(K)
  r <- numeric(K)
  left <- seq_len(G)
  side <- sign(gap)
  # The solution of A z = b; directions that left the data with a cluster, such
  # as its own dummy variable, stay 0.
  solution <- function(A, b) tryCatch(solve(A, b, tol = 1e-10), error = function(e) {
    ei <- eigen(A, symmetric = TRUE)
    ok <- ei$values > 1e-9
    V <- ei$vectors[, ok, drop = FALSE]
    drop(V %*% (crossprod(V, b) / ei$values[ok]))
  })
  while (G - length(left) < most) {
    # The first-order effect of each cluster finds the 50 candidates, their
    # exact effect the one to leave out. It is NA when the coefficient needs a
    # direction that is gone.
    now <- solution(A, r)
    h <- solution(A, c)
    first <- vapply(left, function(g) -sum(h * (s[g, ] - S[[g]] %*% now)), 0)
    try <- left[order(side * first)[seq_len(min(50L, length(left)))]]
    value <- vapply(try, function(g) {
      B <- A - S[[g]]
      z <- solution(B, c)
      if (sum((B %*% z - c)^2) > 1e-14 * sum(c^2)) NA_real_ else gap + sum(z * (r - s[g, ]))
    }, 0)
    if (all(is.na(value))) break
    g <- try[which.min(side * value)]
    A <- A - S[[g]]
    r <- r - s[g, ]
    left <- setdiff(left, g)
    if (min(side * value, na.rm = TRUE) <= 0) {
      gone <- setdiff(seq_len(G), left)
      b <- check(gone)
      if (!is.na(b) && side * b <= 0) return(list(clusters = gone, gap = b))
    }
  }
  list(clusters = NULL, gap = NA_real_, tried = G - length(left))
}

# ---- aw_panel_robustness() -------------------------------------------------

#' Does a panel conclusion hold in every defensible model?
#'
#' A study reports one model, but others could be defended too: with or without
#' a control variable, with or without year effects, with fixed or random
#' effects. This function takes the coefficient the conclusion is about and
#' answers what reviewers ask. Does the result hold in all of these models?
#' Could it come from trying several models and reporting the best? Does it
#' depend on one unit or one year?
#'
#' **Which models.** `optional` names terms of the formula that reasonable
#' researchers might leave out; every combination is estimated, on the same
#' rows. `also` adds other models, such as random effects or another formula; the
#' optional terms are left out of these as well. Choose them for substantive
#' reasons, before looking at the results. A control variable that the study
#' needs is not optional, and neither is an interaction with the regressor,
#' without which its coefficient means something else. A variable that the
#' regressor itself influences belongs in none of the models.
#'
#' **The interval.** Each model has the confidence interval of [aw_panel_wild()],
#' which also holds with few units. `interval` goes from the smallest lower to
#' the largest upper limit. If any one of the models is right, it contains the
#' true value at least as often as `level` says, without knowing which model
#' that is. The conclusion holds when this interval does not contain `null`.
#'
#' **The choice of the model.** The more models are tried, the more likely one
#' of them looks convincing by chance. `p.adjusted` allows for that: it is the
#' p-value of a model that was chosen after seeing all of them. All models get
#' the same random weights of the units in each draw, so that the relation
#' between their results is kept (the step-down method of Westfall and Young,
#' 1993, and Romano and Wolf, 2005, with the smallest p-value of each draw). For
#' a model fixed in advance, `p.value` is the right one.
#'
#' **Units and periods.** `units` and `periods` have the estimates of the main
#' model without each unit and without each period. `turn` leaves out one unit
#' after the other, always the one that supports the result most, until the
#' estimate changes its sign or half of the units are gone. It finds a small set
#' of units that carries the result, not always the smallest one.
#'
#' @param x The main model, from [aw_panel()].
#' @param term The name of the coefficient that the conclusion is about.
#' @param optional Terms of the formula that may be left out, as written there,
#'   for example `c("patients", "factor(year)")`.
#' @param also A model of [aw_panel()] or a list of them, with the same units and
#'   the same response. Names become labels of the results.
#' @param null The value the coefficient is compared with.
#' @param cluster By default the units. For groups of units, such as the states
#'   of the firms, a vector with one value for each row of the main model's data.
#' @param B The number of draws, by default 9,999, and 100 for each model when
#'   there are more than 100. With fewer draws than that, the adjusted p-values
#'   can be too large: each model has a most extreme draw of its own.
#' @param level The confidence level of the intervals.
#' @return An object of class `aw_panel_robustness`, a list with `models` (one
#'   row per model, the main one first: `estimate`, `lower`, `upper`, `p.value`,
#'   `p.adjusted`, the range `without.min` to `without.max` of the estimates
#'   without one cluster, the number of `clusters`, how many of them count
#'   (`effective`), and `nobs`), `choices` (what each model contains),
#'   `interval`, `holds`, `units`, `periods`, `turn` (the `clusters` left out and
#'   the `estimate` without them, or `tried`, the number left out in vain) and
#'   the settings. `plot()` draws all models in the order of their estimates,
#'   with their intervals and, below, what each model contains: a specification
#'   curve (Simonsohn, Simmons and Nelson, 2020), in black and grey for print. The
#'   main model is the black point.
#' @references
#' Romano, J. P., & Wolf, M. (2005). Exact and approximate stepdown methods for
#' multiple hypothesis testing. *Journal of the American Statistical
#' Association*, 100(469), 94-108.
#'
#' Simonsohn, U., Simmons, J. P., & Nelson, L. D. (2020). Specification curve
#' analysis. *Nature Human Behaviour*, 4(11), 1208-1214.
#'
#' Westfall, P. H., & Young, S. S. (1993). *Resampling-based multiple testing:
#' Examples and methods for p-value adjustment*. Wiley.
#' @seealso [aw_panel_wild()] for one model.
#' @export
#' @examples
#' set.seed(1)
#' d <- expand.grid(year = 1:8, hospital = 1:15)
#' d$beds <- rnorm(120) + rnorm(15)[d$hospital]
#' d$nurses <- rnorm(120) + 0.5 * d$beds + rnorm(15)[d$hospital]
#' d$waiting <- -0.5 * d$nurses + 0.2 * d$beds + rnorm(15)[d$hospital] + rnorm(120)
#' index <- c("hospital", "year")
#' fe <- aw_panel(waiting ~ nurses + beds + factor(year), d, index = index)
#' re <- aw_panel(waiting ~ nurses + beds + factor(year), d, model = "random", index = index)
#' set.seed(2)
#' r <- aw_panel_robustness(fe, "nurses", optional = c("beds", "factor(year)"), also = re)
#' r
#' plot(r)
aw_panel_robustness <- function(x, term, optional = NULL, also = NULL, null = 0, cluster = NULL, B = NULL, level = 0.95) {
  if (!inherits(x, "aw_panel")) stop("x must be a model of aw_panel().", call. = FALSE)
  slopes <- setdiff(names(x$coefficients), "(Intercept)")
  if (!is.character(term) || length(term) != 1L || !term %in% slopes) {
    stop("term must name one coefficient of the model: ", paste(slopes, collapse = ", "), ".", call. = FALSE)
  }
  if (inherits(also, "aw_panel")) also <- list(also)
  if (length(also) && !(is.list(also) && all(vapply(also, inherits, NA, "aw_panel")))) stop("also must be a model of aw_panel() or a list of them.", call. = FALSE)
  if (!is.null(B)) B <- aw_panel_count(B, 99L, "B")
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) stop("level must be a number between 0 and 1.", call. = FALSE)
  if (!is.numeric(null) || length(null) != 1L || !is.finite(null)) stop("null must be a number.", call. = FALSE)
  models <- c(list(x), also)
  for (m in models) {
    if (m$effect == "time" && m$model %in% c("random", "between")) {
      stop("the bootstrap weights units, so every model needs effects of the units, with factor(", x$data$index[2L],
           ") in the formula for period effects.", call. = FALSE)
    }
    if (!identical(m$data$index[1L], x$data$index[1L]) || !identical(deparse(m$formula[[2L]]), deparse(x$formula[[2L]]))) {
      stop("all models must have the same units and the same response as the main one.", call. = FALSE)
    }
  }
  own <- x$data$part[match(term, colnames(x$data$X))]
  terms <- setdiff(unique(unlist(lapply(models, function(m) m$data$part))), c("(Intercept)", own))
  if (!is.null(optional) && (!is.character(optional) || anyNA(optional) || !all(optional %in% terms))) {
    stop("optional must name terms of the formula other than ", own, ": ", paste(terms, collapse = ", "), ".", call. = FALSE)
  }
  optional <- unique(optional)
  many <- sum(vapply(models, function(m) 2^length(intersect(optional, m$data$part)), 0))
  if (many > 256) stop("these are ", many, " models, more than 256: name fewer optional terms.", call. = FALSE)
  # Labels: the kind of model, with the formula when two are of one kind.
  kinds <- vapply(models, aw_panel_kind, "")
  labels <- ifelse(duplicated(kinds), paste0(kinds, ", ", vapply(models, function(m) paste(deparse(m$formula, width.cutoff = 200L), collapse = " "), "")), kinds)
  if (!is.null(names(also))) labels[-1L] <- ifelse(names(also) == "", labels[-1L], names(also))
  names(models) <- make.unique(labels, " ")
  versions <- aw_panel_versions(models, term, optional)
  n <- length(versions)
  if (is.null(B)) B <- max(9999L, 100L * n)
  # The cluster of each unit, the same in all models.
  k <- aw_panel_wild_clusters(x, cluster)
  if (!is.null(cluster) && x$model != "between" && any(k$g != k$g[match(x$data$u, x$data$u)])) {
    stop("a unit's rows must all be in one cluster.", call. = FALSE)
  }
  of <- stats::setNames(k$labels[if (x$model == "between") k$g else k$g[match(seq_along(x$data$units), x$data$u)]], x$data$units)
  extra <- setdiff(unlist(lapply(versions, function(v) v$data$units)), names(of))
  if (length(extra)) {
    if (!is.null(cluster)) stop("unit ", extra[1L], " is not in the main model, so its cluster is not known.", call. = FALSE)
    of <- c(of, stats::setNames(extra, extra))
  }
  labels <- unique(of)
  G <- length(labels)
  weights <- if (G < 12L) "webb" else "rademacher"
  tab <- data.frame(estimate = numeric(n), lower = NA_real_, upper = NA_real_, p.value = NA_real_, p.adjusted = NA_real_, without.min = NA_real_,
                    without.max = NA_real_, clusters = 0L, effective = NA_real_, nobs = 0L, row.names = names(versions))
  Q <- cols <- vector("list", n)
  for (j in seq_len(n)) {
    v <- versions[[j]]
    at <- match(of[v$data$units], labels)
    cols[[j]] <- sort(unique(at))
    if (length(cols[[j]]) < 3L) stop("the bootstrap needs at least three clusters.", call. = FALSE)
    g <- match(if (v$model == "between") at else at[v$data$u], cols[[j]])
    f <- aw_panel_wild_design(v)
    z <- aw_panel_wild_sums(f, g)
    C <- t(f$Ri[match(term, f$names), , drop = FALSE])
    est <- v$coefficients[[term]]
    jack <- aw_panel_wild_jackknife(z$S, z$s, C, est)
    aw_panel_errors(v)
    if (sum((z$s %*% C)^2) <= 1e-20 * sum(f$e^2) * sum(C^2)) stop("the clustered standard error of ", term, " is 0 in the model \"", names(versions)[j], "\".", call. = FALSE)
    Q[[j]] <- aw_panel_wild_scores(z$S, z$s, C[, 1L], "WCR-S")
    tab$estimate[j] <- est
    tab$without.min[j] <- min(jack$without)
    tab$without.max[j] <- max(jack$without)
    tab$clusters[j] <- length(cols[[j]])
    tab$effective[j] <- 1 / sum(jack$share^2)
    tab$nobs[j] <- v$nobs
    if (j == 1L) {
      units <- stats::setNames(jack$without[, 1L], labels[cols[[1L]]])
      main <- list(z = z, c = C[, 1L], at = at)
    }
  }
  run <- aw_panel_wild_run(Q, G, B, weights, cols)
  larger <- matrix(0L, run$B + 1L, n)
  for (j in seq_len(n)) {
    q <- run$q[[j]]
    unit <- Q[[j]]$unit
    tab$lower[j] <- tab$estimate[j] - unit * aw_panel_wild_limit(q, 1 - level, 1)
    tab$upper[j] <- tab$estimate[j] - unit * aw_panel_wild_limit(q, 1 - level, -1)
    ratio <- aw_panel_wild_ratio(q, (tab$estimate[j] - null) / unit)
    larger[, j] <- aw_panel_counts(ratio)
  }
  tab$p.value <- larger[1L, ] / nrow(larger)
  tab$p.adjusted <- aw_panel_stepdown(larger)
  # What each model contains: the kind of model and the terms that not all have.
  kinds <- vapply(versions, function(v) v$kind, "")
  parts <- setdiff(terms, setdiff(terms, unlist(lapply(versions, function(v) setdiff(terms, v$data$part)))))
  choices <- cbind(if (length(unique(kinds)) > 1L) vapply(unique(kinds), function(k) kinds == k, logical(n)),
                   if (length(parts)) vapply(parts, function(k) vapply(versions, function(v) k %in% v$data$part, NA), logical(n)))
  if (!is.null(choices)) rownames(choices) <- names(versions)
  d <- x$data
  refit <- function(keep) {
    v <- tryCatch(aw_panel_fit(aw_panel_subset(d, keep), x$effect, x$model, x$formula), error = function(e) NULL)
    if (is.null(v) || !term %in% names(v$coefficients)) NA_real_ else v$coefficients[[term]]
  }
  periods <- stats::setNames(vapply(seq_along(d$times), function(i) refit(d$t != i), 0), d$times)
  gap <- tab$estimate[1L] - null
  at <- match(main$at, cols[[1L]])
  turn <- if (gap == 0) list(clusters = NULL, gap = NA_real_, tried = 0L) else
    aw_panel_turn(main$z$S, main$z$s, main$c, gap, function(gone) refit(!at[d$u] %in% gone) - null)
  if (length(turn$clusters)) turn <- list(clusters = labels[cols[[1L]]][turn$clusters], estimate = turn$gap + null) else turn <- list(clusters = NULL, tried = turn$tried)
  interval <- c(lower = min(tab$lower), upper = max(tab$upper))
  structure(list(models = tab, choices = choices, interval = interval, holds = unname(interval[1L] > null || interval[2L] < null), units = units, periods = periods, turn = turn,
                 term = term, null = null, level = level, B = run$B, all = run$all, weights = weights, clusters = G, cluster = k$name,
                 without = vapply(versions, function(v) v$without, "", USE.NAMES = FALSE), formula = x$formula, title = aw_panel_title(x)),
            class = "aw_panel_robustness")
}

#' @export
print.aw_panel_robustness <- function(x, digits = 3, ...) {
  m <- x$models
  n <- nrow(m)
  # The same number of decimals everywhere, and p-values without exponents.
  size <- max(abs(m$estimate))
  num <- function(v) formatC(v, format = "f", digits = if (size > 0) max(0, digits - 1 - floor(log10(size))) else digits)
  to <- function(a, b) paste(num(a), "to", num(b))
  pv <- function(p) ifelse(p < 1e-4, "<0.0001", vapply(signif(p, 2), format, "", scientific = FALSE))
  null <- format(x$null)
  one <- if (x$cluster == "cluster") "cluster" else x$cluster
  cat("Does the conclusion about ", x$term, " hold?\n", paste(deparse(x$formula, width.cutoff = 200L), collapse = " "), "\n", x$title, "; ",
      x$clusters, " clusters (", x$cluster, ")\n\n", sep = "")
  # Many models: the main one and those with the largest p-values.
  show <- if (n > 16L) c(1L, utils::head(setdiff(order(-m$p.value), 1L), 9L)) else seq_len(n)
  label <- rownames(m)[show]
  if (n <= 16L) label <- ifelse(x$without == "", label, paste0("  without ", x$without))
  label[1L] <- paste(label[1L], "(main model)")
  tab <- cbind(num(m$estimate[show]), to(m$lower[show], m$upper[show]), pv(m$p.value[show]), pv(m$p.adjusted[show]))
  dimnames(tab) <- list(formatC(label, width = -max(nchar(label))), c("Estimate", paste0(100 * x$level, "% interval"), "p", "p adjusted"))
  old <- options(width = max(120L, getOption("width")))
  on.exit(options(old))
  print(tab, quote = FALSE, right = TRUE)
  if (n > 16L) cat("The main model and the 9 others with the largest p-values; all ", n, " are in $models.\n", sep = "")
  side <- sign(m$estimate - x$null)
  inside <- m$lower <= x$null & m$upper >= x$null
  agree <- !inside & side == side[1L]
  opposite <- side == -side[1L] & side != 0
  line <- function(a, ...) cat(formatC(a, width = -26), ..., "\n", sep = "")
  range <- function(v) if (anyNA(v)) paste("no estimate without", paste(names(v)[is.na(v)], collapse = " or ")) else to(min(v), max(v))
  every <- if (n == 1L) "the main model" else if (n == 2L) "both models" else paste("all", n, "models")
  cat("\n")
  if (n > 1L) {
    line("Direction", if (all(side == side[1L])) paste("the same in", every) else paste(sum(opposite), "of", n, "models have the opposite one"))
    line(paste("Intervals with", null), if (any(inside)) paste(sum(inside), "of", n) else "none")
    line("If one model is right", "the ", 100 * x$level, "% interval is ", to(x$interval[1L], x$interval[2L]))
    line("If the best was picked", "p = ", pv(min(m$p.adjusted)), " instead of ", pv(min(m$p.value)))
    if (agree[1L] && !all(agree) && !is.null(x$choices)) {
      # The choice whose models agree with the main one most unevenly.
      with <- colSums(x$choices)
      yes <- colSums(agree & x$choices)
      no <- sum(agree) - yes
      k <- which.max(abs(yes / with - no / (n - with)))
      line("The choice that matters", names(with)[k], ": ", yes[k], " of ", with[k], " models with it agree, ", no[k], " of ", n - with[k], " without")
    }
  }
  line(paste("Without one", one), range(x$units))
  line("Without one period", range(x$periods))
  k <- length(x$turn$clusters)
  if (k) {
    line("The sign turns without", k, " of ", m$clusters[1L], ": ", paste(utils::head(x$turn$clusters, 8L), collapse = ", "), if (k > 8L) ", ... (see $turn)")
  } else if (x$turn$tried) {
    line("The sign stays without", "the ", x$turn$tried, " of ", m$clusters[1L], " that support it most")
  }
  if (!x$all && n > 0.01 * (x$B + 1)) line("More draws are better", "at least B = ", 100 * n, " for ", n, " models; p adjusted can be too large")
  cat("\n")
  if (inside[1L]) {
    cat("The main model's interval contains ", null, ": it leaves the direction open.\n", sep = "")
  } else if (x$holds) {
    cat("The conclusion holds in ", every, ".\n", sep = "")
  } else {
    against <- sum(!inside & opposite)
    if (all(side == side[1L])) {
      cat("The direction is the same in ", every, ", but the evidence is not strong in all of them: ", sum(inside), " of ", n, " intervals contain ", null, ".\n", sep = "")
    } else cat("The conclusion depends on the model: ", if (any(inside)) paste0(sum(inside), " of ", n, " intervals contain ", null), if (any(inside) && against) ", and ",
        if (against) paste0(against, " of ", n, " speak for the opposite"), ".\n", sep = "")
  }
  invisible(x)
}

#' @export
plot.aw_panel_robustness <- function(x, xlab = "Models, in the order of their estimates", ylab = paste("Coefficient of", x$term), cex = 1.2, ...) {
  m <- x$models
  n <- nrow(m)
  o <- order(m$estimate)
  main <- o == 1L
  has <- x$choices
  k <- if (is.null(has)) 0L else ncol(has)
  old <- graphics::par(no.readonly = TRUE)
  on.exit({
    graphics::layout(1)
    graphics::par(old)
  })
  if (k) graphics::layout(matrix(1:2), heights = c(3, 0.9 + 0.32 * k))
  # Room for the longest name on the left.
  graphics::par(cex = 1, font.axis = 2, font.lab = 2)
  left <- max(4.6, if (k) 1 + max(graphics::strwidth(colnames(has), "inches", cex = cex, font = 2)) / graphics::par("csi"))
  limits <- unlist(m[c("lower", "upper")])
  limits <- range(limits[is.finite(limits)], m$estimate, x$null)
  graphics::par(mar = c(if (k) 0.6 else 3.6, left, 0.8, 0.8), mgp = c(3.2, 0.7, 0))
  graphics::plot(NA, xlim = c(0.5, n + 0.5), ylim = limits, xaxt = "n", xlab = "", ylab = "", las = 1, cex.axis = cex, ...)
  graphics::title(ylab = ylab, cex.lab = cex, line = min(3.4, left - 1.2))
  graphics::abline(h = x$null, lty = 2, lwd = 1.5)
  at <- seq_len(n)
  shade <- ifelse(main, "black", "grey45")
  graphics::segments(at, pmax(m$lower[o], limits[1L] - diff(limits)), at, pmin(m$upper[o], limits[2L] + diff(limits)), col = shade, lwd = ifelse(main, 3, 2))
  graphics::points(at, m$estimate[o], pch = ifelse(main, 19, 21), bg = "white", col = shade, cex = cex * ifelse(main, 1.5, 1.1), lwd = 2)
  if (k) {
    graphics::par(mar = c(2.8, left, 0.4, 0.8))
    graphics::plot(NA, xlim = c(0.5, n + 0.5), ylim = c(k + 0.5, 0.5), xaxt = "n", yaxt = "n", xlab = "", ylab = "")
    graphics::axis(2, at = seq_len(k), labels = colnames(has), las = 1, tick = FALSE, cex.axis = cex, line = -0.6)
    for (j in seq_len(k)) {
      yes <- has[o, j]
      graphics::points(at, rep(j, n), pch = ifelse(yes, 15, 0), col = ifelse(yes, shade, "grey80"), cex = cex)
    }
  }
  graphics::title(xlab = xlab, cex.lab = cex, line = 1.4)
  invisible(x)
}
