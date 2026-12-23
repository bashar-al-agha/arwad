# Panel models with few units (ADR-0018): the wild cluster bootstrap with the
# null hypothesis imposed, the cluster jackknife, and how much of an estimate
# rests on each unit. Written from MacKinnon, Nielsen and Webb (2023a, 2023b),
# Webb (2023) and Carter, Schnepel and Steigerwald (2017).
#
# Notation. X = Q R is the transformed design with the orthonormal basis Q, so
# that the coefficients are b = Ri Q'y. For cluster g, S_g = Q_g'Q_g and
# s_g = Q_g'e_g. Coefficient j is c'Q'y with c the row j of Ri. Under the null
# hypothesis b_j = h, with d = b_j - h, every quantity below is linear in d, so
# that one set of draws gives the p-value of every h, and with it the interval.

# ---- Design ----------------------------------------------------------------

# The least-squares problem behind a model of aw_panel() with the effects of the
# periods as columns: the weights of a unit pass through deviations from the
# unit's mean, but not through deviations from the periods' means. These leave
# the regressors and the response first all the same: the columns cover them,
# and large values that are the same for all units cost no digits.
aw_panel_wild_design <- function(x) {
  d <- x$data
  if (x$model != "within" || x$effect == "individual") {
    return(list(Q = x$design$Q, Ri = x$design$Ri, e = x$residuals, names = names(x$coefficients)))
  }
  X <- d$X[, names(x$coefficients), drop = FALSE]
  X[] <- aw_panel_dev(X, d$t)
  y <- drop(aw_panel_dev(cbind(d$y), d$t))
  n <- max(d$t)
  D <- matrix(0, nrow(X), n - 1L, dimnames = list(NULL, paste0("period ", seq_len(n)[-1L])))
  D[cbind(seq_along(d$t), d$t - 1L)[d$t > 1L, , drop = FALSE]] <- 1
  f <- if (x$effect == "twoways") aw_panel_core(y, cbind(X, D), d$u, d$t, "individual", "within") else
    aw_panel_core(y, cbind("(Intercept)" = 1, X, D), d$u, d$t, "individual", "pooling")
  names <- names(f$b)[f$keep]
  if (!all(colnames(X) %in% names)) stop("the regressors and the period effects are too close to collinear.", call. = FALSE)
  list(Q = f$Q, Ri = f$Ri, e = f$e, names = names)
}

# Clusters coded 1 to G in the order of their first row, with their labels.
aw_panel_wild_clusters <- function(x, cluster) {
  d <- x$data
  if (is.null(cluster)) {
    g <- if (x$model == "between") seq_along(d$units) else d$u
    return(list(g = g, labels = d$units, name = d$index[1L], size = tabulate(d$u)))
  }
  if (is.data.frame(cluster) || is.list(cluster) || !length(cluster) %in% c(length(d$y), length(d$y) + d$omitted)) {
    stop("cluster must have one value for each row of the data (", length(d$y) + d$omitted, ").", call. = FALSE)
  }
  if (length(cluster) != length(d$y)) cluster <- cluster[d$at]
  if (anyNA(cluster)) stop("cluster has missing values.", call. = FALSE)
  v <- as.character(cluster)
  if (x$model != "pooling" && x$effect != "time" && any(v != v[match(d$u, d$u)])) {
    stop("a unit's rows must all be in one cluster: the model has effects of the units.", call. = FALSE)
  }
  labels <- unique(v)
  g <- match(v, labels)
  size <- tabulate(g)
  if (x$model == "between") g <- g[match(seq_along(d$units), d$u)]
  list(g = g, labels = labels, name = "cluster", size = size)
}

# ---- Weights ---------------------------------------------------------------

# The clusters' weights, one row per draw: Rademacher's two or Webb's six
# points. When there are no more than B patterns, all of them count: those with
# the first sign positive, because changing every sign gives the same absolute t
# value, and without the sample itself (every weight 1), which the p-value adds.
aw_panel_wild_points <- function(weights) {
  if (weights == "webb") c(-1, 1, -1, 1, -1, 1) * sqrt(c(1.5, 1.5, 1, 1, 0.5, 0.5)) else c(-1, 1)
}

aw_panel_wild_patterns <- function(G, points) {
  k <- length(points)
  code <- seq_len(as.integer(round(k^G))) - 1L
  W <- matrix(0, length(code), G)
  for (g in seq_len(G)) {
    W[, g] <- points[code %% k + 1L]
    code <- code %/% k
  }
  W[W[, 1L] > 0 & rowSums(W != 1) > 0, , drop = FALSE]
}

# ---- One coefficient -------------------------------------------------------

# The clusters' scores under the null hypothesis, A0 + d A1. With type "WCR-S"
# they are those of the jackknife: residuals of cluster g from the restricted
# fit without g. Where the fit without g leaves a direction open, such as a dummy
# variable of g alone, any solution serves: no score of the coefficient depends
# on it, because the restricted model's directions are orthogonal to c.
# `unit` is the root of the sum of squared scores of the coefficient, its
# clustered standard error without the correction for few clusters.
aw_panel_wild_scores <- function(S, s, c, type) {
  G <- nrow(s)
  K <- ncol(s)
  v <- c / sum(c^2)
  A0 <- s
  A1 <- t(vapply(S, function(Sg) drop(Sg %*% v), numeric(K)))
  dim(A1) <- c(G, K)
  if (type == "WCR-S" && K > 1L) {
    M <- matrix(0, K + 1L, K + 1L)
    M[K + 1L, seq_len(K)] <- M[seq_len(K), K + 1L] <- c / sqrt(sum(c^2))
    basis <- NULL
    for (g in seq_len(G)) {
      M[seq_len(K), seq_len(K)] <- diag(K) - S[[g]]
      z <- tryCatch(solve(M, rbind(cbind(A0[g, ], A1[g, ]), 0), tol = 1e-10)[seq_len(K), ], error = function(e) NULL)
      if (is.null(z)) {
        if (is.null(basis)) basis <- qr.Q(qr(cbind(c)), complete = TRUE)[, -1L, drop = FALSE]
        ei <- eigen(diag(K - 1L) - crossprod(basis, S[[g]] %*% basis), symmetric = TRUE)
        ok <- ei$values > 1e-9
        V <- basis %*% ei$vectors[, ok, drop = FALSE]
        z <- V %*% (crossprod(V, cbind(A0[g, ], A1[g, ])) / ei$values[ok])
      }
      A0[g, ] <- A0[g, ] + drop(S[[g]] %*% z[, 1L])
      A1[g, ] <- A1[g, ] + drop(S[[g]] %*% z[, 2L])
    }
  }
  Sc <- vapply(S, function(Sg) drop(Sg %*% c), numeric(K))
  dim(Sc) <- c(K, G)
  list(A0 = A0, A1 = A1, a0 = drop(A0 %*% c), a1 = drop(A1 %*% c), Sc = Sc, unit = sqrt(sum(drop(s %*% c)^2)))
}

# With d in this unit, the sample's t value is d, the numerator of a draw's is
# n0 + d n1, and the square of its denominator D0 + 2 d D1 + d^2 D2 (all up to
# the correction for few clusters, which is the same for the sample).
aw_panel_wild_draws <- function(W, q) {
  G <- ncol(W)
  scores <- function(A, a) {
    if (G <= 2L * ncol(A)) W %*% (diag(a, G) - A %*% q$Sc) else W * rep(a, each = nrow(W)) - (W %*% A) %*% q$Sc
  }
  r0 <- scores(q$A0 / q$unit, q$a0 / q$unit)
  r1 <- scores(q$A1, q$a1)
  cbind(n0 = drop(W %*% (q$a0 / q$unit)), n1 = drop(W %*% q$a1), D0 = rowSums(r0^2), D1 = rowSums(r0 * r1), D2 = rowSums(r1^2))
}

# Each draw's absolute t value for the hypothesis b_j = estimate - d, relative to
# the sample's. Values that differ from it only by rounding are equal to it. A
# hypothesis equal to the estimate has the t value 0, and no draw is smaller.
aw_panel_wild_ratio <- function(q, d) {
  out <- if (abs(d) <= 1) abs(q[, 1L] + d * q[, 2L]) / (abs(d) * sqrt(pmax(0, q[, 3L] + 2 * d * q[, 4L] + d^2 * q[, 5L]))) else
    abs((q[, 1L] / d + q[, 2L]) / d) / sqrt(pmax(0, (q[, 3L] / d + 2 * q[, 4L]) / d + q[, 5L]))
  out[is.nan(out)] <- Inf
  out[abs(out - 1) <= 1e-9] <- 1
  out
}

# The p-value: the sample itself counts as one of the draws, so none is 0.
aw_panel_wild_p <- function(q, d) (1 + sum(aw_panel_wild_ratio(q, d) >= 1)) / (nrow(q) + 1)

# The draws for several hypotheses with the same weights: q[[j]] holds the
# columns of aw_panel_wild_draws() for Q[[j]], in which the clusters cols[[j]] of
# all G take part. In blocks, so that many clusters do not fill the memory; the
# random numbers go row by row, so that the blocks make no difference.
aw_panel_wild_run <- function(Q, G, B, weights, cols = rep(list(seq_len(G)), length(Q))) {
  points <- aw_panel_wild_points(weights)
  if (length(points)^G <= B) {
    W <- aw_panel_wild_patterns(G, points)
    q <- lapply(seq_along(Q), function(j) aw_panel_wild_draws(W[, cols[[j]], drop = FALSE], Q[[j]]))
    return(list(q = q, B = nrow(W), all = as.integer(round(length(points)^G))))
  }
  q <- rep(list(matrix(0, B, 5L)), length(Q))
  size <- max(1L, 1000000L %/% G)
  for (from in seq(1L, B, by = size)) {
    i <- from:min(B, from + size - 1L)
    W <- matrix(points[sample.int(length(points), length(i) * G, replace = TRUE)], length(i), G, byrow = TRUE)
    for (j in seq_along(Q)) q[[j]][i, ] <- aw_panel_wild_draws(W[, cols[[j]], drop = FALSE], Q[[j]])
  }
  list(q = q, B = B, all = 0L)
}

# The model without each cluster: the estimates (NA when a direction that only
# this cluster identifies is needed), and the cluster's share in what
# identifies each coefficient. C has one column per coefficient.
aw_panel_wild_jackknife <- function(S, s, C, est) {
  G <- nrow(s)
  without <- share <- matrix(NA_real_, G, ncol(C))
  for (i in seq_len(G)) {
    share[i, ] <- colSums(C * (S[[i]] %*% C)) / colSums(C^2)
    ei <- eigen(S[[i]], symmetric = TRUE)
    left <- 1 - ei$values
    ok <- left > 1e-9
    P <- crossprod(ei$vectors, C)
    without[i, ] <- est - colSums(P[ok, , drop = FALSE] * drop(crossprod(ei$vectors[, ok, drop = FALSE], s[i, ])) / left[ok])
    lost <- colSums(P[!ok, , drop = FALSE]^2) > 1e-14 * colSums(C^2)
    without[i, lost] <- NA_real_
  }
  list(without = without, share = share)
}

# The crossproducts and the scores of the clusters g in the orthonormal basis.
aw_panel_wild_sums <- function(f, g) {
  s <- rowsum(f$Q * f$e, g, reorder = TRUE)
  dimnames(s) <- NULL
  list(s = s, S = lapply(split(seq_along(g), g), function(i) crossprod(f$Q[i, , drop = FALSE])))
}

# The largest ratio that each draw reaches for any hypothesis at least k away
# from the estimate on one side. The numerator n0 / d + n1 is linear in 1 / d, so
# it is largest at one end; the denominator has one minimum.
aw_panel_wild_beyond <- function(q, k, side) {
  low <- pmax(k, -side * q[, 4L] / q[, 5L])
  low[is.nan(low)] <- k
  out <- pmax(abs(q[, 2L]), abs(q[, 1L] / k + side * q[, 2L])) / sqrt(pmax(0, q[, 3L] + 2 * side * low * q[, 4L] + low^2 * q[, 5L]))
  out[is.nan(out)] <- Inf
  out
}

# The outermost d on one side of the estimate that the test does not reject, by
# steps and bisection; the test rejects when the p-value is at most alpha. Inf
# when it rejects nothing on that side.
aw_panel_wild_limit <- function(q, alpha, side) {
  steps <- c(seq(0.25, 20, by = 0.25), 20 * 2^(1:12))
  n <- length(steps)
  accept <- function(larger) (1 + larger) / (nrow(q) + 1) > alpha + 1e-12
  larger <- function(k, q) aw_panel_wild_ratio(q, side * k) >= 1
  inside <- function(k) accept(sum(larger(k, q)))
  if (inside(steps[n])) return(side * Inf)
  # Beyond step `far` too few draws can be as large as the sample, whatever the
  # hypothesis. Between the steps before it, the outermost one inside counts.
  near <- 0L
  far <- n
  while (far - near > 1L) {
    i <- (near + far) %/% 2L
    if (accept(sum(aw_panel_wild_beyond(q, steps[i], side) >= 1 - 2e-9))) near <- i else far <- i
  }
  last <- far - 1L
  while (last > 0L && !inside(steps[last])) last <- last - 1L
  bisect <- function(lo, hi, inside) {
    for (i in 1:60) {
      mid <- (lo + hi) / 2
      if (mid <= lo || mid >= hi) break
      if (inside(mid)) lo <- mid else hi <- mid
    }
    c(lo, hi)
  }
  # Only the draws that differ between the two steps matter there. If others
  # changed twice in between, all of them decide.
  ends <- c(if (last) steps[last] else 0, steps[last + 1L])
  a <- larger(ends[1L], q)
  b <- larger(ends[2L], q)
  some <- q[a != b, , drop = FALSE]
  both <- sum(a & b)
  out <- bisect(ends[1L], ends[2L], function(k) accept(both + sum(larger(k, some))))
  if (!inside(out[1L]) || inside(out[2L])) out <- bisect(ends[1L], ends[2L], inside)
  side * out[1L]
}

# ---- aw_panel_wild() -------------------------------------------------------

#' Panel models with few units: the wild cluster bootstrap and the jackknife
#'
#' Clustered standard errors need many units. With 5 to 20 hospitals, firms or
#' countries they are too small: in simulated panels, the usual test at the 5%
#' level found an effect that was not there in 7% to 10% of the cases, the
#' bootstrap of this function in 4% to 6%. For each regressor of a model of
#' [aw_panel()] it gives the p-value and the confidence interval of the wild
#' cluster bootstrap, and what MacKinnon, Nielsen and Webb (2023a) ask studies
#' with clustered data to report: the jackknife standard error, the number of
#' units that count, and how the estimate changes without each unit.
#'
#' **The bootstrap.** Every draw keeps the regressors and gives each unit's
#' residuals a random weight, the same for all its rows, so that errors related
#' within a unit stay related. The residuals are those of the model in which the
#' hypothesis holds. `type = "WCR-S"`, the default, takes them from the fit
#' without the unit itself; the authors of the method recommend it when only one
#' is reported (MacKinnon, Nielsen and Webb, 2023b). `"WCR-C"` is the classic
#' version (Cameron, Gelbach and Miller, 2008). The confidence interval holds
#' every value that the test does not reject (p-value above `1 - level`); with
#' very few clusters it can be infinite. The sample counts as one of the draws,
#' so no p-value is 0.
#'
#' **The weights.** `"auto"` uses Webb's (2023) six points with fewer than 12
#' clusters and signs (`"rademacher"`) otherwise. When there are no more than `B`
#' patterns of weights, all of them are used, and the result does not depend on
#' random numbers. Otherwise the draws come from [sample.int()], so [set.seed()]
#' before the call reproduces the result.
#'
#' **Units that count.** When a regressor varies in a few units only, such as a
#' reform in two of twelve countries, the estimate rests on these, however many
#' units there are. `effective` is the effective number of clusters of Carter,
#' Schnepel and Steigerwald (2017) for errors that are not related beyond the
#' model's effects. Below 4 the printed result warns: with a reform in one or two
#' units, the usual test found an effect that was not there in 15% to 44% of the
#' simulated panels, and the bootstrap missed nearly all that were. No method
#' repairs this; more units with the reform do. The
#' [design record](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0018-few-units.md)
#' has the simulations.
#'
#' For a random-effects model the variance components count as known. Two-way
#' fixed effects enter with the periods' effects as dummy variables, which gives
#' the same estimates. The correction for few clusters counts these effects too,
#' so that `se.clustered` can be larger there than in [aw_panel_vcov()].
#'
#' @param x A model of [aw_panel()] with `effect = "individual"`, or a
#'   fixed-effects model with `"twoways"` or `"time"`.
#' @param terms The names of the coefficients; by default all regressors that
#'   differ between units, without the intercept and without year dummies.
#' @param null The value of the hypothesis tested.
#' @param cluster By default the units. For larger clusters, such as the states
#'   of the firms, a vector with one value for each row of the data.
#' @param B The number of draws.
#' @param type `"WCR-S"` or `"WCR-C"`.
#' @param weights `"auto"`, `"rademacher"` or `"webb"`.
#' @param level The confidence level of the interval.
#' @return An object of class `aw_panel_wild`, a list with `coefficients` (one
#'   row per coefficient: `estimate`, `lower`, `upper` and `p.value` of the
#'   bootstrap; standard error and p-value of the usual clustered covariance
#'   and of the jackknife, both with the t distribution and one degree of
#'   freedom less than there are clusters; `effective`), `without` (the
#'   estimates without each cluster, one row per cluster), `leverage` (the share
#'   of each cluster in what identifies each coefficient), and the settings.
#' @references
#' Cameron, A. C., Gelbach, J. B., & Miller, D. L. (2008). Bootstrap-based
#' improvements for inference with clustered errors. *Review of Economics and
#' Statistics*, 90(3), 414-427.
#'
#' Carter, A. V., Schnepel, K. T., & Steigerwald, D. G. (2017). Asymptotic
#' behavior of a t-test robust to cluster heterogeneity. *Review of Economics
#' and Statistics*, 99(4), 698-709.
#'
#' MacKinnon, J. G., Nielsen, M. O., & Webb, M. D. (2023a). Cluster-robust
#' inference: A guide to empirical practice. *Journal of Econometrics*, 232(2),
#' 272-299.
#'
#' MacKinnon, J. G., Nielsen, M. O., & Webb, M. D. (2023b). Fast and reliable
#' jackknife and bootstrap methods for cluster-robust inference. *Journal of
#' Applied Econometrics*, 38(5), 671-694.
#'
#' Webb, M. D. (2023). Reworking wild bootstrap-based inference for clustered
#' errors. *Canadian Journal of Economics*, 56(3), 839-858.
#' @seealso [aw_panel_vcov()] and [aw_boot_panel()] for many units.
#' @export
#' @examples
#' set.seed(1)
#' d <- expand.grid(year = 1:8, hospital = 1:10)
#' d$nurses <- rnorm(80) + rnorm(10)[d$hospital]
#' d$waiting <- -0.5 * d$nurses + rnorm(10)[d$hospital] + rnorm(80)
#' fe <- aw_panel(waiting ~ nurses + factor(year), d, index = c("hospital", "year"))
#' set.seed(2)
#' aw_panel_wild(fe)
aw_panel_wild <- function(x, terms = NULL, null = 0, cluster = NULL, B = 9999L, type = c("WCR-S", "WCR-C"),
                          weights = c("auto", "rademacher", "webb"), level = 0.95) {
  if (!inherits(x, "aw_panel")) stop("x must be a model of aw_panel().", call. = FALSE)
  if (x$effect == "time" && x$model %in% c("random", "between")) {
    stop("the bootstrap weights units, so it needs effect = \"individual\", with factor(", x$data$index[2L],
         ") in the formula for period effects.", call. = FALSE)
  }
  type <- match.arg(type)
  weights <- match.arg(weights)
  B <- aw_panel_count(B, 99L, "B")
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) stop("level must be a number between 0 and 1.", call. = FALSE)
  if (!is.numeric(null) || length(null) != 1L || !is.finite(null)) stop("null must be a number.", call. = FALSE)
  known <- names(x$coefficients)
  if (is.null(terms)) {
    terms <- setdiff(known, "(Intercept)")
    if (x$model != "between") terms <- terms[aw_panel_differs(x$data$X[, terms, drop = FALSE], x$data$t)]
    if (!length(terms)) stop("no regressor differs between the units of a period: name the coefficients in terms.", call. = FALSE)
  }
  if (!is.character(terms) || anyNA(terms) || !length(terms) || !all(terms %in% known)) {
    stop("terms must name coefficients of the model: ", paste(known, collapse = ", "), ".", call. = FALSE)
  }
  terms <- unique(terms)
  cl <- aw_panel_wild_clusters(x, cluster)
  g <- cl$g
  G <- max(g)
  if (G < 3L) stop("the bootstrap needs at least three clusters.", call. = FALSE)
  if (weights == "auto") weights <- if (G < 12L) "webb" else "rademacher"
  f <- aw_panel_wild_design(x)
  K <- ncol(f$Q)
  z <- aw_panel_wild_sums(f, g)
  C <- t(f$Ri[match(terms, f$names), , drop = FALSE])
  est <- unname(x$coefficients[terms])
  jack <- lapply(aw_panel_wild_jackknife(z$S, z$s, C, est), `dimnames<-`, list(cl$labels, terms))
  # The usual covariance (CV1), with the periods' effects among the coefficients
  # that its correction counts, however the formula brings them in.
  N <- nrow(f$Q)
  se <- unname(sqrt(G / (G - 1) * (N - 1) / (N - K) * colSums((z$s %*% C)^2)))
  aw_panel_errors(x)
  flat <- se^2 <= 1e-20 * sum(f$e^2) * colSums(C^2)
  if (any(flat)) stop("the clustered standard error of ", paste(terms[flat], collapse = ", "), " is 0, so there is nothing to test.", call. = FALSE)
  se3 <- sqrt((G - 1) / G * colSums((jack$without - rep(est, each = G))^2))
  Q <- lapply(seq_along(terms), function(j) aw_panel_wild_scores(z$S, z$s, C[, j], type))
  run <- aw_panel_wild_run(Q, G, B, weights)
  tab <- data.frame(estimate = est, lower = NA_real_, upper = NA_real_, p.value = NA_real_, se.clustered = se,
                    p.clustered = 2 * stats::pt(-abs(est - null) / se, G - 1), se.jackknife = unname(se3),
                    p.jackknife = unname(2 * stats::pt(-abs(est - null) / se3, G - 1)), effective = unname(1 / colSums(jack$share^2)), row.names = terms)
  for (j in seq_along(terms)) {
    unit <- Q[[j]]$unit
    tab$p.value[j] <- aw_panel_wild_p(run$q[[j]], (est[j] - null) / unit)
    # A hypothesis below the estimate has d > 0.
    tab$lower[j] <- est[j] - unit * aw_panel_wild_limit(run$q[[j]], 1 - level, 1)
    tab$upper[j] <- est[j] - unit * aw_panel_wild_limit(run$q[[j]], 1 - level, -1)
  }
  structure(list(coefficients = tab, without = jack$without, leverage = jack$share, null = null, level = level, type = type, weights = weights,
                 B = run$B, all = run$all, clusters = G, cluster = cl$name, size = cl$size,
                 title = aw_panel_title(x), formula = x$formula), class = "aw_panel_wild")
}

#' @export
print.aw_panel_wild <- function(x, digits = 4, ...) {
  tab <- x$coefficients
  cat(x$title, "\n", paste(deparse(x$formula, width.cutoff = 200L), collapse = " "), "\n", sep = "")
  cat(x$clusters, " clusters (", x$cluster, ") of ", if (min(x$size) < max(x$size)) paste(min(x$size), "to "), max(x$size), " rows\n\n", sep = "")
  cat("Wild cluster bootstrap, ", x$type, ", ", if (x$weights == "webb") "Webb's weights" else "random signs", ", ",
      if (x$all) paste0("all ", format(x$all, big.mark = ","), " patterns") else paste0(format(x$B, big.mark = ","), " draws"),
      "\nHypothesis: the coefficient is ", format(x$null), "\n\n", sep = "")
  lim <- paste0(format(100 * c(1 - x$level, 1 + x$level) / 2, trim = TRUE), "%")
  main <- cbind(tab$estimate, tab$lower, tab$upper)
  dimnames(main) <- list(rownames(tab), c("Estimate", lim))
  main <- format(as.data.frame(main, check.names = FALSE), digits = digits)
  main[["p"]] <- format.pval(tab$p.value, digits = 3, eps = 1e-4)
  print(main)
  range <- apply(x$without, 2L, function(v) if (anyNA(v)) "no estimate" else paste(format(range(v), digits = digits, trim = TRUE), collapse = " to "))
  cat("\n")
  print(data.frame("p clustered" = format.pval(tab$p.clustered, digits = 3, eps = 1e-4), "p jackknife" = ifelse(is.na(tab$p.jackknife), "", format.pval(tab$p.jackknife, digits = 3, eps = 1e-4)),
                   "clusters that count" = format(round(tab$effective, 1), nsmall = 1), "without one cluster" = range, row.names = rownames(tab), check.names = FALSE))
  for (j in seq_len(nrow(tab))) {
    lost <- which(is.na(x$without[, j]))
    top <- which.max(x$leverage[, j])
    if (length(lost)) {
      cat("\n", rownames(tab)[j], " has no estimate without ", paste(rownames(x$without)[lost], collapse = " or "),
          ", so no test of it is reliable: the clustered one finds effects that are not there, the bootstrap misses those that are.\n", sep = "")
    } else if (tab$effective[j] < 4) {
      cat("\nThe estimate for ", rownames(tab)[j], " rests on few clusters (", rownames(x$without)[top], " alone has ", round(100 * x$leverage[top, j]),
          "% of the information): the clustered test finds too many effects, the bootstrap may miss one.\n", sep = "")
    }
  }
  invisible(x)
}
