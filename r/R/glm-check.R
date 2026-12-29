# Is the result of a generalised linear model an estimate at all? (spec/methods/glm, laws GLM-1,
# GLM-3 and GLM-9)

# The compiled kernel behind aw_glm_check(): does a finite estimate exist?
#
# X is the design. side says where the outcome of a case lies in its range: 1 at the upper end
# (every trial a yes), -1 at the lower end (every trial a no, a count of zero), 0 inside.
#
# No finite estimate exists exactly if there is a direction d with side[i] * x_i'd >= 0 for every
# case at an end, x_i'd = 0 for every case inside, and at least one x_i'd that is not 0: the
# likelihood never falls along d (Albert & Anderson, 1984). Otherwise there are multipliers m
# with X'm = 0 that have the sign of side[i] for every case at an end (Stiemke, 1915). Exactly one
# of the two exists, and each can be checked without knowing how it was found.
#
# The search: among all sums of v_i side_i x_i with v_i >= 1, take the one of smallest norm. If it
# is zero, the v_i are the multipliers. If not, it is itself a direction d. It is found as least
# squares with non-negative unknowns (Lawson & Hanson, 1974), in orthonormal coordinates, so that
# the units of the predictors do not matter. The cases that d tells perfectly are then set aside
# and the search goes on among the others, until all cases that can be told are found.
#
# The result: 1 the verdict (1 finite estimates exist, 2 they do not, 3 the numbers do not allow a
# proof), 2 the rank, 3 the number of cases told perfectly, 4 the steps; then p numbers, the
# direction d (NA for a predictor that is a combination of those before it); then n numbers: with
# verdict 1 the multipliers m, with verdict 2 how far each case is told, side[i] * x_i'd, which
# is 0 for the cases that are not.
aw_exists_kernel <- function(X, side) {
  n <- nrow(X)
  p <- ncol(X)
  tiny <- 1e-9
  out <- numeric(4L + p + n)
  # Orthonormal coordinates: the kept columns of X are Q %*% R.
  Q <- matrix(0, n, p)
  R <- matrix(0, p, p)
  kept <- integer(p)
  r <- 0L
  for (j in seq_len(p)) {
    a <- r + 1L
    full <- 0
    for (i in seq_len(n)) {
      Q[i, a] <- X[i, j]
      full <- full + X[i, j] * X[i, j]
    }
    full <- sqrt(full)
    for (k in seq_len(p)) R[k, a] <- 0
    for (pass in 1:2) {
      for (k in seq_len(r)) {
        s <- 0
        for (i in seq_len(n)) s <- s + Q[i, k] * Q[i, a]
        for (i in seq_len(n)) Q[i, a] <- Q[i, a] - s * Q[i, k]
        R[k, a] <- R[k, a] + s
      }
    }
    s <- 0
    for (i in seq_len(n)) s <- s + Q[i, a] * Q[i, a]
    s <- sqrt(s)
    if (s > 1e-11 * full) {
      for (i in seq_len(n)) Q[i, a] <- Q[i, a] / s
      R[a, a] <- s
      kept[a] <- j
      r <- a
    }
  }
  # A direction has to be orthogonal to the cases inside their range. Up to r of them, `base`,
  # span all of them: row l of `base` is the sum of L[l, k] * E[, k].
  E <- matrix(0, p, p)
  L <- matrix(0, p, p)
  base <- integer(p)
  m <- 0L
  z <- numeric(p)
  for (i in seq_len(n)) {
    if (side[i] == 0 && m < r) {
      full <- 0
      for (h in seq_len(r)) {
        z[h] <- Q[i, h]
        full <- full + z[h] * z[h]
      }
      a <- m + 1L
      for (k in seq_len(p)) L[a, k] <- 0
      for (pass in 1:2) {
        for (k in seq_len(m)) {
          s <- 0
          for (h in seq_len(r)) s <- s + z[h] * E[h, k]
          for (h in seq_len(r)) z[h] <- z[h] - s * E[h, k]
          L[a, k] <- L[a, k] + s
        }
      }
      s <- 0
      for (h in seq_len(r)) s <- s + z[h] * z[h]
      if (s > tiny * tiny * full) {
        s <- sqrt(s)
        for (h in seq_len(r)) E[h, a] <- z[h] / s
        L[a, a] <- s
        base[a] <- i
        m <- a
      }
    }
  }
  # The cases at an end, as rows Z with the sign of their side, without what the cases inside
  # span; `open` is 1 for those that a direction could still tell.
  Z <- matrix(0, n, p)
  size <- numeric(n)
  open <- numeric(n)
  told <- numeric(n)
  u <- numeric(n)
  for (i in seq_len(n)) {
    if (side[i] != 0) {
      full <- 0
      for (h in seq_len(r)) {
        z[h] <- side[i] * Q[i, h]
        full <- full + z[h] * z[h]
      }
      for (pass in 1:2) {
        for (k in seq_len(m)) {
          s <- 0
          for (h in seq_len(r)) s <- s + z[h] * E[h, k]
          for (h in seq_len(r)) z[h] <- z[h] - s * E[h, k]
        }
      }
      s <- 0
      for (h in seq_len(r)) s <- s + z[h] * z[h]
      if (s > tiny * tiny * full) {
        for (h in seq_len(r)) Z[i, h] <- z[h]
        size[i] <- sqrt(s)
        open[i] <- 1
      }
    }
  }
  dir <- numeric(p)      # the direction found so far
  b <- numeric(p)
  rest <- numeric(p)
  B <- matrix(0, p, p)   # an orthonormal basis of the rows in use
  S <- matrix(0, p, p)   # their coordinates in it
  who <- integer(p)      # the rows in use: u[who[k]] > 0
  g <- numeric(p)
  steps <- 0L
  limit <- 200L + 20L * p
  verdict <- 0
  while (verdict == 0) {
    # b is minus the sum of the open rows; `rest` what is left of it after the rows in use.
    total <- 0
    for (h in seq_len(r)) b[h] <- 0
    for (i in seq_len(n)) {
      u[i] <- 0
      if (open[i] == 1) {
        total <- total + size[i]
        for (h in seq_len(r)) b[h] <- b[h] - Z[i, h]
      }
    }
    if (total == 0) break
    for (h in seq_len(r)) rest[h] <- b[h]
    k <- 0L
    done <- FALSE
    while (!done) {
      steps <- steps + 1L
      weight <- total
      for (a in seq_len(k)) weight <- weight + u[who[a]] * size[who[a]]
      s <- 0
      for (h in seq_len(r)) s <- s + rest[h] * rest[h]
      left <- sqrt(s)
      if (left <= 1e-12 * weight) break
      # The open row that lies most in the direction of the rest.
      best <- tiny
      new <- 0L
      for (i in seq_len(n)) {
        if (open[i] == 1) {
          s <- 0
          for (h in seq_len(r)) s <- s + Z[i, h] * rest[h]
          s <- s / (size[i] * left)
          if (s > best) {
            best <- s
            new <- i
          }
        }
      }
      if (new == 0L) break
      if (k == r || steps > limit) {
        verdict <- 3
        break
      }
      k <- k + 1L
      who[k] <- new
      u[new] <- 0
      # Least squares on the rows in use; a row whose multiplier would become negative leaves.
      again <- TRUE
      while (again) {
        steps <- steps + 1L
        for (a in seq_len(k)) {
          for (h in seq_len(r)) z[h] <- Z[who[a], h]
          for (l in seq_len(p)) S[l, a] <- 0
          for (pass in 1:2) {
            for (l in seq_len(a - 1L)) {
              s <- 0
              for (h in seq_len(r)) s <- s + z[h] * B[h, l]
              for (h in seq_len(r)) z[h] <- z[h] - s * B[h, l]
              S[l, a] <- S[l, a] + s
            }
          }
          s <- 0
          for (h in seq_len(r)) s <- s + z[h] * z[h]
          s <- sqrt(s)
          S[a, a] <- s
          for (h in seq_len(r)) B[h, a] <- if (s > 0) z[h] / s else 0
        }
        for (h in seq_len(r)) rest[h] <- b[h]
        for (a in seq_len(k)) g[a] <- 0
        for (pass in 1:2) {
          for (a in seq_len(k)) {
            s <- 0
            for (h in seq_len(r)) s <- s + rest[h] * B[h, a]
            for (h in seq_len(r)) rest[h] <- rest[h] - s * B[h, a]
            g[a] <- g[a] + s
          }
        }
        again <- FALSE
        share <- 1
        for (q in seq_len(k)) {
          a <- k + 1L - q
          s <- g[a]
          if (a < k) for (l in (a + 1L):k) s <- s - S[a, l] * g[l]
          g[a] <- if (S[a, a] > 0) s / S[a, a] else 0
          if (g[a] <= 0) {
            again <- TRUE
            s <- u[who[a]] / (u[who[a]] - g[a])
            if (u[who[a]] <= 0) s <- 0
            if (s < share) share <- s
          }
        }
        if (again) {
          l <- 0L
          for (a in seq_len(k)) {
            s <- u[who[a]] + share * (g[a] - u[who[a]])
            if (g[a] <= 0 && s <= 1e-12 * u[who[a]]) {
              u[who[a]] <- 0
            } else {
              l <- l + 1L
              u[who[a]] <- s
              who[l] <- who[a]
            }
          }
          k <- l
          if (steps > limit) {
            verdict <- 3
            again <- FALSE
          }
        } else {
          for (a in seq_len(k)) u[who[a]] <- g[a]
        }
      }
      if (verdict != 0) done <- TRUE
    }
    if (verdict != 0) break
    weight <- total
    for (a in seq_len(k)) weight <- weight + u[who[a]] * size[who[a]]
    s <- 0
    for (h in seq_len(r)) s <- s + rest[h] * rest[h]
    left <- sqrt(s)
    if (left <= 1e-12 * weight) break
    # -rest is a direction. Add as much of it to those found before as keeps their cases told.
    share <- 1 / left
    for (i in seq_len(n)) {
      if (told[i] == 1) {
        s <- 0
        full <- 0
        for (h in seq_len(r)) {
          s <- s - Z[i, h] * rest[h]
          full <- full + Z[i, h] * dir[h]
        }
        if (s < 0 && share * -s > 0.5 * full) share <- 0.5 * full / -s
      }
    }
    found <- 0L
    for (i in seq_len(n)) {
      if (open[i] == 1) {
        s <- 0
        for (h in seq_len(r)) s <- s - Z[i, h] * rest[h]
        s <- s / (size[i] * left)
        if (s < -tiny * 10) verdict <- 3
        if (s > tiny * 10) {
          open[i] <- 0
          told[i] <- 1
          found <- found + 1L
        }
      }
    }
    for (h in seq_len(r)) dir[h] <- dir[h] - share * rest[h]
    if (found == 0L) verdict <- 3
  }
  count <- 0
  for (i in seq_len(n)) count <- count + told[i]
  if (verdict == 0) verdict <- if (count > 0) 2 else 1
  out[1L] <- verdict
  out[2L] <- r
  out[3L] <- count
  out[4L] <- steps
  # The direction in the units of the predictors.
  for (j in seq_len(p)) out[4L + j] <- NA_real_
  for (q in seq_len(r)) {
    a <- r + 1L - q
    s <- dir[a]
    if (a < r) for (l in (a + 1L):r) s <- s - R[a, l] * z[l]
    z[a] <- s / R[a, a]
    out[4L + kept[a]] <- z[a]
  }
  if (verdict == 1) {
    # The multipliers. Those of the cases in `base` balance all the others.
    for (h in seq_len(r)) b[h] <- 0
    for (i in seq_len(n)) {
      if (side[i] != 0) {
        s <- side[i] * (1 + u[i])
        out[4L + p + i] <- s
        for (h in seq_len(r)) b[h] <- b[h] + s * Q[i, h]
      }
    }
    for (q in seq_len(m)) {
      a <- m + 1L - q
      s <- 0
      for (h in seq_len(r)) s <- s - b[h] * E[h, a]
      if (a < m) for (l in (a + 1L):m) s <- s - L[l, a] * g[l]
      g[a] <- s / L[a, a]
      out[4L + p + base[a]] <- g[a]
    }
  } else {
    for (i in seq_len(n)) {
      if (told[i] == 1) {
        s <- 0
        for (h in seq_len(r)) s <- s + Z[i, h] * dir[h]
        out[4L + p + i] <- s
      }
    }
  }
  out
}

aw_exists_unit <- function() {
  if (is.null(aw_state$exists)) aw_state$exists <- aw_compile(aw_exists_kernel, name = "aw_exists")
  aw_state$exists
}

# Do finite estimates exist for these data? The answer of the kernel counts only if its proof
# holds, which is checked here with nothing but the data and the proof.
aw_exists <- function(X, side) {
  p <- ncol(X)
  o <- aw_exists_unit()(X, side)
  d <- o[4L + seq_len(p)]
  a <- list(finite = c(TRUE, FALSE, NA)[o[1L]], redundant = is.na(d), direction = d, cases = o[-seq_len(4L + p)])
  keep <- X[, !a$redundant, drop = FALSE]
  d <- d[!a$redundant]
  holds <- if (isTRUE(a$finite)) {
    # The multipliers balance the design. After the smallest change that makes the balance
    # exact, each still has the sign of its side.
    all(side * stats::.lm.fit(keep, a$cases, tol = 1e-11)$residuals > 0 | side == 0)
  } else if (isFALSE(a$finite)) {
    # The direction leaves the predictions of all cases as they are, but for those it tells.
    e <- side * drop(keep %*% d)
    size <- sum(apply(abs(keep), 2L, max) * abs(d))
    told <- a$cases != 0
    any(told) && all(e[told] > 1e-9 * size) && all(abs(drop(keep %*% d)[!told]) <= 1e-9 * size)
  } else {
    FALSE
  }
  if (!isTRUE(holds)) a$finite <- NA
  a
}

# Where the coefficients of data without finite estimates go: 0 for a coefficient that the cases
# that are not told determine, so that it has a finite estimate; Inf or -Inf for one that grows
# or falls without end; NaN for one that can do both, and NA for a redundant predictor or where
# no proof is possible. Coefficient j can grow exactly if a further case that has only predictor
# j, with the outcome at the upper end, could be told together with the others.
aw_exists_where <- function(X, side, a) {
  keep <- which(!a$redundant)
  Z <- X[, keep, drop = FALSE]
  told <- a$cases != 0
  # The cases that are not told, shortened to as many rows as they are worth.
  short <- Z[!told, , drop = FALSE]
  if (nrow(short) > ncol(short)) {
    q <- qr(short, tol = 1e-11)
    short <- qr.R(q)[seq_len(q$rank), order(q$pivot), drop = FALSE]
  }
  rows <- rbind(short, Z[told, , drop = FALSE])
  sides <- c(numeric(nrow(short)), side[told])
  can <- function(j, sign) {
    one <- aw_exists(rbind(rows, as.double(seq_along(keep) == j)), c(sides, sign))
    if (is.na(one$finite)) NA else !one$finite && one$cases[length(one$cases)] != 0
  }
  d <- a$direction[keep]
  share <- d * apply(abs(Z), 2L, max)
  share <- share / sum(abs(share))
  out <- rep(NA_real_, ncol(X))
  for (j in seq_along(keep)) {
    up <- if (share[j] > 1e-6) TRUE else can(j, 1)
    down <- if (share[j] < -1e-6) TRUE else can(j, -1)
    out[keep[j]] <- if (is.na(up) || is.na(down)) NA else if (up && down) NaN else if (up) Inf else if (down) -Inf else 0
  }
  out
}

# Where the outcome of each case lies in its range (see aw_exists_kernel()); NULL for models for
# which the condition does not hold. It holds where the probability of an outcome inside the
# range goes to zero at both ends of the linear predictor, and that of an outcome at an end goes
# to one at its own end and to zero at the other.
aw_glm_side <- function(y, family) {
  counts <- family$family %in% c("poisson", "quasipoisson") || startsWith(family$family, "Negative Binomial")
  if (family$family %in% c("binomial", "quasibinomial") && family$link %in% c("logit", "probit", "cauchit", "cloglog")) {
    as.double(y == 1) - as.double(y == 0)
  } else if (counts && family$link == "log") {
    0 - as.double(y == 0)
  } else if (family$family == "gaussian" && family$link == "identity") {
    numeric(length(y))
  }
}

# How far the coefficients b are from the maximum of the likelihood, in standard errors: the
# length of the next step of the calculation (law GLM-1). No coefficient is further from its
# estimate than this times its own standard error.
aw_glm_distance <- function(X, y, w, b, offset, family) {
  keep <- !is.na(b)
  if (!any(keep)) return(0)
  X <- X[, keep, drop = FALSE]
  eta <- drop(X %*% b[keep]) + offset
  mu <- family$linkinv(eta)
  slope <- family$mu.eta(eta)
  v <- family$variance(mu)
  use <- v > 0 & slope != 0
  if (!any(use)) return(NA_real_)
  root <- sqrt(w[use] / v[use])
  r <- root * (y - mu)[use]
  q <- qr(root * slope[use] * X[use, , drop = FALSE], tol = 1e-11)
  step <- sum(qr.qty(q, r)[seq_len(q$rank)]^2)
  phi <- if (family$family %in% c("binomial", "poisson") || startsWith(family$family, "Negative Binomial")) 1 else sum(r^2) / (length(y) - q$rank)
  if (is.finite(phi) && phi > 0) sqrt(step / phi) else NA_real_
}

# For a coefficient whose estimate is infinite: the finite end of its profile likelihood
# interval, and the p-value of the likelihood ratio test that it is zero. `least` is the
# deviance that the model approaches.
aw_glm_limit <- function(X, y, w, offset, family, j, toward, least, level) {
  excess <- function(b) {
    f <- tryCatch(suppressWarnings(stats::glm.fit(X[, -j, drop = FALSE], y, weights = w, offset = offset + b * X[, j], family = family,
                                                  control = stats::glm.control(epsilon = 1e-10, maxit = 100L))$deviance), error = function(e) Inf)
    if (is.finite(f)) f - least else Inf
  }
  bound <- stats::qchisq(level, 1)
  zero <- excess(0)
  spread <- max(abs(X[, j] - mean(X[, j])))
  step <- (if (zero < bound) -sign(toward) else sign(toward)) / (if (spread > 0) spread else max(abs(X[, j])))
  from <- 0
  to <- step
  for (i in 1:60) {
    if ((excess(to) < bound) != (zero < bound)) break
    from <- to
    to <- 2 * to
  }
  limit <- if (i < 60L) stats::uniroot(function(b) min(excess(b), 1e6) - bound, sort(c(from, to)), tol = 1e-9 * abs(to))$root else NA_real_
  c(limit = limit, p = stats::pchisq(max(zero, 0), 1, lower.tail = FALSE))
}

#' Does a logistic or Poisson regression have estimates at all?
#'
#' Checks a model fitted by [stats::glm()] for a mistake that is easy to miss: a coefficient that
#' has no finite estimate. This happens when the predictors tell the outcome of some cases with
#' certainty, for example when nobody in one group had the event (known as *separation*). The
#' likelihood then keeps growing while the coefficient grows or falls without end. `glm()`
#' reports the number at which it stopped, often about 20 with a huge standard error and a
#' p-value near 1, and often without a warning. It reads like "no effect", although the data
#' say the opposite.
#'
#' The answer is proved from the data, and the proof is in the result, so that anybody can check
#' it without this function:
#'
#' * If finite estimates exist, `proof` has a number for each case (`m`) with `t(X) %*% m = 0`,
#'   positive for every case with the outcome 1 and negative for every case with the outcome 0
#'   (for counts: negative for every zero).
#' * If not, `proof` has a direction (`d`): `X %*% d` is positive only for cases with the outcome
#'   1, negative only for cases with the outcome 0 and not zero for at least one. The further the
#'   coefficients move along it, the higher is the likelihood.
#'
#' One of the two always exists, and never both (Albert & Anderson, 1984). This holds for
#' binomial models with the links logit, probit, cauchit and complementary log-log, for Poisson
#' and negative binomial models with the log link, and for their quasi versions. If the numbers
#' do not allow a proof, for example because predictors are nearly combinations of each other,
#' the function says so.
#'
#' For a coefficient without a finite estimate the data still say something, and the function
#' reports it: the finite end of its confidence interval and a test that it is zero, both from
#' the likelihood ratio, which stays valid where the standard error does not. Both are
#' approximations for large samples, as is usual for these models. Finite estimates for such
#' data come from other methods, such as that of Firth (1993; see Heinze & Schemper, 2002) in
#' the packages `logistf` and `brglm2`. The package `detectseparation` finds separation with
#' linear programming.
#'
#' The function also reports how far the coefficients are from the maximum of the likelihood, in
#' standard errors, for models of any family, and which predictors are combinations of others.
#'
#' @param object A model fitted by [stats::glm()] or `MASS::glm.nb()`, or a design matrix as for
#'   [aw_glm_fit()], which then fits the model.
#' @param y,family,weights Only with a design matrix: the outcome, the family and the weights, as
#'   for [aw_glm_fit()].
#' @param level The level of the confidence interval whose finite end is reported.
#' @return A list of class `aw_glm_check`: `finite` (`TRUE` if finite estimates exist, `FALSE` if
#'   not, `NA` if it cannot be proved or the family is not covered), `coefficients` (a data frame:
#'   the `reported` number, the `estimate`, which is `Inf` or `-Inf` where the coefficient grows
#'   or falls without end, `NaN` where the data allow every value and `NA` for a redundant
#'   predictor, the finite `limit` and the p-value `p`), `told` (the cases whose outcome the
#'   predictors tell with certainty), `distance` (from the maximum, in standard errors),
#'   `redundant` (for each redundant predictor those that it is a combination of), `proof`, and
#'   the `verdict` in words.
#' @references
#' Albert, A., & Anderson, J. A. (1984). On the existence of maximum likelihood estimates in
#' logistic regression models. *Biometrika*, 71(1), 1-10. \doi{10.1093/biomet/71.1.1}
#'
#' Firth, D. (1993). Bias reduction of maximum likelihood estimates. *Biometrika*, 80(1), 27-38.
#' \doi{10.1093/biomet/80.1.27}
#'
#' Heinze, G., & Schemper, M. (2002). A solution to the problem of separation in logistic
#' regression. *Statistics in Medicine*, 21(16), 2409-2419. \doi{10.1002/sim.1047}
#' @export
#' @examples
#' # 12 patients with the old treatment, 5 with the event; 12 with the new one, none
#' d <- data.frame(event = rep(c(1, 0), c(5, 19)), new = rep(0:1, each = 12))
#' fit <- glm(event ~ new, family = binomial, data = d)
#' summary(fit)$coefficients # reads like "no effect"
#' aw_glm_check(fit)
aw_glm_check <- function(object, y = NULL, family = stats::binomial(), weights = NULL, level = 0.95) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) stop("'level' must be a number between 0 and 1, such as 0.95")
  if (inherits(object, "glm")) {
    if (is.null(object$y)) stop("fit the model with 'y = TRUE', the default of glm(), so that it contains the outcome")
    X <- stats::model.matrix(object)
    y <- object$y
    w <- object$prior.weights
    offset <- if (is.null(object$offset)) numeric(length(y)) else object$offset
    fam <- object$family
    b <- object$coefficients
  } else {
    if (!is.matrix(object) || !is.numeric(object)) stop("'object' must be a model fitted by glm() or a numeric design matrix")
    if (is.null(y)) stop("with a design matrix the outcome 'y' is needed too")
    fam <- aw_glm_family(family)$family
    X <- object
    fit <- suppressWarnings(aw_glm_fit(X, y, family = fam, weights = weights))
    w <- if (is.null(weights)) rep(1, length(y)) else weights
    offset <- numeric(length(y))
    b <- fit$coefficients
  }
  p <- ncol(X)
  names <- if (is.null(colnames(X))) paste0("x", seq_len(p)) else colnames(X)
  cases <- if (is.null(rownames(X))) as.character(seq_len(nrow(X))) else rownames(X)
  # Cases with the weight 0 say nothing.
  in_use <- which(w > 0)
  X <- matrix(as.double(X[in_use, ]), length(in_use), p, dimnames = list(NULL, names))
  y <- as.double(y)[in_use]
  w <- as.double(w)[in_use]
  offset <- as.double(offset)[in_use]
  b <- as.double(b)
  out <- list(finite = NA, coefficients = data.frame(reported = b, estimate = b, limit = NA_real_, p = NA_real_, row.names = make.unique(names)),
              told = integer(0L), distance = aw_glm_distance(X, y, w, b, offset, fam), redundant = list(), proof = NULL,
              n = length(y), family = fam$family, link = fam$link, level = level, covered = TRUE)
  side <- aw_glm_side(y, fam)
  if (is.null(side)) {
    out$covered <- FALSE
  } else if (p == 0L) {
    out$finite <- TRUE
  } else {
    a <- aw_exists(unname(X), side)
    out$finite <- a$finite
    if (isTRUE(a$finite)) out$proof <- list(m = stats::setNames(a$cases, cases[in_use]))
    if (isFALSE(a$finite)) {
      out$proof <- list(d = stats::setNames(ifelse(a$redundant, 0, a$direction), names))
      told <- a$cases != 0
      out$told <- stats::setNames(in_use[told], cases[in_use][told])
      where <- aw_exists_where(unname(X), side, a)
      est <- ifelse(is.na(where) | where != 0, where, b)
      out$coefficients$estimate <- est
      out$distance <- NA_real_
      if (fam$family %in% c("binomial", "poisson")) {
        # The deviance that the model approaches: that of the cases that are not told.
        X1 <- X[, !a$redundant, drop = FALSE]
        least <- if (all(told)) 0 else suppressWarnings(stats::glm.fit(X1[!told, , drop = FALSE], y[!told], weights = w[!told], offset = offset[!told], family = fam,
                                                                       control = stats::glm.control(epsilon = 1e-10, maxit = 100L))$deviance)
        for (j in which(is.infinite(est))) {
          out$coefficients[j, c("limit", "p")] <- aw_glm_limit(X1, y, w, offset, fam, match(j, which(!a$redundant)), est[j], least, level)
        }
      }
    }
  }
  # What each redundant predictor is a combination of.
  for (j in which(is.na(b))) {
    of <- which(!is.na(b))
    cf <- stats::.lm.fit(X[, of, drop = FALSE], X[, j], tol = 1e-11)$coefficients
    out$redundant[[names[j]]] <- names[of][abs(cf) * apply(abs(X[, of, drop = FALSE]), 2L, max) > 1e-7 * max(abs(X[, j]))]
  }
  out$verdict <- aw_glm_verdict(out)
  structure(out, class = "aw_glm_check")
}

# The verdict in words.
aw_glm_verdict <- function(x) {
  cf <- x$coefficients
  none <- rownames(cf)[is.infinite(cf$estimate) | is.nan(cf$estimate)]
  if (isFALSE(x$finite)) {
    told <- length(x$told)
    say <- paste0("No finite estimate exists for ", aw_and(none), ". ",
                  if (told == x$n) "The predictors tell the outcome of all cases with certainty" else
                    paste0("The predictors tell the outcome of ", told, " of ", x$n, " cases with certainty"),
                  " (separation), so the likelihood grows without end. The reported ",
                  if (length(none) == 1L) "number is only where the calculation stopped; its standard error, z value and p-value mean nothing." else
                    "numbers are only where the calculation stopped; their standard errors, z values and p-values mean nothing.")
  } else if (is.na(x$finite)) {
    say <- if (x$covered) "The numbers do not allow a proof that finite estimates exist, or that they do not: some predictors are nearly combinations of others. Centre them, or leave one out." else
      paste0("Whether finite estimates exist is not checked for the family ", x$family, " with the link ", x$link, ".")
  } else {
    say <- "Finite estimates exist; the proof is in the result."
  }
  if (!is.na(x$distance)) {
    say <- c(say, if (x$distance <= 0.001) "The reported coefficients are at the maximum of the likelihood." else
      paste0("The calculation stopped too early: the reported coefficients are ", format(signif(x$distance, 2)),
             " standard errors from the maximum of the likelihood. Fit the model again with control = glm.control(epsilon = 1e-10, maxit = 100)."))
  }
  for (j in names(x$redundant)) {
    say <- c(say, paste0(j, if (length(x$redundant[[j]])) paste0(" is a combination of ", aw_and(x$redundant[[j]])) else " is zero for all cases",
                         " and has no coefficient of its own."))
  }
  paste(say, collapse = " ")
}

aw_and <- function(x) if (length(x) < 2L) paste(x) else paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])

#' @export
print.aw_glm_check <- function(x, digits = 4, ...) {
  cf <- x$coefficients
  cat(x$family, " model, ", x$link, " link: ", format(x$n, big.mark = ","), " cases, ", nrow(cf), if (nrow(cf) == 1L) " coefficient" else " coefficients", "\n\n", sep = "")
  cat(paste(strwrap(x$verdict, 90L), collapse = "\n"), "\n", sep = "")
  none <- is.infinite(cf$estimate) | is.nan(cf$estimate)
  if (any(none)) {
    tab <- cf[none, , drop = FALSE]
    p <- ifelse(is.na(tab$p), "", ifelse(tab$p < 0.001, "<0.001", format(signif(tab$p, 2), scientific = FALSE, drop0trailing = TRUE)))
    show <- data.frame(ifelse(is.nan(tab$estimate), "any value", ifelse(tab$estimate > 0, "Inf", "-Inf")),
                       ifelse(is.na(tab$limit), "", paste(ifelse(tab$estimate > 0, "above", "below"), format(signif(tab$limit, digits)))), p,
                       format(signif(tab$reported, digits)), row.names = rownames(tab))
    names(show) <- c("Estimate", paste0(format(100 * x$level), "% limit"), "p", "Reported")
    cat("\n")
    print(show)
    told <- names(x$told)
    if (length(told) > 12L) told <- c(told[1:10], "...")
    cat("\n", paste(strwrap(paste0("Cases told with certainty: ", paste(told, collapse = ", "), "."), 90L), collapse = "\n"), "\n", sep = "")
    advice <- c("Look first whether a predictor contains the outcome itself, or a group is very small.",
                if (is.infinite(cf$estimate[1L]) && rownames(cf)[1L] == "(Intercept)") "If the first group of a factor is the one without variation, choose another with relevel(): the other groups can then be compared.",
                if (any(!is.na(tab$p))) "Report the estimate as infinite, with the limit and p (both from the likelihood ratio), or use a method with finite estimates such as Firth's (packages logistf and brglm2).")
    cat(paste(strwrap(paste(advice, collapse = " "), 90L), collapse = "\n"), "\n", sep = "")
  }
  invisible(x)
}
