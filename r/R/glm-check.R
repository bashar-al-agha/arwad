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

# The compiled kernel behind the p-values and limits of aw_glm_check(): for each column of Y, an
# outcome of all cases, the smallest value that minus the log likelihood of the model reaches or
# approaches, without the part that depends on the outcome alone; then the linear predictor that
# belongs to the last column. off is the part of the linear predictor that is given, fam 1 for
# binomial (logit) and 2 for Poisson (log) models. NA where the search does not end, which can
# happen where off differs by hundreds between the cases or weights by more than ten powers of
# ten. The columns of X should be orthogonal.
aw_glm_least_kernel <- function(X, Y, wt, off, fam) {
  n <- nrow(X)
  p <- ncol(X)
  B <- ncol(Y)
  out <- numeric(B + n)
  A <- matrix(0, p, p)
  g <- numeric(p)
  eta <- numeric(n)
  step <- numeric(n)
  top <- numeric(p)
  for (j in seq_len(p)) for (i in seq_len(n)) if (abs(X[i, j]) > top[j]) top[j] <- abs(X[i, j])
  for (b in seq_len(B)) {
    now <- 1 / 0
    done <- FALSE
    most <- 32
    for (it in 0:100) {
      raised <- FALSE
      # The totals and the information: at first at means close to the outcomes, with the
      # linear predictor as the outcome of a least squares problem, then at the model's.
      for (j in seq_len(p)) {
        g[j] <- 0
        for (k in seq_len(p)) A[j, k] <- 0
      }
      all <- 0
      for (i in seq_len(n)) {
        y <- Y[i, b]
        if (it == 0L) {
          m <- if (fam == 1L) (wt[i] * y + 0.5) / (wt[i] + 1) else y + 0.1
          v <- if (fam == 1L) m * (1 - m) else m
          e <- if (fam == 1L) log(m / (1 - m)) else log(m)
          r <- wt[i] * (v * (e - off[i]) + (y - m))
        } else {
          if (fam == 1L) {
            m <- 1 / (1 + exp(-eta[i]))
            v <- m * (1 - m)
          } else {
            m <- if (eta[i] > 600) exp(600) else exp(eta[i])
            v <- m
          }
          # A case that the model fits badly has next to no information, and a step would have no
          # end. With this much none asks for a change of its linear predictor above `most`.
          r <- y - m
          if (abs(r) > most * v) {
            v <- abs(r) / most
            raised <- TRUE
          }
          r <- wt[i] * r
        }
        v <- wt[i] * v
        all <- all + v
        for (j in seq_len(p)) {
          g[j] <- g[j] + X[i, j] * r
          s <- X[i, j] * v
          for (k in seq_len(j)) A[j, k] <- A[j, k] + s * X[i, k]
        }
      }
      # The step: A is split into a triangle and its mirror. A direction without information is
      # left out, that is, with no more than rounding errors make of a zero: 1e-13 of its column's,
      # or 1e-24 of what the column's largest entry would have in every case. But if the totals
      # still differ along it, it gets a small step, so that the search does not end too early.
      for (j in seq_len(p)) {
        full <- A[j, j]
        for (k in seq_len(j - 1L)) {
          s <- A[j, k]
          for (l in seq_len(k - 1L)) s <- s - A[j, l] * A[k, l]
          A[j, k] <- if (A[k, k] > 0) s / A[k, k] else 0
        }
        s <- full
        for (l in seq_len(j - 1L)) s <- s - A[j, l] * A[j, l]
        r <- g[j]
        for (l in seq_len(j - 1L)) r <- r - A[j, l] * g[l]
        least <- 1e-13 * full
        if (least < 1e-24 * all * top[j] * top[j]) least <- 1e-24 * all * top[j] * top[j]
        if (s <= least) s <- if (abs(r) > 1e-9 * (1 + abs(now)) * top[j]) least else 0
        A[j, j] <- sqrt(s)
        g[j] <- if (s > 0) r / A[j, j] else 0
      }
      gain <- 0
      for (j in seq_len(p)) gain <- gain + g[j] * g[j] / 2
      # As close as numbers of this size allow; after 30 steps a little less will do.
      if (it > 0L && gain < 1e-10 + (if (it < 30L) 1e-15 else 1e-12) * abs(now)) {
        if (!raised || most == 1e10) {
          now <- now - gain
          done <- TRUE
          break
        }
        most <- 1e10
        next
      }
      for (q in seq_len(p)) {
        j <- p + 1L - q
        s <- g[j]
        if (j < p) for (l in (j + 1L):p) s <- s - A[l, j] * g[l]
        g[j] <- if (A[j, j] > 0) s / A[j, j] else 0
      }
      for (i in seq_len(n)) {
        s <- 0
        for (j in seq_len(p)) s <- s + X[i, j] * g[j]
        step[i] <- s
        if (it == 0L) eta[i] <- off[i]
      }
      # The whole step, or as much of it as leads to a better fit. If the fit gets better by
      # more than a step to a maximum would explain, the maximum is far away or has no end: then
      # twice the step, as long as that is noticeably better.
      share <- 1
      before <- now
      for (try in 1:60) {
        now <- 0
        for (i in seq_len(n)) {
          e <- eta[i] + share * step[i]
          s <- if (fam == 2L) (if (e > 600) exp(600) else exp(e)) else if (e > 0) e + log(1 + exp(-e)) else log(1 + exp(e))
          now <- now + wt[i] * (s - Y[i, b] * e)
        }
        if (now <= before + 1e-9 + 1e-13 * abs(before)) break
        share <- share / 2
      }
      if (it > 0L && share == 1 && before - now > 1.1 * gain) {
        for (try in 1:40) {
          far <- 0
          for (i in seq_len(n)) {
            e <- eta[i] + 2 * share * step[i]
            s <- if (fam == 2L) (if (e > 600) exp(600) else exp(e)) else if (e > 0) e + log(1 + exp(-e)) else log(1 + exp(e))
            far <- far + wt[i] * (s - Y[i, b] * e)
          }
          if (now - far < 1e-10 + 1e-12 * abs(now)) break
          now <- far
          share <- 2 * share
        }
      }
      for (i in seq_len(n)) eta[i] <- eta[i] + share * step[i]
      # Close to the maximum the information is as it is.
      if (before - now < 1) most <- if (before - now > 3.2e-9) 32 / (before - now) else 1e10
    }
    out[b] <- if (done) now else NA_real_
  }
  for (i in seq_len(n)) out[B + i] <- eta[i]
  out
}

aw_glm_least_unit <- function() {
  if (is.null(aw_state$glm_least)) aw_state$glm_least <- aw_compile(aw_glm_least_kernel, name = "aw_glm_least")
  aw_state$glm_least
}

# For a coefficient whose estimate is infinite: the finite end of its confidence interval, and
# the p-value of the test that it is zero. The p-value of a value b is the probability that the
# likelihood ratio is at least as large as that of the data, if the coefficient is b and the
# others have the estimates that belong to it; ratios within 1e-6 count as equal. It is counted
# over all possible outcomes where there are few (`exact`), and otherwise over B data sets drawn
# from that model. The interval has the values with a p-value above 1 - level. The usual
# comparison with the chi-squared distribution (B = 0 here) finds effects that are not there in
# up to 9% of the cases instead of 5% when groups are small (research/glm). w * y, and for the
# binomial family w, are whole numbers but for rounding errors: 49 * (1 / 49) is not exactly 1.
aw_glm_limit <- function(X, y, w, offset, family, j, toward, level, B) {
  fam <- if (family$family == "binomial") 1L else 2L
  # 1 - 0.9 is a little less than 0.1, and p can be 0.1.
  alpha <- signif(1 - level, 12)
  # Cases with the same predictors count as one case with their total.
  same <- do.call(paste, c(unname(as.data.frame(cbind(X, offset))), sep = "\r"))
  first <- !duplicated(same)
  key <- match(same, same[first])
  y <- round(as.vector(rowsum(w * y, key)))
  w <- as.vector(rowsum(w, key))
  if (fam == 1L) w <- round(w)
  y <- y / w
  X <- X[first, , drop = FALSE]
  offset <- offset[first]
  n <- length(y)
  x <- X[, j]
  whole <- qr.Q(qr(X, tol = 1e-11)) * sqrt(n)
  rest <- if (ncol(X) > 1L) qr.Q(qr(X[, -j, drop = FALSE], tol = 1e-11)) * sqrt(n) else matrix(0, n, 0L)
  unit <- aw_glm_least_unit()
  least <- function(X, Y, off) unit(X, Y, w, off, fam)[seq_len(ncol(Y))]
  # A drawn data set for which the search does not end counts as one with a large ratio.
  ratio <- function(Y, b, full = least(whole, Y, offset)) {
    r <- 2 * (least(rest, Y, offset + b * x) - full)
    r[is.na(r)] <- Inf
    r
  }
  own <- least(whole, matrix(y), offset)
  observed <- function(b) 2 * (least(rest, matrix(y), offset + b * x) - own)
  # NA if a count could be too large for a number that has no gaps between whole numbers.
  means <- function(b) {
    e <- unit(rest, matrix(y), w, offset + b * x, fam)[1L + seq_len(n)]
    mu <- if (fam == 1L) 1 / (1 + exp(-e)) else exp(e)
    if (fam == 2L && !isTRUE(max(w * mu) < 1e15)) NA_real_ else mu
  }
  exact <- B > 0L && fam == 1L && sum(log(w + 1)) <= log(20000)
  p <- if (B == 0L) {
    function(b) stats::pchisq(max(observed(b), 0), 1, lower.tail = FALSE)
  } else if (exact) {
    counts <- t(as.matrix(expand.grid(lapply(w, function(k) 0:k))))
    all <- matrix(as.double(counts / w), n)
    full <- least(whole, all, offset)
    function(b) {
      bound <- observed(b) - 1e-6
      if (is.na(bound)) return(NA_real_)
      chance <- exp(colSums(matrix(stats::dbinom(counts, w, means(b), log = TRUE), n)))
      sum(chance[ratio(all, b, full) >= bound])
    }
  } else {
    # Always from the same random numbers, so that the data sets change with b alone.
    if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) set.seed(NULL)
    seed <- get(".Random.seed", envir = globalenv())
    parts <- split(seq_len(B), (seq_len(B) - 1L) %/% max(1, floor(4e6 / n)))
    function(b) {
      bound <- observed(b) - 1e-6
      if (is.na(bound)) return(NA_real_)
      # So large a ratio does not occur by chance: no data set has to be drawn.
      if (bound > 100) return(1 / (B + 1))
      mu <- means(b)
      if (anyNA(mu)) return(NA_real_)
      assign(".Random.seed", seed, envir = globalenv())
      (1 + sum(vapply(parts, function(k) {
        u <- stats::runif(n * length(k))
        sum(ratio(matrix(if (fam == 1L) stats::qbinom(u, w, mu) / w else stats::qpois(u, w * mu) / w, n), b) >= bound)
      }, 0))) / (B + 1)
    }
  }
  zero <- p(0)
  # The search for the limit, away from the infinite estimate: first with the chi-squared
  # distribution, then with p. The unit of a coefficient is what makes the predictor's largest
  # difference from its mean a difference of 1.
  one <- max(abs(x - mean(x)))
  one <- 1 / (if (one > 0) one else max(abs(x)))
  away <- -sign(toward)
  inside <- function(b) p(b) > alpha
  usual <- function(b) stats::pchisq(max(observed(b), 0), 1, lower.tail = FALSE) > alpha
  # NA, and so no limit, where the calculation has no answer.
  edge <- function(inside, from, by, exactly) {
    was <- inside(from)
    if (is.na(was)) return(NA_real_)
    way <- if (was) away else -away
    for (i in 1:60) {
      to <- from + way * by
      here <- inside(to)
      if (is.na(here)) return(NA_real_)
      if (here != was) break
      from <- to
      by <- 2 * by
    }
    if (here == was) return(NA_real_)
    while (abs(to - from) > exactly) {
      mid <- (from + to) / 2
      # Between two very large numbers there may be no other.
      if (mid == from || mid == to) break
      here <- inside(mid)
      if (is.na(here)) return(NA_real_)
      if (here == was) from <- mid else to <- mid
    }
    if (was) from else to
  }
  limit <- edge(usual, 0, one, 1e-4 * one)
  if (B > 0L && !is.na(limit)) {
    by <- 0.1 * max(one, abs(limit))
    limit <- edge(inside, limit, by, 0.02 * by)
    # The interval holds zero exactly if p says so. The edge can be zero itself, where mirrored
    # outcomes are equally likely; then the search has to start at zero to find it.
    if (isTRUE((away * limit >= 0) != (zero > alpha))) limit <- edge(inside, 0, by, 0.02 * by)
  }
  c(limit = if (!is.na(limit) && abs(limit) < 1e-9 * one) 0 else limit, p = zero)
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
#' reports it: the finite end of its confidence interval and the p-value of the test that it is
#' zero. Both use the likelihood ratio, which has a value where the standard error has none. The
#' p-value is the probability of a likelihood ratio at least as large if the coefficient is zero:
#' counted over all possible outcomes where there are few (no more than 20,000), and otherwise
#' over `B` data sets drawn from the model without the predictor. The usual comparison with the
#' chi-squared distribution finds effects that are not there in up to 9% of the cases instead of
#' 5% when groups are small. The interval has the values that such a test does not reject, so
#' zero lies in it exactly if the p-value is above 1 - `level`. For other links than the default
#' ones, for quasi and negative binomial models, and where the weights do not give whole numbers
#' of events, the function reports neither and says so.
#'
#' Finite estimates for such data come from other methods, such as that of Firth (1993; see
#' Heinze & Schemper, 2002) in the packages `logistf` and `brglm2`. The package
#' `detectseparation` finds separation with linear programming.
#'
#' The function also reports how far the coefficients are from the maximum of the likelihood, in
#' standard errors, for models of any family, and which predictors are combinations of others.
#'
#' @param object A model fitted by [stats::glm()] or `MASS::glm.nb()`, or a design matrix as for
#'   [aw_glm_fit()], which then fits the model.
#' @param y,family,weights Only with a design matrix: the outcome, the family and the weights, as
#'   for [aw_glm_fit()].
#' @param level The level of the confidence interval whose finite end is reported.
#' @param B The number of data sets to draw for p-values and limits, where not all possible
#'   outcomes are counted: more for a final report, such as 9999, fewer for large data, but at
#'   least 1 / (1 - `level`) - 1, which is 19 for a level of 0.95. With 0 the likelihood ratio is
#'   compared with the chi-squared distribution.
#' @return A list of class `aw_glm_check`: `finite` (`TRUE` if finite estimates exist, `FALSE` if
#'   not, `NA` if it cannot be proved or the family is not covered), `coefficients` (a data frame:
#'   the `reported` number, the `estimate`, which is `Inf` or `-Inf` where the coefficient grows
#'   or falls without end, `NaN` where the data allow every value and `NA` for a redundant
#'   predictor, and for infinite estimates the finite `limit` of the interval and the p-value
#'   `p`), `told` (the cases whose outcome the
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
#' aw_glm_check(fit) # the event has become rarer: the estimate is minus infinity
aw_glm_check <- function(object, y = NULL, family = stats::binomial(), weights = NULL, level = 0.95, B = 999L) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) stop("'level' must be a number between 0 and 1, such as 0.95")
  B <- as.integer(B)
  if (length(B) != 1L || is.na(B) || B < 0L) stop("'B' must be the number of simulated data sets, such as 999, or 0")
  # The smallest p-value is 1 / (B + 1).
  fewest <- ceiling(signif(1 / (1 - level), 12)) - 1
  if (B > 0L && B < fewest) stop("for the level ", level, " 'B' must be at least ", format(fewest, scientific = FALSE), ", or 0: with fewer data sets no p-value is small enough for a limit")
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
  names <- if (is.null(colnames(X))) character(p) else colnames(X)
  names[names == ""] <- paste0("x", seq_len(p))[names == ""]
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
              n = length(y), family = fam$family, link = fam$link, level = level, B = B, covered = TRUE)
  without <- NULL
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
      whole <- function(a) all(abs(a - round(a)) < 1e-6)
      infinite <- which(is.infinite(est))
      if (!paste(fam$family, fam$link) %in% c("binomial logit", "poisson log")) {
        without <- "A limit and a p-value are calculated only for binomial models with the logit link and for Poisson models with the log link."
      } else if (!whole(w * y) || (fam$family == "binomial" && !whole(w))) {
        without <- "There is no limit and no p-value, because with these weights the numbers of cases or events are not whole."
      } else {
        for (j in infinite) {
          out$coefficients[j, c("limit", "p")] <- aw_glm_limit(unname(X[, !a$redundant, drop = FALSE]), y, w, offset, fam, match(j, which(!a$redundant)), est[j], level, B)
        }
        lost <- infinite[is.na(out$coefficients$limit[infinite]) | is.na(out$coefficients$p[infinite])]
        if (length(lost)) without <- paste0("The calculation found no limit for ", aw_and(rownames(out$coefficients)[lost]), ": the numbers differ too much in size.")
      }
      if (!length(infinite)) without <- NULL
    }
  }
  # What each redundant predictor is a combination of.
  for (j in which(is.na(b))) {
    of <- which(!is.na(b))
    cf <- stats::.lm.fit(X[, of, drop = FALSE], X[, j], tol = 1e-11)$coefficients
    out$redundant[[names[j]]] <- names[of][abs(cf) * apply(abs(X[, of, drop = FALSE]), 2L, max) > 1e-7 * max(abs(X[, j]))]
  }
  out$verdict <- aw_glm_verdict(out, without)
  structure(out, class = "aw_glm_check")
}

# The verdict in words. without: why there is no limit, if there is none.
aw_glm_verdict <- function(x, without = NULL) {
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
    say <- c(say, without)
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
    if (length(told) > 12L) told <- c(told[1:10], paste("and", length(told) - 10L, "more"))
    cat("\n", paste(strwrap(paste0("Cases told with certainty: ", paste(told, collapse = ", "), "."), 90L), collapse = "\n"), "\n", sep = "")
    advice <- c("Look first whether a predictor contains the outcome itself, or a group is very small.",
                if (is.infinite(cf$estimate[1L]) && rownames(cf)[1L] == "(Intercept)") "If the first group of a factor is the one without variation, choose another with relevel(): the other groups can then be compared.",
                if (any(!is.na(tab$p))) "Report the estimate as infinite, with its limit and p, or use a method with finite estimates such as Firth's (packages logistf and brglm2).")
    cat(paste(strwrap(paste(advice, collapse = " "), 90L), collapse = "\n"), "\n", sep = "")
  }
  invisible(x)
}
