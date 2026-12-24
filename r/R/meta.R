# Meta-analysis (ADR-0023): the likelihood of many data sets in one call, the effects from what
# studies report, aw_meta() with tests that hold for few studies and its checks, forecasts and
# figures.

# ---- The kernel for several effects per study ---------------------------------------------

# y = X b + u[study] + w + e, where u has the variance tau2 (between studies), w the variance
# omega2 (within them), and the sampling errors e of a study have the correlation rho: the
# restricted likelihood at its maximum over both variances for each column of Y, or without a
# study, or at given variances. The covariance matrix of a study is a diagonal plus two
# products of vectors, so that its inverse has a closed form.
#
# first, size  the first row and the number of rows of each study
# drop         a study that each data set leaves out; 0 none
# comp         2: tau2 and omega2 are estimated; 1: only tau2, omega2 is zero
# One row per data set: log-likelihood, tau2, omega2, steps, y'Py / (n - p), the
# coefficients and the inverse of X'SX, column by column.
aw_meta_kernel2 <- function(Y, v, X, first, size, rho, drop, comp, fixed, reml, tol) {
  n <- nrow(Y)
  p <- ncol(X)
  q <- p + 2L
  studies <- length(first)
  sets <- length(drop)
  out <- matrix(0, sets, 5L + p + p * p)
  Z <- matrix(0, n, q)
  S <- matrix(0, n, q)
  F <- matrix(0, n, p + 1L)
  a <- numeric(n)
  sq <- numeric(n)
  e <- numeric(n)
  g <- matrix(0, studies, p)
  C <- matrix(0, p, p)
  U <- matrix(0, p, p)
  D <- matrix(0, p, p)
  Gt <- matrix(0, p, p)
  Gw <- matrix(0, p, p)
  Kt <- matrix(0, p, p)
  Kx <- matrix(0, p, p)
  Kw <- matrix(0, p, p)
  b <- numeric(p)
  xy <- numeric(p)
  qt <- numeric(p)
  qw <- numeric(p)
  grid <- c(0, 0.15, 0.7, 4)
  for (i in seq_len(n)) {
    sq[i] <- sqrt(rho * v[i])
    for (j in seq_len(p)) Z[i, j] <- X[i, j]
    Z[i, q] <- 1
  }
  for (s in seq_len(sets)) {
    col <- 1L
    if (ncol(Y) > 1L) col <- s
    for (i in seq_len(n)) Z[i, p + 1L] <- Y[i, col]
    s2 <- 0
    m <- 0L
    # Without a study with several effects the two variances cannot be told apart.
    two <- 1L
    for (i in seq_len(studies)) if (i != drop[s]) {
      if (size[i] > 1L) two <- comp
      for (k in first[i]:(first[i] + size[i] - 1L)) {
        s2 <- s2 + 1 / v[k]
        m <- m + 1L
      }
    }
    s2 <- m / s2
    tau <- 0
    omega <- 0
    nt <- 0
    nw <- 0
    st <- 0
    sw <- 0
    best <- -1e300
    lik <- 0
    rss <- 0
    steps <- 0L
    last <- 0
    mode <- 1L
    cell <- 0L
    half <- 0L
    bad <- 0L
    if (nrow(fixed) > 0L) {
      nt <- fixed[s, 1L]
      nw <- fixed[s, 2L]
      mode <- 3L
    }
    if (m <= p) bad <- 1L
    while (bad == 0L) {
      if (mode == 1L) {
        nt <- grid[cell %% 4L + 1L] * s2
        nw <- grid[cell %/% 4L + 1L] * s2
      }
      # ---- The likelihood at (nt, nw) ----
      # S holds the products of the inverse covariance matrix with X, y and a column of ones.
      t <- sqrt(nt)
      ld <- 0
      trace <- 0
      trace2 <- 0
      for (i in seq_len(studies)) if (i != drop[s]) {
        lo <- first[i]
        hi <- first[i] + size[i] - 1L
        m11 <- 1
        m12 <- 0
        m22 <- 1
        w11 <- 0
        w12 <- 0
        w22 <- 0
        c11 <- 0
        c12 <- 0
        c22 <- 0
        for (k in lo:hi) {
          z <- (1 - rho) * v[k] + nw
          ld <- ld + log(z)
          z <- 1 / z
          a[k] <- z
          m11 <- m11 + z * sq[k] * sq[k]
          m12 <- m12 + z * sq[k] * t
          m22 <- m22 + z * t * t
          trace <- trace + z
          trace2 <- trace2 + z * z
          w11 <- w11 + z * z * sq[k] * sq[k]
          w12 <- w12 + z * z * sq[k] * t
          w22 <- w22 + z * z * t * t
          c11 <- c11 + z * z * z * sq[k] * sq[k]
          c12 <- c12 + z * z * z * sq[k] * t
          c22 <- c22 + z * z * z * t * t
        }
        det <- m11 * m22 - m12 * m12
        ld <- ld + log(det)
        i11 <- m22 / det
        i12 <- -m12 / det
        i22 <- m11 / det
        trace <- trace - (i11 * w11 + 2 * i12 * w12 + i22 * w22)
        # The squares of the inverse: two times the cubes, and the product with itself.
        trace2 <- trace2 - 2 * (i11 * c11 + 2 * i12 * c12 + i22 * c22)
        h11 <- i11 * w11 + i12 * w12
        h12 <- i11 * w12 + i12 * w22
        h21 <- i12 * w11 + i22 * w12
        h22 <- i12 * w12 + i22 * w22
        trace2 <- trace2 + h11 * h11 + 2 * h12 * h21 + h22 * h22
        for (j in seq_len(q)) {
          k1 <- 0
          k2 <- 0
          for (k in lo:hi) {
            k1 <- k1 + a[k] * sq[k] * Z[k, j]
            k2 <- k2 + a[k] * t * Z[k, j]
          }
          x1 <- i11 * k1 + i12 * k2
          x2 <- i12 * k1 + i22 * k2
          for (k in lo:hi) S[k, j] <- a[k] * (Z[k, j] - sq[k] * x1 - t * x2)
        }
      }
      for (j in seq_len(p)) {
        z <- 0
        for (i in seq_len(studies)) if (i != drop[s]) for (k in first[i]:(first[i] + size[i] - 1L)) z <- z + Z[k, j] * S[k, p + 1L]
        xy[j] <- z
        for (l in seq_len(j)) {
          z <- 0
          for (i in seq_len(studies)) if (i != drop[s]) for (k in first[i]:(first[i] + size[i] - 1L)) z <- z + Z[k, j] * S[k, l]
          U[j, l] <- z
        }
      }
      ldx <- 0
      for (j in seq_len(p)) for (l in seq_len(j)) {
        z <- U[j, l]
        for (i in seq_len(l - 1L)) z <- z - U[j, i] * U[l, i]
        if (j == l) {
          if (!(z > 1e-13 * U[j, j])) {
            bad <- 1L
            z <- 1
          }
          ldx <- ldx + log(z)
          U[j, j] <- sqrt(z)
        } else U[j, l] <- z / U[l, l]
      }
      if (bad == 1L) break
      for (l in seq_len(p)) {
        for (j in seq_len(p)) D[j, l] <- 0
        D[l, l] <- 1 / U[l, l]
        if (l < p) for (j in (l + 1L):p) {
          z <- 0
          for (i in l:(j - 1L)) z <- z - U[j, i] * D[i, l]
          D[j, l] <- z / U[j, j]
        }
      }
      for (j in seq_len(p)) for (l in seq_len(j)) {
        z <- 0
        for (i in j:p) z <- z + D[i, j] * D[i, l]
        C[j, l] <- z
        C[l, j] <- z
      }
      for (j in seq_len(p)) {
        z <- 0
        for (l in seq_len(p)) z <- z + C[j, l] * xy[l]
        b[j] <- z
      }
      # e = P y.
      rss <- 0
      se2 <- 0
      for (i in seq_len(studies)) if (i != drop[s]) for (k in first[i]:(first[i] + size[i] - 1L)) {
        z <- S[k, p + 1L]
        for (j in seq_len(p)) z <- z - S[k, j] * b[j]
        e[k] <- z
        rss <- rss + z * Z[k, p + 1L]
        se2 <- se2 + z * z
      }
      lik <- -0.5 * (ld + rss)
      if (reml == 1L) lik <- lik - 0.5 * ldx
      if (mode == 1L) {
        if (lik > best) {
          best <- lik
          tau <- nt
          omega <- nw
        }
        cell <- cell + 1L
        if (cell > 15L || two == 1L && cell > 3L) {
          mode <- 2L
          nt <- tau
          nw <- omega
          best <- -1e300
        }
        next
      }
      if (mode == 3L) break
      if (lik < best - 1e-13 * (1 + abs(best)) && half < 40L) {
        st <- st / 2
        sw <- sw / 2
        nt <- tau + st
        nw <- omega + sw
        half <- half + 1L
        next
      }
      # Near the maximum only the derivatives tell where it is: see the first kernel.
      if (lik > best) best <- lik
      tau <- nt
      omega <- nw
      steps <- steps + 1L
      move <- (abs(st) + abs(sw)) / (tau + omega + s2)
      if (steps > 1L && (move <= tol || move < 1e-6 && 2 * move >= last) || steps > 100L) break
      last <- move
      half <- 0L
      # ---- First and second derivatives ----
      for (j in seq_len(p)) {
        qt[j] <- 0
        qw[j] <- 0
        for (l in seq_len(p)) {
          Gt[j, l] <- 0
          Gw[j, l] <- 0
          Kt[j, l] <- 0
          Kx[j, l] <- 0
          Kw[j, l] <- 0
        }
      }
      dt <- 0
      tt <- 0
      ttt <- 0
      ttw <- 0
      htt <- 0
      htw <- 0
      hww <- 0
      for (i in seq_len(studies)) if (i != drop[s]) {
        lo <- first[i]
        hi <- first[i] + size[i] - 1L
        # The inverse once more, on S X and on e.
        m11 <- 1
        m12 <- 0
        m22 <- 1
        for (k in lo:hi) {
          m11 <- m11 + a[k] * sq[k] * sq[k]
          m12 <- m12 + a[k] * sq[k] * t
          m22 <- m22 + a[k] * t * t
        }
        det <- m11 * m22 - m12 * m12
        for (j in seq_len(p + 1L)) {
          k1 <- 0
          k2 <- 0
          for (k in lo:hi) {
            z <- e[k]
            if (j <= p) z <- S[k, j]
            k1 <- k1 + a[k] * sq[k] * z
            k2 <- k2 + a[k] * t * z
          }
          x1 <- (m22 * k1 - m12 * k2) / det
          x2 <- (m11 * k2 - m12 * k1) / det
          for (k in lo:hi) {
            z <- e[k]
            if (j <= p) z <- S[k, j]
            F[k, j] <- a[k] * (z - sq[k] * x1 - t * x2)
          }
        }
        # Sums of e and of the last column of S over the study, and its products.
        se <- 0
        su <- 0
        suu <- 0
        ue <- 0
        for (k in lo:hi) {
          se <- se + e[k]
          su <- su + S[k, q]
          suu <- suu + S[k, q] * S[k, q]
          ue <- ue + S[k, q] * e[k]
          hww <- hww + e[k] * F[k, p + 1L]
        }
        dt <- dt + se * se
        tt <- tt + su
        ttt <- ttt + su * su
        ttw <- ttw + suu
        htt <- htt + se * se * su
        htw <- htw + se * ue
        for (j in seq_len(p)) {
          z <- 0
          x1 <- 0
          for (k in lo:hi) {
            z <- z + S[k, j]
            x1 <- x1 + S[k, j] * e[k]
          }
          g[i, j] <- z
          qt[j] <- qt[j] + z * se
          qw[j] <- qw[j] + x1
        }
        for (j in seq_len(p)) {
          x2 <- 0
          for (k in lo:hi) x2 <- x2 + S[k, q] * S[k, j]
          for (l in seq_len(p)) {
            Gt[j, l] <- Gt[j, l] + g[i, j] * g[i, l]
            Kt[j, l] <- Kt[j, l] + g[i, j] * g[i, l] * su
            Kx[j, l] <- Kx[j, l] + x2 * g[i, l]
            z <- 0
            x1 <- 0
            for (k in lo:hi) {
              z <- z + S[k, j] * S[k, l]
              x1 <- x1 + S[k, j] * F[k, l]
            }
            Gw[j, l] <- Gw[j, l] + z
            Kw[j, l] <- Kw[j, l] + x1
          }
        }
      }
      # y'P G P G P y, less what the coefficients take.
      for (j in seq_len(p)) for (l in seq_len(p)) {
        htt <- htt - qt[j] * C[j, l] * qt[l]
        htw <- htw - qt[j] * C[j, l] * qw[l]
        hww <- hww - qw[j] * C[j, l] * qw[l]
      }
      # Traces of P G and of P G P G.
      gt <- tt
      gw <- trace
      ett <- ttt
      etw <- ttw
      eww <- trace2
      if (reml == 1L) {
        for (j in seq_len(p)) for (l in seq_len(p)) {
          gt <- gt - C[j, l] * Gt[l, j]
          gw <- gw - C[j, l] * Gw[l, j]
          ett <- ett - 2 * C[j, l] * Kt[l, j]
          etw <- etw - 2 * C[j, l] * Kx[l, j]
          eww <- eww - 2 * C[j, l] * Kw[l, j]
          x1 <- 0
          x2 <- 0
          for (i in seq_len(p)) {
            x1 <- x1 + C[j, i] * Gt[i, l]
            x2 <- x2 + C[j, i] * Gw[i, l]
          }
          D[j, l] <- x1
          U[j, l] <- x2
        }
        for (j in seq_len(p)) for (l in seq_len(p)) {
          ett <- ett + D[j, l] * D[l, j]
          etw <- etw + D[j, l] * U[l, j]
          eww <- eww + U[j, l] * U[l, j]
        }
      }
      dt <- 0.5 * (dt - gt)
      dw <- 0.5 * (se2 - gw)
      htt <- htt - 0.5 * ett
      htw <- htw - 0.5 * etw
      hww <- hww - 0.5 * eww
      # Where the likelihood is not concave: the expected second derivatives.
      if (!(htt > 0.05 * ett) || two == 2L && (!(hww > 0.05 * eww) || !(htt * hww - htw * htw > 0.01 * htt * hww))) {
        htt <- 0.5 * ett
        htw <- 0.5 * etw
        hww <- 0.5 * eww
      }
      free1 <- !(tau <= 0 && dt <= 0)
      free2 <- two == 2L && !(omega <= 0 && dw <= 0)
      st <- 0
      sw <- 0
      if (free1 && free2) {
        det <- htt * hww - htw * htw
        if (det > 1e-10 * htt * hww) {
          st <- (hww * dt - htw * dw) / det
          sw <- (htt * dw - htw * dt) / det
        } else st <- dt / htt
        # A step out of the region: along the border.
        if (tau + st < 0 && tau <= 0) {
          st <- 0
          sw <- dw / hww
        } else if (omega + sw < 0 && omega <= 0) {
          sw <- 0
          st <- dt / htt
        }
      } else if (free1) {
        st <- dt / htt
      } else if (free2) {
        sw <- dw / hww
      } else break
      z <- 1
      if (tau + st < 0) z <- -tau / st
      if (omega + z * sw < 0) z <- -omega / sw
      if (z < 1) {
        # The one that reaches zero stays there, the other goes its whole way.
        if (tau + st < 0) st <- -tau
        if (omega + sw < 0) sw <- -omega
      }
      nt <- tau + st
      nw <- omega + sw
      if (nt < 0) nt <- 0
      if (nw < 0) nw <- 0
    }
    if (bad == 1L) {
      for (j in seq_len(ncol(out))) out[s, j] <- NaN
    } else {
      out[s, 1L] <- lik
      out[s, 2L] <- nt
      out[s, 3L] <- nw
      out[s, 4L] <- steps
      out[s, 5L] <- rss / (m - p)
      for (j in seq_len(p)) {
        out[s, 5L + j] <- b[j]
        for (l in seq_len(p)) out[s, 5L + p + (l - 1L) * p + j] <- C[j, l]
      }
    }
  }
  out
}

# ---- One effect per study ------------------------------------------------------------------

# y = X b + u + e with known variances v of e and the variance tau2 of u: the restricted
# likelihood at its maximum over tau2 >= 0 for each column of Y, or with each value of
# `tau2`, or without each study `drop`, or for each set of studies (`use`: a column of zeros
# and ones for each). All of them are calculated together, column by column.
#
# The search starts at the best of 21 values of tau2 and takes steps of Newton's method,
# which never leave the interval that has the maximum. It ends when a step is smaller than
# `tol` times tau2 + a typical sampling variance, or when the steps shrink no more: near its
# maximum the likelihood is flat, and only the derivative tells where that is. `only` gives
# tau2 alone.
aw_meta_run <- function(Y, v, X, tau2 = numeric(), drop = 0L, use = NULL, tol = 1e-12, only = FALSE) {
  Y <- unname(as.matrix(Y))
  v <- as.numeric(v)
  n <- length(v)
  p <- ncol(X)
  sets <- max(ncol(Y), length(tau2), length(drop), ncol(use))
  o <- aw_meta_basis(X)
  Q <- o$Q
  if (any(drop > 0L)) {
    use <- matrix(1, n, sets)
    use[cbind(drop, seq_len(sets))[drop > 0L, , drop = FALSE]] <- 0
  }
  m <- if (is.null(use)) n else colSums(use)
  # The products of two regressors: the pairs of their numbers are the rows of `pairs`.
  pairs <- which(lower.tri(diag(p), diag = TRUE), arr.ind = TRUE)
  xx <- Q[, pairs[, 1L], drop = FALSE] * Q[, pairs[, 2L], drop = FALSE]
  twice <- ifelse(pairs[, 1L] == pairs[, 2L], 1, 2)
  at <- matrix(0L, p, p)
  at[pairs] <- at[pairs[, 2:1, drop = FALSE]] <- seq_len(nrow(pairs))
  # The inverses of many matrices X'WX (rows of U) and their log-determinants.
  invert <- function(U) {
    if (!p) return(list(C = U, ld = 0))
    A <- lapply(seq_len(ncol(U)), function(i) U[, i])
    ld <- 0
    for (k in seq_len(p)) {
      d <- A[[at[k, k]]]
      d[!(d > 1e-13 * U[, at[k, k]])] <- NaN
      ld <- ld + log(d)
      row <- lapply(seq_len(p), function(i) A[[at[i, k]]])
      for (i in seq_len(nrow(pairs))) {
        a <- pairs[i, 1L]
        b <- pairs[i, 2L]
        A[[i]] <- if (a == k && b == k) -1 / d else if (a == k) row[[b]] / d else if (b == k) row[[a]] / d else A[[i]] - row[[a]] * row[[b]] / d
      }
    }
    list(C = -matrix(unlist(A), ncol = ncol(U)), ld = ld)
  }
  # C x for each row of x.
  times <- function(C, x) {
    out <- x
    for (i in seq_len(p)) {
      now <- 0
      for (j in seq_len(p)) now <- now + C[, at[i, j]] * x[, j]
      out[, i] <- now
    }
    out
  }
  # Shifts of y by X b change nothing in the search.
  one <- ncol(Y) == 1L
  pick <- function(M, j) if (is.null(M) || length(j) == ncol(M)) M else M[, j, drop = FALSE]
  look <- function(t, j, steep) {
    w <- 1 / (v + rep(t, each = n))
    dim(w) <- c(n, length(t))
    if (!is.null(use)) w <- w * pick(use, j)
    y <- if (one) Y[, 1L] else pick(Y, j)
    i <- invert(crossprod(w, xx))
    b <- times(i$C, crossprod(w * y, Q))
    r <- if (p) y - tcrossprod(Q, b) else y
    e <- w * r
    if (!steep) {
      ld <- if (is.null(use)) -colSums(log(w)) else colSums(log(v + rep(t, each = n)) * use)
      rss <- colSums(e * r)
      return(list(b = b, C = i$C, rss = rss, loglik = -0.5 * (ld + i$ld + rss)))
    }
    w2 <- w * w
    e2 <- e * e
    # The two derivatives of the likelihood, and the second one that is expected.
    A2 <- crossprod(w2, xx)
    A3 <- crossprod(w2 * w, xx)
    xe <- crossprod(w * e, Q)
    D <- vector("list", p * p)
    trace <- 0
    for (a in seq_len(p)) for (c in seq_len(p)) {
      now <- 0
      for (l in seq_len(p)) now <- now + i$C[, at[a, l]] * A2[, at[l, c]]
      D[[(c - 1L) * p + a]] <- now
    }
    for (a in seq_len(p)) for (c in seq_len(p)) trace <- trace + D[[(c - 1L) * p + a]] * D[[(a - 1L) * p + c]]
    slope <- colSums(e2) - colSums(w) + drop((i$C * A2) %*% twice)
    expected <- colSums(w2) - 2 * drop((i$C * A3) %*% twice) + trace
    curve <- 2 * (colSums(w * e2) - rowSums(times(i$C, xe) * xe)) - expected
    # Where the likelihood is not concave: the expected second derivative.
    list(slope = slope, step = slope / ifelse(curve > 0.05 * expected, curve, expected))
  }
  if (length(tau2)) t <- rep_len(as.numeric(tau2), sets)
  else {
    s2 <- n / sum(1 / v)
    g <- c(0, exp(seq(log(0.03), log(3000), length.out = 20L))) * s2
    # Shifts of y by X b change nothing here, but keep the digits.
    Y0 <- if (p) Y - Q %*% crossprod(Q, Y) else Y
    if (!is.null(use)) Y0 <- (if (one) Y0[, 1L] else Y0) * use
    Y2 <- Y0 * Y0
    if (is.null(use)) {
      W <- 1 / outer(g, v, "+")
      lik <- t(rowSums(log(W)) - W %*% Y2)
      if (p) for (k in seq_along(g)) {
        i <- invert(crossprod(W[k, ], xx))
        xy <- crossprod(Y0, W[k, ] * Q)
        lik[, k] <- lik[, k] - i$ld + rowSums(times(i$C, xy) * xy)
      }
    } else lik <- vapply(g, function(g) {
      w <- 1 / (v + g)
      i <- invert(crossprod(use, w * xx))
      xy <- crossprod(Y0, w * Q)
      drop(crossprod(use, log(w)) - crossprod(Y2, w)) - i$ld + rowSums(times(i$C, xy) * xy)
    }, numeric(sets))
    dim(lik) <- c(sets, length(g))
    none <- anyNA(lik)
    if (none) lik[is.na(lik)] <- -Inf
    top <- max.col(lik, "first")
    t <- g[top]
    all <- seq_len(sets)
    if (!p && is.null(use)) {
      # The top of the cubic curve through two values with their slopes, over log(tau2), or
      # over tau2 next to zero.
      slope <- (W * W) %*% Y2 - rowSums(W)
      up <- slope[cbind(top, all)] > 0 & top < length(g)
      a <- ifelse(up, top, pmax(1L, top - 1L))
      b <- pmin(length(g), a + 1L)
      by <- c(g[2L], rep(log(g[3L] / g[2L]), length(g)))[a]
      s0 <- slope[cbind(a, all)] * ifelse(a > 1L, g[a], 1)
      s1 <- slope[cbind(b, all)] * ifelse(a > 1L, g[b], 1)
      rise <- (lik[cbind(all, b)] - lik[cbind(all, a)]) / by
      q <- 6 * rise - 4 * s0 - 2 * s1
      r <- 3 * (s0 + s1) - 6 * rise
      move <- 2 * s0 / (sqrt(pmax(0, q * q - 4 * r * s0)) - q)
      i <- which(s0 > 0 & s1 < 0 & is.finite(move) & move > 0 & move < 1)
      t[i] <- ifelse(a > 1L, g[a] * exp(move * by), move * by)[i]
    } else {
      # The top of a parabola through the best value and its neighbours.
      i <- which(top > 2L & top < length(g))
      a <- lik[cbind(i, top[i] - 1L)]
      b <- lik[cbind(i, top[i])]
      c <- lik[cbind(i, top[i] + 1L)]
      move <- 0.5 * (a - c) / (a - 2 * b + c)
      t[i] <- t[i] * (g[3L] / g[2L])^ifelse(is.finite(move), pmin(0.5, pmax(-0.5, move)), 0)
    }
    lo <- g[pmax(top - 1L, 1L)]
    hi <- c(g, Inf)[top + 1L]
    last <- rep(Inf, sets)
    live <- if (none) which(rowSums(is.finite(lik)) > 0L) else all
    for (step in 1:100) {
      if (!length(live)) break
      now <- t[live]
      r <- look(now, live, TRUE)
      up <- r$slope > 0
      up[is.na(up)] <- FALSE
      lo[live[up]] <- now[up]
      hi[live[!up]] <- now[!up]
      a <- lo[live]
      b <- hi[live]
      new <- now + r$step
      # Steps out of the interval: its middle. Zero can be the maximum.
      out <- !is.finite(new) | new < a | new > b
      if (any(out)) new[out] <- ifelse(a[out] == 0 & !up[out] & now[out] > 0, 0, ifelse(is.finite(b[out]), (a[out] + b[out]) / 2, 4 * a[out] + s2))
      new[now == 0 & !up] <- 0
      t[live] <- new
      size <- abs(new - now) / (now + s2)
      on <- size > tol & !(size < 1e-6 & 2 * size >= last[live])
      last[live] <- size
      live <- live[on]
    }
  }
  if (only) return(t)
  r <- look(t, seq_len(sets), FALSE)
  full <- as.vector(at)
  list(loglik = r$loglik, tau2 = ifelse(is.nan(r$loglik), NaN, t), scale = r$rss / (m - p), b = r$b %*% o$b, C = r$C[, full, drop = FALSE] %*% o$C)
}

# Orthonormal regressors keep all digits whatever the scale of the moderators is; `b` and `C`
# turn coefficients and their covariances (rows) back into those of the original regressors.
aw_meta_basis <- function(X) {
  p <- ncol(X)
  if (!p) return(list(Q = matrix(0, nrow(X), 0L), b = matrix(0, 0L, 0L), C = matrix(0, 0L, 0L)))
  o <- qr(X, LAPACK = FALSE)
  if (o$rank < p) stop("The moderators cannot be told apart: one of them follows from the others.", call. = FALSE)
  back <- t(backsolve(qr.R(o), diag(p)))
  list(Q = unname(qr.Q(o)), b = unname(back), C = unname(back %x% back))
}

# A typical sampling variance (Higgins and Thompson, 2002).
aw_meta_typical <- function(v, X) {
  leverage <- rowSums(qr.Q(qr(X / sqrt(v), tol = 0))^2)
  (length(v) - ncol(X)) / sum((1 - leverage) / v)
}

# tau2 of DerSimonian and Laird for each column of Y.
aw_meta_dl <- function(Y, v, X) {
  Y <- as.matrix(Y)
  df <- length(v) - ncol(X)
  Q <- aw_meta_run(Y, v, X, tau2 = numeric(ncol(Y)))$scale * df
  s2 <- aw_meta_typical(v, X)
  pmax(0, (Q / df - 1) * s2)
}

# Estimates and t values (Hartung and Knapp) of the combinations in the columns of L, for
# each column of Y, or for each of the given values `tau2`. The standard errors are never
# smaller than the sampling variances alone make them (`least = 1`): otherwise a few effects
# that are alike by chance would give limits of nearly no width. With a given tau2 only the
# mean square says how much the effects vary, so there it counts in full.
aw_meta_t <- function(Y, v, X, L, tau2 = numeric(), least = if (length(tau2)) 0 else 1) {
  r <- aw_meta_run(Y, v, X, tau2 = tau2)
  scale <- pmax(least, r$scale)
  est <- r$b %*% L
  se <- sqrt(scale * r$C %*% vapply(seq_len(ncol(L)), function(j) as.numeric(outer(L[, j], L[, j])), numeric(ncol(X)^2)))
  # Zero without any variation is zero, not 0 / 0.
  t <- est / se
  list(estimate = est, se = se, t = ifelse(is.nan(t), 0, t), tau2 = r$tau2, scale = scale)
}

# b' C^-1 b for each row, by the decomposition C = U D U' of all rows at once. Without any
# variance in a direction the result is infinite, or this direction does not count if b is
# zero there.
aw_meta_quad <- function(b, C, p, j, tol = 0) {
  m <- length(j)
  at <- function(a, c) C[, (j[c] - 1L) * p + j[a]]
  U <- array(0, c(nrow(b), m, m))
  d <- z <- size <- matrix(0, nrow(b), m)
  for (a in seq_len(m)) {
    z[, a] <- b[, a]
    size[, a] <- abs(b[, a])
    d[, a] <- at(a, a)
    for (i in seq_len(a - 1L)) {
      z[, a] <- z[, a] - U[, a, i] * z[, i]
      size[, a] <- size[, a] + abs(U[, a, i] * z[, i])
      d[, a] <- d[, a] - U[, a, i]^2 * d[, i]
    }
    none <- d[, a] <= tol * at(a, a)
    d[none, a] <- 0
    for (c in seq_len(m - a) + a) {
      s <- at(c, a)
      for (i in seq_len(a - 1L)) s <- s - U[, c, i] * U[, a, i] * d[, i]
      U[, c, a] <- ifelse(none, 0, s / d[, a])
    }
  }
  part <- z^2 / d
  part[d == 0] <- ifelse(abs(z) <= 1e-10 * size, 0, Inf)[d == 0]
  rowSums(part)
}

# ---- Heterogeneity ------------------------------------------------------------------

# Cochran's Q with the weights 1 / (v + tau2). For the true tau2 it has a chi-squared
# distribution, which gives exact limits for tau2 (Viechtbauer, 2007).
aw_meta_q <- function(y, v, X, tau2) aw_meta_run(y, v, X, tau2 = tau2)$scale * (length(v) - ncol(X))

# The tau2 at which Q has the given values: 0 where it is smaller even at 0.
aw_meta_solve <- function(y, v, X, value) {
  s2 <- aw_meta_typical(v, X)
  g <- c(0, exp(seq(log(1e-6), log(1e8), length.out = 1000L))) * s2
  Q <- aw_meta_q(y, v, X, g)
  ok <- c(TRUE, diff(Q) < 0)
  # Effects without any difference.
  if (sum(ok) < 2L) return(numeric(length(value)))
  lo <- stats::approx(rev(Q[ok]), rev(g[ok]), value, rule = 2, ties = "ordered")$y
  zero <- value >= Q[1L]
  # Steps of the secant method on 1 / Q, which is nearly linear in tau2.
  a <- pmax(lo * (1 - 1e-3), 0)
  b <- lo * (1 + 1e-3)
  for (i in 1:40) {
    if (all(zero | abs(b - a) <= 1e-13 * b)) break
    fa <- 1 / aw_meta_q(y, v, X, a) - 1 / value
    fb <- 1 / aw_meta_q(y, v, X, b) - 1 / value
    now <- ifelse(abs(fb - fa) > 0, b - fb * (b - a) / (fb - fa), b)
    a <- b
    b <- pmax(now, 0)
  }
  ifelse(zero, 0, b)
}

# ---- Several effects per study --------------------------------------------------------------

aw_meta_native2 <- function() {
  if (is.null(aw_state$meta2)) aw_state$meta2 <- aw_compile(aw_meta_kernel2, name = "aw_meta2")
  aw_state$meta2
}

# The same for the data `d`, whose rows are sorted by study. `at` fixes tau2 (between
# studies) and omega2 (within them), one row for each result.
aw_meta_run2 <- function(Y, d, X, at = matrix(0, 0L, 2L), drop = 0L, rho = d$rho, reml = TRUE, tol = 1e-12) {
  Y <- unname(as.matrix(Y))
  sets <- max(ncol(Y), nrow(at), length(drop))
  p <- ncol(X)
  o <- aw_meta_basis(X)
  first <- which(!duplicated(d$study))
  size <- diff(c(first, length(d$study) + 1L))
  if (nrow(at)) at <- unname(at)[rep_len(seq_len(nrow(at)), sets), , drop = FALSE]
  r <- aw_meta_native2()(Y, as.numeric(d$v), o$Q, first, as.integer(size), as.numeric(rho), rep_len(as.integer(drop), sets), 2L, at, as.integer(reml), tol)
  list(loglik = r[, 1L], tau2 = r[, 2L], omega2 = r[, 3L], scale = r[, 5L], b = r[, 5L + seq_len(p), drop = FALSE] %*% o$b,
       C = r[, 5L + p + seq_len(p * p), drop = FALSE] %*% o$C)
}

# 1'S^-1 r for each study (rows) and each column of r, where S is the covariance matrix of the
# effects of a study.
aw_meta_scores <- function(r, d, tau2, omega2, rho = d$rho) {
  add <- function(M) rowsum(M, d$study, reorder = FALSE)
  s <- sqrt(rho * d$v)
  a <- 1 / outer((1 - rho) * d$v, omega2, "+")
  t <- rep(sqrt(tau2), each = d$K)
  A <- add(a)
  B <- add(a * s)
  m11 <- 1 + add(a * s^2)
  m12 <- B * t
  m22 <- 1 + A * t^2
  base <- add(a * r)
  k1 <- add(a * s * r)
  k2 <- base * t
  unname(base - (B * (m22 * k1 - m12 * k2) + A * t * (m11 * k2 - m12 * k1)) / (m11 * m22 - m12^2))
}

# ---- The largest critical value -----------------------------------------------------------

# The distribution of the t values when nothing is there depends on the heterogeneity, which
# nobody knows. Data sets are simulated for many possible variances of the effects, and the
# p-value is the largest of all, so that it is right whatever the heterogeneity is. Variances
# that do not fit the data do not count: 2% of the error probability is used to exclude them,
# by Q (Berger and Boos, 1994). With studies of equal size it is just the t distribution.
#
# `ways` are the possible variances, in the columns of `true`. Each column stands for all
# variances up to those of the column `up` (none: there is no limit) and from those of the
# column `down` on (none: there are no smaller ones). For one effect per study: tau2 from
# zero to 200 typical sampling variances.
aw_meta_ways <- function(v, X, points = 14L) {
  list(true = outer(v, (exp(seq(0, log(601), length.out = points)) - 1) / 3 * aw_meta_typical(v, X), "+"), up = c(seq_len(points)[-1L], NA), down = c(NA, seq_len(points)[-1L]))
}

# The number of simulated data sets: `enough` of the `B` that are allowed, but at least
# twenty beyond the limits of this level.
aw_meta_sets <- function(B, level, enough) as.integer(min(B, max(enough, ceiling(20 / aw_its_alpha(level)))))

# How well the variances of each column fit the effects y: a p-value from Q.
aw_meta_fits <- function(y, X, ways) {
  Q <- vapply(seq_len(ncol(ways$true)), function(i) sum(stats::.lm.fit(X / sqrt(ways$true[, i]), y / sqrt(ways$true[, i]))$residuals^2), 0)
  df <- length(y) - ncol(X)
  small <- stats::pchisq(Q, df, lower.tail = FALSE)[ways$up]
  large <- stats::pchisq(Q, df)[ways$down]
  pmin(1, 2 * pmin(ifelse(is.na(ways$up), 1, small), ifelse(is.na(ways$down), 1, large)))
}

# The absolute t values of the combinations L, and F values for the coefficients `joint`, in
# `B` simulated data sets for each column of `ways`, all from the same random numbers. This
# needs only the variances v and the regressors X; with the effects `y`, columns that do not
# fit them at all are left out.
#
# In the directions that are free of the regressors and in which the sampling errors are
# independent (`N`), a data set is a meta-analysis without regressors, so that the search for
# its tau2 costs little; the coefficients follow from its result.
aw_meta_draws <- function(v, X, L, joint = integer(), B = 4999L, ways = NULL, y = NULL, level = 0.95) {
  n <- length(v)
  p <- ncol(X)
  m <- n - p
  out <- list(X = X, df = m, joint = length(joint))
  if (is.null(ways)) ways <- aw_meta_ways(v, X)
  if (all(apply(cbind(v, ways$true), 2L, function(x) max(x) <= min(x) * (1 + 1e-9)))) return(out)
  # Many studies need fewer data sets: their t values nearly have a t distribution.
  B <- aw_meta_sets(B, level, max(999L, 400000L %/% n))
  E <- matrix(stats::rnorm(n * B), n)
  use <- if (is.null(y)) rep(TRUE, ncol(ways$true)) else aw_meta_fits(y, X, ways) > 0.02 / (B + 1)
  o <- qr(X, LAPACK = FALSE)
  R <- qr.R(o)
  Q <- qr.Q(o, complete = TRUE)
  A <- Q[, seq_len(p), drop = FALSE]
  N <- Q[, p + seq_len(m), drop = FALSE]
  s <- svd(sqrt(v) * N, nu = 0L)
  N <- N %*% s$v
  l <- s$d^2
  G <- crossprod(A * v, N)
  i <- rep(seq_len(p), p)
  j <- rep(seq_len(p), each = p)
  GG <- G[i, , drop = FALSE] * G[j, , drop = FALSE]
  M <- backsolve(R, L, transpose = TRUE)
  MM <- t(M[i, , drop = FALSE] * M[j, , drop = FALSE])
  back <- t(backsolve(R, diag(p)))
  known <- function(t) ifelse(is.nan(t), 0, t)
  out$ways <- ways
  out$draws <- vector("list", ncol(ways$true))
  use <- which(use)
  # Columns with little data are calculated together.
  for (w in split(use, (seq_along(use) - 1L) %/% max(1L, 300000L %/% (m * B)))) {
    sd <- sqrt(ways$true[, w, drop = FALSE])
    turn <- function(M) matrix(vapply(seq_along(w), function(k) t(M * sd[, k]) %*% E, matrix(0, ncol(M), B)), ncol(M))
    z <- turn(N)
    tau2 <- aw_meta_run(z, l, matrix(0, m, 0L), tol = 1e-3, only = TRUE)
    h <- 1 / (l + rep(tau2, each = m))
    dim(h) <- dim(z)
    zh <- z * h
    b <- turn(A) - G %*% zh
    C <- as.vector(crossprod(A * sqrt(v))) + outer(as.numeric(i == j), tau2) - GG %*% h
    scale <- pmax(1, colSums(z * zh) / m)
    t <- known(t(abs(crossprod(M, b)) / sqrt(rep(scale, each = ncol(M)) * (MM %*% C))))
    F <- if (length(joint)) known(aw_meta_quad(crossprod(b, back)[, joint, drop = FALSE], crossprod(C, back %x% back), p, joint) / (scale * length(joint)))
    for (k in seq_along(w)) {
      rows <- (k - 1L) * B + seq_len(B)
      out$draws[[w[k]]] <- list(t = t[rows, , drop = FALSE], F = F[rows])
    }
  }
  out
}

# p-values of t and F values, and the limits for t, for the effects y.
aw_meta_worst <- function(s, y, level = 0.95) {
  df <- s$df
  if (is.null(s$draws)) {
    return(list(p = function(t, j = 1L) 2 * stats::pt(-abs(t), df), limit = function(j = 1L) stats::qt((1 + level) / 2, df), joint = function(f) stats::pf(f, s$joint, df, lower.tail = FALSE)))
  }
  share <- 0.02
  alpha <- aw_its_alpha(level)
  fits <- aw_meta_fits(y, s$X, s$ways)
  done <- !vapply(s$draws, is.null, NA)
  most <- function(t, get) min(1, max(pmin(fits[done] / share, vapply(s$draws[done], function(d) aw_its_p(get(d), t), 0) / (1 - share))))
  list(p = function(t, j = 1L) vapply(abs(t), most, 0, get = function(d) d$t[, j]),
       limit = function(j = 1L) max(vapply(s$draws[done & fits >= share * alpha], function(d) aw_its_limit(d$t[, j], 1 - (1 - share) * alpha), 0)),
       joint = function(f) most(f, function(d) d$F))
}

# With few studies, and for moderators that are the same for all effects of a study, the
# effects of each study are averaged; those with large sampling variances count less. The
# variance of an average depends on tau2, omega2 and the correlation of the sampling errors:
# `ways` has the possible ones.
aw_meta_average <- function(d) {
  add <- function(x) as.numeric(rowsum(x, d$study, reorder = FALSE))
  w <- 1 / (d$v + 1 / mean(1 / d$v))
  w <- w / add(w)[d$study]
  s1 <- add(w^2 * d$v)
  s2 <- add(w * sqrt(d$v))^2
  out <- d
  first <- !duplicated(d$study)
  out$y <- add(w * d$y)
  out$v <- d$rho * s2 + (1 - d$rho) * s1
  out$X <- d$X[first, , drop = FALSE]
  out$size <- add(w * d$size)
  out$study <- seq_len(d$K)
  out$label <- d$label[first]
  out$n <- d$K
  out$several <- NULL
  s <- aw_meta_typical(out$v, out$X)
  tau2 <- c(0, 0.4, 1.5, 5, 15, 50, 200) * s
  omega2 <- c(0, 1, 3, 10, 40, 200) * s
  a <- length(tau2)
  b <- length(omega2)
  at <- expand.grid(i = seq_len(a), j = seq_len(b), rho = 0:1)
  out$ways <- list(true = vapply(seq_len(nrow(at)), function(k) tau2[at$i[k]] + omega2[at$j[k]] * add(w^2) + if (at$rho[k]) s2 else s1, numeric(d$K)),
                   up = ifelse(at$i == a | at$j == b, NA, at$i + 1L + a * at$j + a * b), down = ifelse(at$i == 1L & at$j == 1L, NA, at$i + a * (at$j - 1L)))
  out
}

# ---- Without the normal distribution -----------------------------------------------------

# If the true effects lie symmetrically around their mean, each deviation from the right
# mean could as well have had the other sign. All combinations of signs (up to 13 studies;
# more: `B` of them) give an exact test, whatever the heterogeneity (Follmann and Proschan,
# 1999), also when a study has several effects, whatever their correlation; and all means
# that it does not reject give the limits.
#
# The p-values of several means, or without the studies `drop`, or with the values `tau2`
# in the weights.
#
# A p-value is never smaller than that of the common effect model, which knows only the
# sampling errors: effects that are alike by chance would otherwise give too narrow limits.
aw_meta_flip <- function(d, S, mean = 0, drop = 0L, tau2 = NULL) {
  r <- outer(d$y, mean, "-")
  none <- matrix(0, d$n, 0L)
  s <- if (is.null(d$several)) {
    if (is.null(tau2)) tau2 <- aw_meta_run(r, d$v, none, drop = drop)$tau2
    as.vector(r) / outer(d$v, tau2, "+")
  } else {
    at <- if (is.null(tau2)) aw_meta_run2(r, d, none, drop = drop) else tau2
    aw_meta_scores(r[, rep_len(seq_len(ncol(r)), length(at$tau2)), drop = FALSE], d, at$tau2, at$omega2)
  }
  if (any(drop > 0L)) s[cbind(drop, seq_along(drop))] <- 0
  t <- abs(S %*% s)
  p <- colMeans(t >= rep(t[1L, ] * (1 - 1e-10), each = nrow(t)))
  one <- matrix(1, d$n, 1L)
  c0 <- if (is.null(d$several)) aw_meta_run(d$y, d$v, one, tau2 = numeric(length(drop)), drop = drop) else aw_meta_run2(d$y, d, one, at = matrix(0, length(drop), 2L), drop = drop)
  pmax(p, 2 * stats::pnorm(-abs(c0$b[, 1L] - mean) / sqrt(c0$C[, 1L])))
}

# All combinations of signs with a plus for the first study, or `B` random ones after the
# combination without a change.
aw_meta_signs <- function(k, B) if (k <= 13L) unname(as.matrix(expand.grid(c(list(1), rep(list(c(1, -1)), k - 1L))))) else rbind(1, matrix(sample(c(1, -1), B * k, TRUE), B))

# The p-value of zero and the limits: all values that `test` does not reject. `center` and
# `step` say where to search, up to 14 steps away and at `far` times that distance. When the
# p-value falls and rises again beyond zero, the largest one counts, so that the limits
# exclude zero exactly when p < 1 - level.
aw_meta_invert <- function(test, center, step, level = 0.95, limits = TRUE, points = 141L, far = numeric()) {
  alpha <- aw_its_alpha(level) * (1 - 1e-9)
  away <- step * c(seq(0, 14, length.out = points), 14 * far)
  # Zero is one of the values.
  grid <- function(sign) sign * sort(unique(sign * c(center + sign * away, if (sign * center < 0) 0)))
  zero <- 1
  if (center != 0) {
    g <- grid(-sign(center))
    zero <- max(test(g[-sign(center) * g >= 0]))
  }
  if (!limits) return(c(p.value = zero))
  side <- function(sign) {
    g <- grid(sign)
    last <- max(which(test(g) >= alpha), 1L)
    if (last == length(g)) return(sign * Inf)
    a <- g[last]
    b <- g[last + 1L]
    # The change of p lies between a and b: twenty points, six times.
    for (i in 1:6) {
      m <- seq(a, b, length.out = 22L)
      last <- max(which(test(m[-22L]) >= alpha), 1L)
      a <- m[last]
      b <- m[last + 1L]
    }
    (a + b) / 2
  }
  c(p.value = zero, lower = side(-1), upper = side(1))
}

# S^-1 M, where S is the covariance matrix of the effects: S is diagonal plus two columns for
# each study.
aw_meta_weigh <- function(M, d, tau2, omega2, rho = d$rho) {
  add <- function(M) rowsum(M, d$study, reorder = FALSE)
  M <- as.matrix(M)
  s <- sqrt(rho * d$v)
  t <- sqrt(tau2)
  a <- 1 / ((1 - rho) * d$v + omega2)
  m11 <- drop(1 + add(a * s^2))
  m12 <- drop(add(a * s)) * t
  m22 <- drop(1 + add(a) * t^2)
  k1 <- add(a * s * M)
  k2 <- add(a * M) * t
  det <- m11 * m22 - m12^2
  a * (M - s * ((m22 * k1 - m12 * k2) / det)[d$study, , drop = FALSE] - t * ((m11 * k2 - m12 * k1) / det)[d$study, , drop = FALSE])
}

# The coefficients of moderators when studies have several effects: the signs of whole
# studies' residuals from the model with the tested value are flipped (the wild bootstrap;
# Joshi et al., 2022). The t values use the variation between the studies. All values that
# this test does not reject give the limits (`level`), so that these also hold when only a
# few studies decide about a coefficient.
#
# A p-value is never smaller than the sampling errors alone allow, whatever their
# correlation within a study is (`least`: the standard error with the smaller of the variances
# for the correlations 0 and 1). If one study alone decides about a coefficient, the
# variation between the studies says nothing about it: p = 1, no standard error, no limits.
#
# With about ten studies this test finds too many effects of moderators that hardly differ
# within the studies, and robust standard errors with few studies are the other way round. So
# both are calculated (`robust`), and the larger p-value and the wider limits count.
aw_meta_wild <- function(d, tau2, omega2, S, sets, level = NULL, robust = !is.null(d$several)) {
  o <- aw_meta_basis(d$X)
  X <- o$Q
  p <- ncol(X)
  K <- d$K
  N <- nrow(S)
  WX <- unname(aw_meta_weigh(X, d, tau2, omega2))
  A <- solve(crossprod(X, WX))
  # The coefficients are M'y.
  C <- A %*% o$b
  M <- WX %*% C
  b <- drop(crossprod(M, d$y))
  errors <- list(crossprod(M, d$v * M), crossprod(rowsum(M * sqrt(d$v), d$study, reorder = FALSE)))
  # X_i'W_i X_i of each study, as rows, and what these make of each coefficient.
  H <- rowsum(WX[, rep(seq_len(p), p), drop = FALSE] * X[, rep(seq_len(p), each = p), drop = FALSE], d$study, reorder = FALSE)
  h <- lapply(seq_len(p), function(l) matrix(vapply(seq_len(p), function(c) drop(H[, (c - 1L) * p + seq_len(p), drop = FALSE] %*% C[, l]), numeric(K)), K))
  # The scores X_i'W_i y_i of the studies for a response.
  scores <- function(y) rowsum(as.numeric(aw_meta_weigh(y, d, tau2, omega2)) * X, d$study, reorder = FALSE)
  # What the other regressors leave of a response.
  rest <- function(j) if (length(j) == p) identity else {
    X0 <- aw_meta_basis(d$X[, -j, drop = FALSE])$Q
    W0 <- unname(aw_meta_weigh(X0, d, tau2, omega2))
    A0 <- solve(crossprod(X0, W0))
    function(y) y - drop(X0 %*% (A0 %*% crossprod(W0, y)))
  }
  # Zero but for the rounding.
  clean <- function(v, own) v * (v > rep(1e-12 * own, each = N))
  second <- if (robust) aw_meta_robust(d, tau2, omega2, diag(p))
  # With G the scores of a response, g = GC are the parts of the studies in its coefficients,
  # and move = SGA the regressions on the basis after each combination of signs. The variance
  # of a coefficient is the sum of (sign * g - move'h)^2 over the studies.
  one <- function(j) {
    left <- rest(j)
    x <- left(d$X[, j])
    G <- cbind(scores(left(d$y) - b[j] * x), scores(x))
    a <- seq_len(p)
    # The second column is the share of each study in the coefficient: together they are 1.
    g <- cbind(G[, a, drop = FALSE] %*% C[, j], G[, p + a, drop = FALSE] %*% C[, j])
    own <- crossprod(g)
    flipped <- S %*% cbind(G, g[, 1L] * h[[j]], g[, 2L] * h[[j]], g)
    e <- flipped[, a, drop = FALSE] %*% A
    x <- flipped[, p + a, drop = FALSE] %*% A
    ge <- flipped[, 2L * p + a, drop = FALSE]
    gx <- flipped[, 3L * p + a, drop = FALSE]
    moved <- flipped[, 4L * p + 1:2, drop = FALSE]
    he <- e %*% crossprod(h[[j]])
    v <- cbind(own[1L] + rowSums((he - 2 * ge) * e), own[2L] + rowSums((he - ge) * x) - rowSums(e * gx), own[4L] + rowSums((x %*% crossprod(h[[j]]) - 2 * gx) * x))
    size <- sqrt(c(errors[[1L]][j, j], errors[[2L]][j, j]))
    var <- own[1L]
    if (var <= 1e-20 * max(size^2, own[1L] + 2 * b[j] * own[2L] + b[j]^2 * own[4L])) var <- 0
    alone <- max(g[, 2L]) > 1 - 1e-9
    # For a tested value that is `away` from the estimate, the squared t value of a combination
    # of signs is (m1 - away m2)^2 / (v1 - 2 away v2 + away^2 v3). It is as large as that of
    # the data, away^2 / var, or has no variance, where this polynomial of `away` is not
    # negative.
    few <- 1e-12 * own[c(1L, 2L, 4L)]
    tie <- 1 - 1e-10
    poly <- cbind(var * moved[, 1L]^2, -2 * var * moved[, 1L] * moved[, 2L], var * moved[, 2L]^2 - tie * (v[, 1L] - few[1L]), 2 * tie * (v[, 2L] - few[2L]), -tie * (v[, 3L] - few[3L]))
    test <- function(value) {
      away <- value - b[j]
      more <- poly %*% rbind(1, away, away^2, away^3, away^4) >= 0
      more[1L, ] <- TRUE
      pmax(colMeans(more), 2 * stats::pnorm(-abs(away) / min(size)))
    }
    found <- if (alone) c(p.value = 1, lower = -Inf, upper = Inf)
             else aw_meta_invert(test, b[j], max(sqrt(var), size), if (is.null(level)) 0.95 else level, !is.null(level), points = 57L, far = 2^(1:20))
    if (robust && !alone) {
      t <- if (b[j] == 0) 0 else abs(b[j]) / second$se[j]
      found["p.value"] <- max(found[["p.value"]], 2 * stats::pt(-t, second$df[j]))
      if (!is.null(level)) {
        half <- stats::qt((1 + level) / 2, second$df[j]) * second$se[j]
        found[-1L] <- c(min(found[["lower"]], b[j] - half), max(found[["upper"]], b[j] + half))
      }
    }
    list(se = if (alone) NA_real_ else if (robust) second$se[j] else sqrt(var), least = min(size), f = b[j]^2 / var, p = found[["p.value"]], limits = found[-1L], share = g[, 2L])
  }
  several <- function(j) {
    q <- length(j)
    G <- scores(rest(j)(d$y))
    g <- G %*% C
    move <- S %*% G %*% A
    part <- lapply(j, function(l) lapply(j, function(m) S %*% (g[, l] * h[[m]])))
    var <- matrix(0, N, q * q)
    for (a in seq_len(q)) for (c in seq_len(a)) {
      l <- j[a]
      m <- j[c]
      now <- sum(g[, l] * g[, m]) + rowSums((move %*% crossprod(h[[l]], h[[m]]) - part[[a]][[c]] - part[[c]][[a]]) * move)
      var[, (a - 1L) * q + c] <- var[, (c - 1L) * q + a] <- if (a == c) clean(now, sum(g[, l]^2)) else now
    }
    f <- aw_meta_quad(S %*% g[, j, drop = FALSE], var, q, seq_len(q), tol = 1e-12) / q
    least <- min(vapply(errors, function(V) aw_meta_chi(b[j], V[j, j, drop = FALSE]), 0))
    hotelling <- if (robust) aw_meta_robust(d, tau2, omega2, diag(p)[, j, drop = FALSE], TRUE)$p.joint
    list(f = f[1L], p = max(least, mean(f >= f[1L] * (1 - 1e-10)), hotelling, na.rm = TRUE))
  }
  list(b = b, out = lapply(sets, function(j) if (length(j) > 1L) several(j) else one(j)), factor = sqrt(K / (K - p)))
}

# Robust standard errors of the combinations of coefficients in the columns of L, with the
# correction CR2 (Bell and McCaffrey, 2002) that makes them right on average if the model is,
# and Satterthwaite's degrees of freedom (Tipton, 2015). `joint`: the p-value of Hotelling's
# test that all combinations are zero (HTZ; Pustejovsky and Tipton, 2018), NA if there are
# too few studies for it.
aw_meta_robust <- function(d, tau2, omega2, L, joint = FALSE) {
  o <- aw_meta_basis(d$X)
  X <- o$Q
  WX <- unname(aw_meta_weigh(X, d, tau2, omega2))
  A <- solve(crossprod(X, WX))
  L <- o$b %*% L
  q <- ncol(L)
  b0 <- A %*% crossprod(WX, d$y)
  e <- d$y - drop(X %*% b0)
  # What each study adds to the coefficients: its adjusted scores and their covariances.
  parts <- lapply(split(seq_len(d$n), d$study), function(i) {
    x <- X[i, , drop = FALSE]
    V <- d$rho * tcrossprod(sqrt(d$v[i])) + tau2
    diag(V) <- d$v[i] + tau2 + omega2
    # The correction D' (D (V - x A x') D')^(-1/2) D, in two steps, so that it is also right
    # if a study has very precise and very imprecise effects. Directions in which the study
    # alone decides about the coefficients say nothing.
    D <- chol(V)
    z <- backsolve(D, x, transpose = TRUE)
    u <- eigen(diag(length(i)) - z %*% A %*% t(z), symmetric = TRUE)
    ok <- u$values > 1e-10
    a <- matrix(0, length(i), q)
    if (any(ok)) {
      g <- svd(sqrt(u$values[ok]) * tcrossprod(crossprod(u$vectors[, ok, drop = FALSE], D), D), nu = 0L)
      a <- crossprod(D, g$v %*% (crossprod(g$v, z %*% (A %*% L)) / g$d))
    }
    list(score = drop(crossprod(a, e[i])), own = crossprod(a, V %*% a), h = crossprod(x, a))
  })
  # The covariances of the scores s of all studies with their scores t, if the model is right.
  between <- function(s, t) {
    h <- function(s) vapply(parts, function(p) p$h %*% s, numeric(ncol(X)))
    own <- vapply(parts, function(p) sum(s * p$own %*% t), 0)
    Q <- -crossprod(matrix(h(s), ncol(X)), A %*% matrix(h(t), ncol(X)))
    diag(Q) <- diag(Q) + own
    Q
  }
  score <- matrix(vapply(parts, `[[`, numeric(q), "score"), q)
  unit <- diag(q)
  df <- vapply(seq_len(q), function(l) {
    Q <- between(unit[, l], unit[, l])
    sum(diag(Q))^2 / sum(Q^2)
  }, 0)
  out <- list(se = sqrt(rowSums(score^2)), df = ifelse(is.finite(df), pmax(1, df), 1))
  if (joint) {
    # Combinations that are independent if the model is right.
    u <- eigen(crossprod(L, A %*% L), symmetric = TRUE)
    T <- u$vectors %*% (t(u$vectors) / sqrt(u$values))
    var <- 0
    for (s in seq_len(q)) for (t in seq_len(s)) {
      Q <- between(T[, s], T[, t])
      var <- var + (if (s == t) 1 else 2) * (sum(between(T[, s], T[, s]) * between(T[, t], T[, t])) + sum(Q * t(Q)))
    }
    eta <- q * (q + 1) / var
    b <- drop(crossprod(L, b0))
    V <- tcrossprod(score)
    out$p.joint <- if (isTRUE(eta > q - 0.99) && qr(V)$rank == q) stats::pf((eta - q + 1) / (eta * q) * sum(b * solve(V, b)), q, eta - q + 1, lower.tail = FALSE) else NA_real_
  }
  out
}

# The p-value of the coefficients b if V is their covariance matrix.
aw_meta_chi <- function(b, V) {
  o <- eigen(V, symmetric = TRUE)
  z <- drop(crossprod(o$vectors, b))
  free <- o$values <= 1e-14 * max(o$values, 1e-300)
  if (any(free & abs(z) > 0)) return(0)
  stats::pchisq(sum((z^2 / o$values)[!free]), length(b), lower.tail = FALSE)
}

# ---- The effect in a new study ------------------------------------------------------------

# tau2 from its confidence distribution, the mean given tau2, and a new study's effect given
# both (as in Nagashima et al., 2019, with the exact distribution of Q): the limits are the
# quantiles of the mixture.
aw_meta_predict <- function(y, v, X, x0, level, m = 1000L) {
  k <- length(v)
  p <- ncol(X)
  u <- (seq_len(m) - 0.5) / m
  t2 <- aw_meta_solve(y, v, X, stats::qchisq(u, k - p))
  r <- aw_meta_run(y, v, X, tau2 = t2)
  aw_meta_mix(drop(r$b %*% x0), sqrt(t2 + drop(r$C %*% as.numeric(outer(x0, x0)))), level)
}

# Limits from a mixture of normal distributions.
aw_meta_mix <- function(center, sd, level) {
  if (max(sd) == 0) return(c(lower = center[1L], upper = center[1L]))
  sd <- pmax(sd, 1e-12 * max(sd))
  q <- function(prob) {
    f <- function(x) mean(stats::pnorm((x - center) / sd)) - prob
    stats::uniroot(f, range(center - 40 * sd, center + 40 * sd), tol = 1e-10 * max(sd))$root
  }
  c(lower = q((1 - level) / 2), upper = q((1 + level) / 2))
}

# ---- Effects from what studies report ---------------------------------------------------

#' The effect of each study from what it reports
#'
#' Turns the means, counts, correlations or t values that studies report into effects with
#' their sampling variances, ready for [aw_meta()].
#'
#' | `measure` | The effect | What it needs |
#' |---|---|---|
#' | `"SMD"` | standardised mean difference, corrected for small samples (Hedges' g) | `mean1`, `sd1`, `n1`, `mean2`, `sd2`, `n2`; or `t`, `n1`, `n2` |
#' | `"MD"` | difference of two means | `mean1`, `sd1`, `n1`, `mean2`, `sd2`, `n2` |
#' | `"ROM"` | ratio of two means (its logarithm) | the same |
#' | `"OR"` | odds ratio (its logarithm) | `events1`, `n1`, `events2`, `n2` |
#' | `"RR"` | risk ratio (its logarithm) | the same |
#' | `"RD"` | difference of two risks | the same |
#' | `"ZCOR"` | correlation, on Fisher's z scale | `r`, `n`; or `t`, `n` |
#' | `"COR"` | correlation | the same; `rel1` and `rel2`, the reliabilities of the two measures, correct it for their errors |
#' | `"PLO"` | proportion (its log odds) | `events`, `n` |
#' | `"PR"` | proportion | the same |
#'
#' Group 1 is the one with the treatment. A study without any event in a group, or with
#' nothing else, gets half an event more in each cell of its table.
#'
#' @param measure The kind of effect, see the table.
#' @param ... What the measure needs, by name or in the order of the table: numbers, or
#'   columns of `data`.
#' @param data A data frame with one row for each effect.
#' @return `data` with the new columns `effect`, `variance` and `size`: the part of the
#'   variance that comes from the size of the study alone, for the test of small studies in
#'   [aw_meta()].
#' @references
#' Hedges, L. V. (1981). Distribution theory for Glass's estimator of effect size and
#' related estimators. *Journal of Educational Statistics*, 6(2), 107-128.
#'
#' Hunter, J. E., & Schmidt, F. L. (2004). *Methods of meta-analysis: Correcting error and
#' bias in research findings* (2nd ed.). Sage.
#'
#' Lajeunesse, M. J. (2015). Bias and correction for the log response ratio in ecological
#' meta-analysis. *Ecology*, 96(8), 2056-2063.
#' @seealso [aw_meta()]
#' @examples
#' studies <- data.frame(r = c(0.19, 0.16, 0.34), n = c(109, 749, 55))
#' aw_effect("ZCOR", r, n, data = studies)
#'
#' aw_effect("SMD", mean1 = 5.2, sd1 = 1.1, n1 = 40, mean2 = 4.6, sd2 = 1.3, n2 = 38)
#' @export
aw_effect <- function(measure = c("SMD", "MD", "ROM", "OR", "RR", "RD", "ZCOR", "COR", "PLO", "PR"), ..., data = NULL) {
  measure <- match.arg(measure)
  arg <- as.list(substitute(list(...)))[-1L]
  need <- list(SMD = c("mean1", "sd1", "n1", "mean2", "sd2", "n2"), OR = c("events1", "n1", "events2", "n2"), ZCOR = c("r", "n"), PLO = c("events", "n"))
  need <- need[[c(SMD = "SMD", MD = "SMD", ROM = "SMD", OR = "OR", RR = "OR", RD = "OR", ZCOR = "ZCOR", COR = "ZCOR", PLO = "PLO", PR = "PLO")[[measure]]]]
  if (measure == "SMD" && "t" %in% names(arg)) need <- c("t", "n1", "n2")
  if (measure %in% c("COR", "ZCOR") && "t" %in% names(arg)) need <- c("t", "n")
  if (measure == "COR") need <- c(need, intersect(c("rel1", "rel2"), names(arg)))
  if (is.null(names(arg))) names(arg) <- rep("", length(arg))
  open <- !nzchar(names(arg))
  names(arg)[open] <- setdiff(need, names(arg))[seq_len(sum(open))]
  if (!setequal(names(arg), need) || length(arg) != length(need)) stop("The measure \"", measure, "\" needs ", paste0("`", need, "`", collapse = ", "), ".", call. = FALSE)
  v <- lapply(arg, function(a) {
    x <- eval(a, data, parent.frame(3L))
    if (!is.numeric(x)) stop("`", deparse1(a), "` must be numbers.", call. = FALSE)
    as.numeric(x)
  })
  k <- max(lengths(v))
  if (any(k %% lengths(v) != 0L)) stop("The values have different lengths (", paste(unique(lengths(v)), collapse = ", "), ").", call. = FALSE)
  v <- lapply(v, rep_len, k)
  bad <- function(what, which) if (any(which, na.rm = TRUE)) stop(what, " (row ", aw_arima_list(which(which)), ").", call. = FALSE)
  least <- if (measure == "ZCOR") 4 else if (startsWith(measure, "P")) 1 else if (measure == "COR" && "t" %in% names(v)) 3 else 2
  for (i in grep("^n", names(v), value = TRUE)) bad(paste0("`", i, "` must be at least ", least), v[[i]] < least)
  free <- NULL
  if (measure %in% c("SMD", "MD", "ROM")) {
    n1 <- v$n1
    n2 <- v$n2
    if ("t" %in% names(v)) d <- v$t * sqrt(1 / n1 + 1 / n2) else {
      bad("Standard deviations must be positive", v$sd1 <= 0 | v$sd2 <= 0)
      d <- (v$mean1 - v$mean2) / sqrt(((n1 - 1) * v$sd1^2 + (n2 - 1) * v$sd2^2) / (n1 + n2 - 2))
    }
    if (measure == "SMD") {
      df <- n1 + n2 - 2
      # Hedges' correction for small samples.
      e <- d * exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2))
      var <- 1 / n1 + 1 / n2 + e^2 / (2 * (n1 + n2))
      free <- 1 / n1 + 1 / n2
    } else if (measure == "MD") {
      e <- v$mean1 - v$mean2
      var <- v$sd1^2 / n1 + v$sd2^2 / n2
    } else {
      bad("A ratio of means needs two means of the same sign", v$mean1 * v$mean2 <= 0)
      u1 <- v$sd1^2 / (n1 * v$mean1^2)
      u2 <- v$sd2^2 / (n2 * v$mean2^2)
      # Corrected for the bias of small samples (Lajeunesse, 2015).
      e <- log(v$mean1 / v$mean2) + (u1 - u2) / 2
      var <- u1 + u2
      free <- 1 / n1 + 1 / n2
    }
  } else if (measure %in% c("OR", "RR", "RD")) {
    bad("There cannot be more events than persons", v$events1 > v$n1 | v$events2 > v$n2 | v$events1 < 0 | v$events2 < 0)
    a <- v$events1
    b <- v$n1 - a
    c <- v$events2
    d <- v$n2 - c
    free <- 1 / v$n1 + 1 / v$n2
    # Half an event more in all four cells of a study with an empty one.
    add <- ifelse(a == 0 | b == 0 | c == 0 | d == 0, 0.5, 0)
    a <- a + add
    b <- b + add
    c <- c + add
    d <- d + add
    p1 <- a / (a + b)
    p2 <- c / (c + d)
    e <- switch(measure, OR = log(a * d / (b * c)), RR = log(p1 / p2), RD = p1 - p2)
    var <- switch(measure, OR = 1 / a + 1 / b + 1 / c + 1 / d, RR = 1 / a - 1 / (a + b) + 1 / c - 1 / (c + d), RD = p1 * (1 - p1) / (a + b) + p2 * (1 - p2) / (c + d))
  } else if (measure %in% c("ZCOR", "COR")) {
    if ("t" %in% names(v)) v$r <- v$t / sqrt(v$t^2 + v$n - 2)
    bad("Correlations lie between -1 and 1", abs(v$r) >= 1)
    e <- if (measure == "ZCOR") atanh(v$r) else v$r
    var <- if (measure == "ZCOR") 1 / (v$n - 3) else (1 - v$r^2)^2 / (v$n - 1)
    if (measure == "COR") free <- 1 / (v$n - 1)
    # Corrected for measures that are not perfectly reliable (Hunter and Schmidt, 2004).
    for (i in intersect(c("rel1", "rel2"), names(v))) {
      bad("Reliabilities lie between 0 and 1", v[[i]] <= 0 | v[[i]] > 1)
      e <- e / sqrt(v[[i]])
      var <- var / v[[i]]
    }
  } else {
    bad("There cannot be more events than persons", v$events > v$n | v$events < 0)
    add <- ifelse(v$events == 0 | v$events == v$n, 0.5, 0)
    x <- v$events + add
    m <- v$n + 2 * add
    e <- if (measure == "PLO") log(x / (m - x)) else x / m
    var <- if (measure == "PLO") 1 / x + 1 / (m - x) else x / m * (1 - x / m) / m
    free <- 1 / v$n
  }
  out <- data.frame(effect = e, variance = var)
  out$size <- if (is.null(free)) var else free
  attr(out, "measure") <- measure
  if (is.null(data)) out else {
    if (any(names(out) %in% names(data))) stop("`data` already has a column `", intersect(names(out), names(data))[1L], "`; call it something else.", call. = FALSE)
    structure(cbind(data, out), measure = measure)
  }
}

# What an effect means: its name, the scale on which it is shown, and the way back.
aw_meta_scales <- list(
  SMD = list("standardised mean difference"), MD = list("mean difference"), ROM = list("ratio of means", exp, log), OR = list("odds ratio", exp, log), RR = list("risk ratio", exp, log),
  RD = list("risk difference"), ZCOR = list("correlation", tanh, atanh), COR = list("correlation"), PLO = list("proportion", stats::plogis, stats::qlogis), PR = list("proportion"))

# ---- Publication bias -------------------------------------------------------------------

# Studies that seem to be missing on one side of the funnel are added as mirror images of
# those on the other side (Duval and Tweedie, 2000, estimator L0).
aw_meta_fill <- function(y, v) {
  k <- length(y)
  one <- matrix(1, k, 1L)
  if (k < 4L || qr(cbind(1, sqrt(v)))$rank < 2L || max(y) - min(y) <= 1e-9 * max(abs(y))) return(NULL)
  slope <- aw_meta_run(y, v, cbind(1, sqrt(v)))$b[1L, 2L]
  sign <- if (is.finite(slope) && slope < 0) -1 else 1
  i <- order(sign * y)
  z <- (sign * y)[i]
  w <- v[i]
  center <- function(keep) aw_meta_run(z[keep], w[keep], one[keep, , drop = FALSE])$b[1L]
  miss <- 0L
  for (step in 1:100) {
    b <- center(seq_len(k - miss))
    r <- rank(abs(z - b), ties.method = "first")
    now <- as.integer(max(0, round((4 * sum(r[z > b]) - k * (k + 1)) / (2 * k - 1))))
    now <- min(now, k - 2L)
    if (now == miss) break
    miss <- now
  }
  b <- center(seq_len(k - miss))
  far <- utils::tail(seq_len(k), miss)
  Y <- sign * c(z, 2 * b - z[far])
  V <- c(w, w[far])
  n <- length(Y)
  r <- aw_meta_t(Y, V, matrix(1, n, 1L), matrix(1))
  list(missing = miss, side = if (sign > 0) "left" else "right", estimate = r$estimate[1L], se = r$se[1L], tau2 = r$tau2, effect = Y, variance = V, filled = seq_len(n) > k)
}

# How many times more often must significant results in the direction of the mean have been
# published than all others, so that the mean effect (or its limit) is zero without this
# selection (Mathur and VanderWeele, 2020)? Inf: no selection can explain it.
aw_meta_selection <- function(y, v, tau2, mean, level) {
  k <- length(y)
  s <- if (mean < 0) -1 else 1
  y <- s * y
  yes <- y / sqrt(v) > stats::qnorm(0.975)
  w <- 1 / (v + tau2)
  q <- stats::qt((1 + level) / 2, k - 1)
  at <- function(eta) {
    u <- w * ifelse(yes, 1 / eta, 1)
    m <- sum(u * y) / sum(u)
    c(m, m - q * sqrt(sum(u^2 * (y - m)^2) * k / (k - 1)) / sum(u))
  }
  find <- function(j) {
    if (at(1)[j] <= 0) return(1)
    if (!any(yes) || at(1e6)[j] > 0) return(Inf)
    exp(stats::uniroot(function(x) at(exp(x))[j], c(0, log(1e6)), tol = 1e-10)$root)
  }
  c(mean = find(1L), limit = find(2L), significant = sum(yes))
}

# ---- Every subset ------------------------------------------------------------------------

# The mean effect of every subset with at least half of the studies, or of `most` random ones:
# what would other reviews have found that missed some of the studies (Olkin et al., 2012)?
aw_meta_subsets <- function(y, v, most = 32768L) {
  k <- length(y)
  if (k < 4L || k > 50L) return(NULL)
  all <- 2^k <= most
  code <- if (all) as.numeric(seq_len(2^k - 1)) else unique(colSums(matrix(stats::runif(k * most) < 0.5, k) * 2^(seq_len(k) - 1)))
  use <- t(outer(code, 2^(seq_len(k) - 1), "%/%") %% 2)
  ok <- colSums(use) >= k / 2
  r <- aw_meta_run(y, v, matrix(1, k, 1L), use = use[, ok, drop = FALSE], tol = 1e-8)
  list(estimate = r$b[, 1L], tau2 = r$tau2, code = code[ok], all = all)
}

# ---- The data -----------------------------------------------------------------------------

# Effects, variances, regressors and studies, sorted by study.
aw_meta_data <- function(effect, variance, se, study, labels, size, moderators, data, measure, rho) {
  number <- function(x, what) {
    if (!is.numeric(x)) stop("`", what, "` must be numbers.", call. = FALSE)
    as.numeric(x)
  }
  if (is.null(effect)) stop("Which column has the effects? `data` has none called `effect`: name it with `effect = `, or calculate the effects with aw_effect().", call. = FALSE)
  if (is.null(variance) && is.null(se)) stop("Which column has the sampling variances? `data` has none called `variance`: name it with `variance = `, or the standard errors with `se = `.", call. = FALSE)
  y <- number(effect, "effect")
  v <- if (is.null(se)) number(variance, "variance") else number(se, "se")^2
  n <- length(y)
  long <- function(x, what) {
    if (!is.null(x) && length(x) != n) stop("`", what, "` has ", length(x), " values for ", n, " effects.", call. = FALSE)
    x
  }
  long(v, if (is.null(se)) "variance" else "se")
  long(study, "study")
  long(labels, "labels")
  size <- if (is.null(size)) v else number(long(size, "size"), "size")
  if (is.null(moderators)) moderators <- ~ 1
  if (!inherits(moderators, "formula") || length(moderators) != 2L) stop("`moderators` must be a formula without a left side, for example ~ year + region.", call. = FALSE)
  frame <- if (length(all.vars(moderators))) stats::model.frame(moderators, data, na.action = stats::na.pass) else data.frame(row.names = seq_len(n))
  if (nrow(frame) != n) stop("The moderators have ", nrow(frame), " values for ", n, " effects.", call. = FALSE)
  use <- is.finite(y) & is.finite(v) & is.finite(size) & (if (length(frame)) stats::complete.cases(frame) else TRUE) & (if (is.null(study)) TRUE else !is.na(study))
  if (any(v[use] <= 0)) stop("The sampling variances must be larger than zero (row ", aw_arima_list(which(use & v <= 0)), ").", call. = FALSE)
  if (sum(use) < 2L) stop("A meta-analysis needs at least two effects.", call. = FALSE)
  frame <- droplevels(frame[use, , drop = FALSE])
  terms <- if (length(frame)) attr(frame, "terms") else stats::terms(~ 1)
  X <- if (length(frame)) stats::model.matrix(terms, frame) else matrix(1, sum(use), 1L, dimnames = list(NULL, "(Intercept)"))
  id <- if (is.null(study)) seq_len(sum(use)) else match(study[use], unique(study[use]))
  o <- order(id)
  K <- max(id)
  name <- if (!is.null(labels)) as.character(labels)[use] else if (!is.null(study)) as.character(study)[use] else paste("study", which(use))
  if (!anyNA(suppressWarnings(as.numeric(name)))) name <- paste("study", name)
  d <- list(y = y[use][o], v = v[use][o], X = unname(X[o, , drop = FALSE]), size = size[use][o], study = id[o], n = sum(use), K = K, rows = which(use)[o], omitted = sum(!use), label = name[o], names = colnames(X),
            terms = terms, xlev = stats::.getXlevels(terms, frame), contrasts = attr(X, "contrasts"), words = aw_meta_words(X, terms, frame), rho = rho, measure = measure)
  # The groups of a model with one factor only: their regressors.
  if (length(attr(terms, "term.labels")) == 1L && all(vapply(d$words, function(w) w$kind == "level" || w$name == "(Intercept)", NA)) && ncol(X) > 1L) {
    d$groups <- cbind(1, rbind(0, diag(ncol(X) - 1L)))
    dimnames(d$groups) <- list(c(d$words[[2L]]$first, vapply(d$words[-1L], `[[`, "", "level")), NULL)
  }
  if (K < d$n) d$several <- TRUE
  p <- ncol(X)
  if (K - p < 1L) stop(if (p > 1L) paste0("There are ", K, " studies for ", p, " coefficients: leave moderators out.") else "A meta-analysis needs at least two studies.", call. = FALSE)
  aw_meta_basis(d$X)
  d
}

# What each coefficient means: a level of a factor against its first level, the mean of a
# level (models without an intercept), or one unit more of a number.
aw_meta_words <- function(X, terms, frame) {
  out <- lapply(colnames(X), function(n) list(kind = "unit", name = n))
  for (i in seq_along(attr(terms, "term.labels"))) {
    name <- attr(terms, "term.labels")[i]
    x <- if (name %in% names(frame)) frame[[name]]
    at <- which(attr(X, "assign") == i)
    if (is.null(x) || is.numeric(x)) next
    level <- levels(as.factor(x))
    own <- colnames(X)[at] == paste0(name, level[length(level) - length(at) + seq_along(at)])
    if (!all(own)) next
    for (j in seq_along(at)) out[[at[j]]] <- list(kind = if (length(at) == length(level)) "mean" else "level", name = name, level = level[length(level) - length(at) + j], first = level[1L])
  }
  out
}

# Numbers in tables and sentences: three digits, and powers of ten only for tiny and huge
# ones.
aw_meta_number <- function(v, digits = 3L) vapply(signif(v, digits), function(x) if (is.na(x)) "" else format(x, trim = TRUE, scientific = x != 0 && (abs(x) < 1e-6 || abs(x) >= 1e9), big.mark = ","), "")

# The scale on which effects are shown.
aw_meta_show <- function(measure) {
  s <- if (is.null(measure)) NULL else aw_meta_scales[[measure]]
  bent <- length(s) > 1L
  list(name = if (is.null(s)) "effect" else s[[1L]], from = if (bent) s[[2L]] else identity, to = if (bent) s[[3L]] else identity, ratio = bent && identical(s[[2L]], exp))
}

# ---- Estimates and tests --------------------------------------------------------------------

# REML estimates: coefficients, their standard errors, tau2 and, with several effects per
# study, omega2.
aw_meta_fit <- function(d, at = NULL, drop = 0L, rho = d$rho) {
  p <- ncol(d$X)
  if (is.null(d$several)) {
    r <- aw_meta_run(d$y, d$v, d$X, tau2 = if (is.null(at)) numeric() else at$tau2, drop = drop)
    r$omega2 <- numeric(length(r$tau2))
    r$se <- sqrt(pmax(1, r$scale) * r$C[, (seq_len(p) - 1L) * p + seq_len(p), drop = FALSE])
  } else {
    r <- aw_meta_run2(d$y, d, d$X, at = if (is.null(at)) matrix(0, 0L, 2L) else cbind(at$tau2, at$omega2), drop = drop, rho = rho)
    if (p == 1L) {
      e <- aw_meta_scores(outer(d$y, r$b[, 1L], "-"), d, r$tau2, r$omega2, rho)
      if (any(drop > 0L)) e[cbind(drop, seq_along(drop))] <- 0
      K <- d$K - (drop > 0L)
      r$se <- sqrt(cbind(colSums(e^2)) * K / (K - 1)) * r$C
    }
  }
  r
}

# The usual results for comparison. One effect per study: the normal distribution, and the t
# distribution of Hartung and Knapp. Several: as if they were independent, the model with two
# variances (three levels), and its robust standard errors, the plain ones and those with the
# correction for few studies. `p.value` has a column for each coefficient.
aw_meta_usual <- function(d, level, several = !is.null(d$several)) {
  p <- ncol(d$X)
  single <- identical(d$names, "(Intercept)")
  at <- (seq_len(p) - 1L) * p + seq_len(p)
  one <- function(r, df = Inf, se = sqrt(r$C[1L, at])) {
    b <- r$b[1L, ]
    t <- ifelse(b == 0 & se == 0, 0, b / se)
    list(row = c(estimate = b[1L], se = se[1L], lower = b[1L] - stats::qt((1 + level) / 2, df[1L]) * se[1L], upper = b[1L] + stats::qt((1 + level) / 2, df[1L]) * se[1L]), p = 2 * stats::pt(-abs(t), df))
  }
  reml <- aw_meta_run(d$y, d$v, d$X)
  out <- if (several) {
    f <- aw_meta_run2(d$y, d, d$X)
    w <- aw_meta_wild(d, f$tau2[1L], f$omega2[1L], matrix(1, 1L, d$K), as.list(seq_len(p)), robust = FALSE)
    r <- aw_meta_robust(d, f$tau2[1L], f$omega2[1L], diag(p))
    list("effects as independent" = one(reml), "three levels" = one(f), "robust t" = one(f, d$K - p, vapply(w$out, `[[`, 0, "se") * w$factor), "robust CR2" = one(f, r$df, r$se))
  } else list("common effect" = one(aw_meta_run(d$y, d$v, d$X, tau2 = 0)), "DerSimonian-Laird, normal" = one(aw_meta_run(d$y, d$v, d$X, tau2 = aw_meta_dl(d$y, d$v, d$X))),
              "REML, normal" = one(reml), "REML, Hartung-Knapp" = one(reml, d$n - p, sqrt(reml$scale[1L] * reml$C[1L, at])))
  if (!single && !several) out <- out[3:4]
  P <- do.call(rbind, lapply(out, `[[`, "p"))
  colnames(P) <- d$names
  if (!single) return(P)
  out <- data.frame(do.call(rbind, lapply(out, `[[`, "row")), p.value = P[, 1L])
  out
}

# The mean effect: sign flips from ten studies on; with fewer studies the largest critical
# value. Returns the results and a function for the p-values of other analyses.
aw_meta_mean <- function(d, level, B) {
  if (d$K >= 10L) {
    f <- aw_meta_fit(d)
    S <- aw_meta_signs(d$K, B)
    r <- aw_meta_invert(function(mean) aw_meta_flip(d, S, mean), f$b[1L], sqrt(max(1, f$scale[1L]) * f$C[1L]), level)
    list(kind = "signs", data = d, fit = f, estimate = f$b[1L], se = f$se[1L], lower = r[["lower"]], upper = r[["upper"]], p.value = r[["p.value"]], S = S, flips = nrow(S))
  } else {
    if (!is.null(d$several)) d <- aw_meta_average(d)
    f <- aw_meta_fit(d)
    w <- aw_meta_worst(aw_meta_draws(d$v, d$X, matrix(1), B = B, ways = d$ways, y = d$y, level = level), d$y, level)
    q <- w$limit()
    list(kind = "normal", data = d, fit = f, estimate = f$b[1L], se = f$se[1L], lower = f$b[1L] - q * f$se[1L], upper = f$b[1L] + q * f$se[1L], p.value = w$p(f$b[1L] / f$se[1L]))
  }
}

# Do studies have several effects, but the same moderators for all effects of a study?
aw_meta_level <- function(d) !is.null(d$several) && nrow(unique(cbind(d$study, d$X))) == d$K

# The coefficients of moderators and the joint test of all of them (`joint`).
aw_meta_coefs <- function(d, level, B) {
  p <- ncol(d$X)
  joint <- if ("(Intercept)" %in% d$names) which(d$names != "(Intercept)") else seq_len(p)
  # Moderators that are the same for all effects of a study compare the studies: the effects
  # of each study are averaged. The heterogeneity is that of the effects, if there are enough
  # studies to see both parts of it.
  whole <- NULL
  if (aw_meta_level(d)) {
    if (d$K >= 10L) whole <- list(data = d, fit = aw_meta_fit(d))
    d <- aw_meta_average(d)
  }
  f <- aw_meta_fit(d)
  # The coefficients, and the mean effects of the groups.
  L <- cbind(diag(p), if (length(d$groups)) t(d$groups))
  means <- function(estimate, lower, upper) if (length(d$groups)) data.frame(estimate, lower, upper, row.names = row.names(d$groups))
  if (is.null(d$several)) {
    w <- aw_meta_worst(aw_meta_draws(d$v, d$X, L, joint, B = B, ways = d$ways, y = d$y, level = level), d$y, level)
    q <- vapply(seq_len(p), w$limit, 0)
    t <- f$b[1L, ] / f$se[1L, ]
    P <- vapply(seq_len(p), function(j) w$p(t[j], j), 0)
    F <- aw_meta_quad(f$b[, joint, drop = FALSE], f$C, p, joint) / (max(1, f$scale[1L]) * length(joint))
    g <- if (length(d$groups)) aw_meta_t(d$y, d$v, d$X, t(d$groups))
    # The share of each study in each coefficient.
    A <- matrix(f$C[1L, ], p)
    M <- (d$X / (d$v + f$tau2[1L])) %*% A
    share <- M^2 * (d$v + f$tau2[1L]) / rep(diag(A), each = d$n)
    list(kind = "normal", data = d, fit = f, whole = whole, share = apply(share, 2L, max), main = d$label[apply(share, 2L, which.max)], estimate = f$b[1L, ], se = f$se[1L, ], lower = f$b[1L, ] - q * f$se[1L, ], upper = f$b[1L, ] + q * f$se[1L, ], p.value = P, joint = joint, F = F[1L], p.joint = w$joint(F[1L]), p = w$p,
         groups = if (length(g)) {
           half <- g$se[1L, ] * vapply(p + seq_len(nrow(d$groups)), w$limit, 0)
           means(g$estimate[1L, ], g$estimate[1L, ] - half, g$estimate[1L, ] + half)
         })
  } else {
    S <- aw_meta_signs(d$K, B)
    w <- aw_meta_wild(d, f$tau2[1L], f$omega2[1L], S, as.list(seq_len(p)), level)
    r <- w$out
    se <- vapply(r, `[[`, 0, "se")
    limits <- vapply(r, `[[`, numeric(2L), "limits")
    P <- vapply(r, `[[`, 0, "p")
    # All together, but for those that one study alone decides.
    joint <- c(joint[!is.na(se[joint])], if (all(is.na(se[joint]))) joint[1L])
    j <- if (length(joint) > 1L) aw_meta_wild(d, f$tau2[1L], f$omega2[1L], S, list(joint))$out[[1L]] else r[[joint]]
    g <- if (length(d$groups)) vapply(seq_len(nrow(d$groups)), function(i) aw_meta_line(d, f, S, d$groups[i, ], level), numeric(3L))
    list(kind = "wild", data = d, fit = f, estimate = f$b[1L, ], se = pmax(se, vapply(r, `[[`, 0, "least")), lower = limits[1L, ], upper = limits[2L, ], p.value = P, joint = joint, F = j$f / w$factor^2, p.joint = j$p, share = vapply(r, function(x) max(x$share), 0), main = d$label[!duplicated(d$study)][vapply(r, function(x) which.max(x$share), 1L)],
         groups = if (length(g)) means(g[1L, ], g[2L, ], g[3L, ]), flips = nrow(S))
  }
}

# With several effects per study: the mean effect at the regressors x0 and its limits. The
# model is written with this mean as one of its coefficients.
aw_meta_line <- function(d, f, S, x0, level) {
  if (all(x0 == 0)) return(c(0, 0, 0))
  p <- ncol(d$X)
  j <- which.max(abs(x0))
  T <- diag(p)
  T[j, ] <- x0
  d$X <- d$X %*% solve(T)
  w <- aw_meta_wild(d, f$tau2[1L], f$omega2[1L], S, list(j), level)
  c(w$b[j], w$out[[1L]]$limits)
}

# ---- Heterogeneity --------------------------------------------------------------------------

aw_meta_hetero <- function(d, f, level) {
  df <- d$n - ncol(d$X)
  if (is.null(d$several)) {
    Q <- aw_meta_q(d$y, d$v, d$X, 0)
    lim <- aw_meta_solve(d$y, d$v, d$X, stats::qchisq(c((1 + level) / 2, (1 - level) / 2), df))
    s2 <- aw_meta_typical(d$v, d$X)
    out <- list(tau2 = f$tau2[1L], lower = lim[1L], upper = lim[2L], I2 = f$tau2[1L] / (f$tau2[1L] + s2), typical = s2)
  } else {
    Q <- aw_meta_run2(d$y, d, d$X, at = matrix(0, 1L, 2L))$scale[1L] * df
    s2 <- 1 / mean(1 / d$v)
    t <- f$tau2[1L] + f$omega2[1L]
    # The likelihood of each total variance with its best division into the two parts. The
    # share of the part between the studies is searched on the logit scale, from 0 to 1.
    g <- c(0, exp(seq(log(1e-3), log(1e3), length.out = 120L))) * max(s2, t)
    g <- sort(unique(c(g, t * exp(seq(-0.4, 0.4, length.out = 25L)))))
    share <- function(x) ifelse(x <= -16, 0, ifelse(x >= 16, 1, stats::plogis(x)))
    pairs <- function(x) cbind(rep(g, each = nrow(x)) * share(as.vector(x)), rep(g, each = nrow(x)) * share(-as.vector(x)))
    like <- function(x) matrix(aw_meta_run2(d$y, d, d$X, at = pairs(x))$loglik, nrow(x))
    x <- matrix(seq(-16, 16, length.out = 41L), 41L, length(g))
    step <- 0.8
    for (i in 1:5) {
      l <- like(x)
      top <- x[cbind(max.col(t(l), "first"), seq_along(g))]
      if (i == 5L) break
      x <- rep(top, each = 9L) + step * seq(-1, 1, length.out = 9L)
      x <- matrix(pmin(16, pmax(-16, x)), 9L)
      step <- step / 4
    }
    root <- sign(g - t) * sqrt(2 * pmax(0, f$loglik[1L] - apply(l, 2L, max)))
    root <- cummax(root)
    z <- stats::qnorm((1 + level) / 2)
    at <- function(z) if (root[1L] >= z) 0 else stats::approx(root[!duplicated(root)], g[!duplicated(root)], z, rule = 2)$y
    # The pairs of variances that fit the data, near these divisions and far from them.
    x <- rep(top, each = 13L) + c(-32, -4, -1, -0.3, -0.1, -0.03, 0, 0.03, 0.1, 0.3, 1, 4, 32)
    x <- matrix(pmin(16, pmax(-16, x)), 13L)
    fits <- pairs(x)[as.vector(like(x)) >= f$loglik[1L] - z^2 / 2, , drop = FALSE]
    fits <- rbind(c(f$tau2[1L], f$omega2[1L]), fits[unique(round(seq(1, nrow(fits), length.out = 60L))), , drop = FALSE])
    out <- list(tau2 = f$tau2[1L], omega2 = f$omega2[1L], total = t, lower = at(-z), upper = at(z), I2 = t / (t + s2), typical = s2, quantile = function(u) vapply(stats::qnorm(u), at, 0), fits = fits)
  }
  if (Q < 1e-8) Q <- 0
  c(out, list(Q = Q, df = df, p.value = stats::pchisq(Q, df, lower.tail = FALSE)))
}

# Limits for the effect in a new study with the regressors x0.
aw_meta_new <- function(d, f, h, x0, level) {
  if (is.null(d$several)) return(aw_meta_predict(d$y, d$v, d$X, x0, level))
  t2 <- h$quantile((seq_len(400L) - 0.5) / 400)
  part <- if (h$total > 0) h$tau2 / h$total else 0.5
  r <- aw_meta_run2(d$y, d, d$X, at = cbind(t2 * part, t2 * (1 - part)))
  aw_meta_mix(drop(r$b %*% x0), sqrt(t2 + drop(r$C %*% as.numeric(outer(x0, x0)))), level)
}

# ---- Publication bias and other checks --------------------------------------------------------

# Do small studies show other effects than large ones? Egger's regression, with a measure of
# the size that does not contain the effect where there is one (Pustejovsky and Rodgers, 2019).
# Its value for size zero is the effect in a very large study.
aw_meta_small <- function(d, level, B) {
  if (aw_meta_level(d)) d <- aw_meta_average(d)
  s <- sqrt(if (is.null(d$several)) d$size else stats::ave(d$size, d$study))
  if (d$K - ncol(d$X) < 9L || max(s) < min(s) * (1 + 1e-6)) return(NULL)
  single <- identical(d$names, "(Intercept)")
  d$X <- cbind(d$X, s)
  p <- ncol(d$X)
  if (qr(d$X)$rank < p) return(NULL)
  f <- aw_meta_fit(d)
  if (is.null(d$several)) {
    w <- aw_meta_worst(aw_meta_draws(d$v, d$X, diag(p)[, c(p, 1L)], B = aw_meta_sets(B, level, 1999L), ways = d$ways, y = d$y, level = level), d$y, level)
    limits <- f$b[1L, 1L] + c(-1, 1) * w$limit(2L) * f$se[1L, 1L]
    P <- w$p(f$b[1L, p] / f$se[1L, p], 1L)
  } else P <- aw_meta_wild(d, f$tau2[1L], f$omega2[1L], aw_meta_signs(d$K, B), list(p))$out[[1L]]$p
  list(slope = f$b[1L, p], p.value = P, large = if (single) c(estimate = f$b[1L, 1L], lower = limits[[1L]], upper = limits[[2L]]))
}

# The analysis if each of these values of tau2 were the true one: the t value of Knapp and
# Hartung then has exactly a t distribution. But nobody knows tau2, so the p-values are never
# smaller than those of the main analysis, which count that.
aw_meta_given <- function(m, tau2) {
  d <- m$data
  r <- aw_meta_t(d$y, d$v, d$X, diag(ncol(d$X)), tau2 = tau2)
  p <- 2 * stats::pt(-abs(r$t), d$K - ncol(d$X))
  list(estimate = r$estimate, p = pmax(p, rep(m$p.value, each = length(tau2))))
}

# The possible variances of these studies only.
aw_meta_fewer <- function(ways, use) {
  if (!is.null(ways)) ways$true <- ways$true[use, , drop = FALSE]
  ways
}

# The mean effect with other choices: every heterogeneity that fits the data, other
# correlations within the studies, without each study.
aw_meta_repeat <- function(m, h, level, B) {
  d <- m$data
  signs <- m$kind == "signs"
  rows <- list()
  put <- function(kind, what, estimate, p.value) rows[[length(rows) + 1L]] <<- data.frame(kind = kind, what = what, estimate = estimate, p.value = p.value)
  test <- function(use) {
    X <- d$X[use, , drop = FALSE]
    r <- aw_meta_t(d$y[use], d$v[use], X, matrix(1))
    s <- aw_meta_draws(d$v[use], X, matrix(1), B = aw_meta_sets(B, level, 999L), ways = aw_meta_fewer(d$ways, use), y = d$y[use], level = level)
    c(r$estimate[1L], aw_meta_worst(s, d$y[use], level)$p(r$t[1L]))
  }
  if (is.null(d$several)) {
    t2 <- seq(h$lower, h$upper, length.out = 21L)
    r <- aw_meta_given(m, t2)
    put("tau2", aw_meta_number(t2), r$estimate[, 1L], if (signs) aw_meta_flip(d, m$S, tau2 = t2) else r$p[, 1L])
  } else {
    at <- list(tau2 = h$fits[, 1L], omega2 = h$fits[, 2L])
    put("tau2", aw_meta_both(at$tau2, at$omega2), aw_meta_fit(d, at = at)$b[, 1L], aw_meta_flip(d, m$S, tau2 = at))
    for (rho in setdiff(c(0, 0.3, 0.6, 0.9), d$rho)) {
      now <- d
      now$rho <- rho
      put("rho", format(rho), aw_meta_fit(now)$b[1L], aw_meta_flip(now, m$S))
    }
  }
  if (d$K > 2L) {
    label <- d$label[!duplicated(d$study)]
    if (signs) put("without", label, aw_meta_fit(d, drop = seq_len(d$K))$b[, 1L], aw_meta_flip(d, m$S, drop = seq_len(d$K)))
    else for (i in seq_len(d$K)) { r <- test(seq_len(d$K)[-i]); put("without", label[i], r[1L], r[2L]) }
  }
  if (!signs && d$K >= 8L) put("signs", "without the normal distribution", m$estimate, aw_meta_flip(d, aw_meta_signs(d$K, B)))
  do.call(rbind, rows)
}

# The same for the coefficients of moderators: a list with a table for each.
aw_meta_repeat_coefs <- function(m, h, level, B) {
  d <- m$data
  p <- ncol(d$X)
  label <- d$label[!duplicated(d$study)]
  rows <- list()
  put <- function(kind, what, estimate, p.value) rows[[length(rows) + 1L]] <<- data.frame(kind = kind, what = what, coef = seq_len(p), estimate = estimate, p.value = p.value)
  if (m$kind == "normal") {
    t2 <- seq(h$lower, h$upper, length.out = 21L)
    r <- aw_meta_given(m, t2)
    for (i in seq_along(t2)) put("tau2", aw_meta_number(t2[i]), r$estimate[i, ], r$p[i, ])
    w <- aw_meta_wild(d, m$fit$tau2[1L], 0, aw_meta_signs(d$K, B), as.list(seq_len(p)))
    if (d$K >= 10L) {
      put("signs", "without the normal distribution", m$estimate, vapply(w$out, `[[`, 0, "p"))
      # Where one study alone decides, only the normal distribution gives an answer.
      rows[[length(rows)]] <- rows[[length(rows)]][!vapply(w$out, function(x) is.na(x$se), NA), ]
    }
    if (d$K - p > 1L && d$K <= 12L) for (i in seq_len(d$K)) {
      use <- seq_len(d$K)[-i]
      X <- d$X[use, , drop = FALSE]
      if (qr(X)$rank < p) next
      r <- aw_meta_t(d$y[use], d$v[use], X, diag(p))
      w <- aw_meta_worst(aw_meta_draws(d$v[use], X, diag(p), B = aw_meta_sets(B, level, 999L), ways = aw_meta_fewer(d$ways, use), y = d$y[use], level = level), d$y[use], level)
      put("without", label[i], r$estimate[1L, ], vapply(seq_len(p), function(j) w$p(r$t[1L, j], j), 0))
    }
    else if (d$K - p > 1L) {
      # One study more or less hardly changes the distribution of the t values.
      r <- aw_meta_fit(d, drop = seq_len(d$K))
      for (i in which(is.finite(r$b[, 1L]))) put("without", label[i], r$b[i, ], vapply(seq_len(p), function(j) m$p(r$b[i, j] / r$se[i, j], j), 0))
    }
  } else {
    S <- aw_meta_signs(d$K, aw_meta_sets(B, level, 1999L))
    fit <- function(kind, what, d, at) {
      if (qr(d$X)$rank < p) return()
      w <- aw_meta_wild(d, at[1L], at[2L], S[, seq_len(d$K), drop = FALSE], as.list(seq_len(p)))
      put(kind, what, w$b, vapply(w$out, `[[`, 0, "p"))
    }
    i <- unique(c(which.min(h$fits[, 1L]), which.max(h$fits[, 1L]), which.min(h$fits[, 2L]), which.max(h$fits[, 2L])))
    for (i in i) fit("tau2", aw_meta_both(h$fits[i, 1L], h$fits[i, 2L]), d, h$fits[i, ])
    for (rho in setdiff(c(0, 0.3, 0.6, 0.9), d$rho)) {
      now <- d
      now$rho <- rho
      f <- aw_meta_fit(now)
      fit("rho", format(rho), now, c(f$tau2[1L], f$omega2[1L]))
    }
    if (d$K - p > 1L) f <- aw_meta_fit(d, drop = seq_len(d$K))
    if (d$K - p > 1L) for (i in seq_len(d$K)) if (is.finite(f$tau2[i])) {
      use <- d$study != i
      now <- d
      now[c("y", "v", "size")] <- lapply(d[c("y", "v", "size")], `[`, use)
      now$X <- d$X[use, , drop = FALSE]
      now$study <- match(d$study[use], unique(d$study[use]))
      now$K <- d$K - 1L
      now$n <- sum(use)
      fit("without", label[i], now, c(f$tau2[i], f$omega2[i]))
    }
  }
  do.call(rbind, rows)
}

# ---- The conclusion in words --------------------------------------------------------------------

aw_meta_verdict <- function(x) {
  alpha <- aw_its_alpha(x$level)
  s <- x$scale
  num <- function(v) aw_meta_number(s$from(v))
  sure <- paste0(format(100 * x$level), "% confidence interval ")
  e <- x$estimates
  h <- x$heterogeneity
  studies <- if (is.null(x$data$several)) "studies" else "effects"
  alike <- stats::pchisq(h$Q, h$df)
  say <- character()
  holds <- character()
  if (x$single) {
    shown <- !is.na(e$p.value) && e$p.value < alpha
    limits <- paste0("(", sure, num(e$lower), " to ", num(e$upper), if (!is.na(e$p.value)) paste0(", ", aw_its_pvalue(e$p.value)), ")")
    say["mean"] <- if (shown || is.na(e$p.value)) paste0("The mean ", s$name, " is ", num(e$estimate), " ", limits, ".")
                   else paste0("An effect is not shown: the mean ", s$name, " is ", num(e$estimate), " ", limits, ".")
    if (!is.null(x$repeated)) {
      k <- aw_meta_holds(e, x$repeated, alpha, x$data$K)
      holds["mean"] <- names(k)
      say["holds"] <- k
    }
    n <- x$new.study
    other <- (n[["lower"]] < 0) != (n[["upper"]] < 0)
    range <- paste0("between ", num(n[["lower"]]), " and ", num(n[["upper"]]))
    say["differ"] <- paste0(if (h$p.value < 0.05) paste0("The ", studies, " differ by more than chance (", aw_its_pvalue(h$p.value), "): in")
                            else if (alike < 0.025) paste0("The ", studies, " are more alike than chance explains (", aw_its_pvalue(alike), "): are the sampling variances right? In")
                            else paste0("It is not shown that the ", studies, " differ by more than chance (", aw_its_pvalue(h$p.value), "), but this can be missed: in"),
                            " a new study the ", s$name, " can lie ", range, if (!is.na(e$p.value) && shown) if (other) ", so no effect or the opposite one is possible there too" else ", in the same direction", ".")
  } else {
    for (j in setdiff(seq_len(nrow(e)), if ("(Intercept)" %in% row.names(e)) 1L)) {
      v <- e[j, ]
      k <- row.names(e)[j]
      w <- x$data$words[[j]]
      size <- function(b) aw_meta_number(if (w$kind == "mean") s$from(b) else if (s$ratio) exp(b) else b)
      range <- paste0(" (", sure, size(v$lower), " to ", size(v$upper), if (!is.na(v$p.value)) paste0(", ", aw_its_pvalue(v$p.value)), ").")
      shown <- !is.na(v$p.value) && v$p.value < alpha
      with <- paste0("ith `", w$name, "` = ", w$level)
      now <- paste0(switch(w$kind,
        mean = paste0("W", with, if (shown || is.na(v$p.value)) paste0(" the mean ", s$name, " is ") else paste0(" an effect is not shown: the mean ", s$name, " is "), size(v$estimate)),
        level = paste0(if (shown) paste0("W", with, " the effect differs from that with ", w$first) else paste0("It is not shown that the effect w", with, " differs from that with ", w$first), ": ",
                       if (s$ratio) paste0("the ", s$name, " is ", size(v$estimate), " times as large") else paste0("the difference is ", size(v$estimate))),
        paste0(if (!shown) "It is not shown that ", "`", k, "` changes the effect: one unit more ", if (s$ratio) paste("multiplies the", s$name, "by ") else "changes it by ", size(v$estimate))), range)
      share <- if (is.null(x$test$share)) 0 else x$test$share[j]
      if (share > 0.8) now <- paste0(now, if (share > 1 - 1e-9) " Only" else " Nearly only", " one study says something about this: ", x$test$main[j], ".")
      if (!is.null(x$repeated) && share <= 1 - 1e-9) {
        h1 <- aw_meta_holds(v, x$repeated[x$repeated$coef == j, ], alpha, x$data$K)
        holds[k] <- names(h1)
        if (nzchar(h1)) now <- paste(now, h1)
      }
      say[k] <- now
    }
    if (length(x$joint$which) > 1L && "(Intercept)" %in% row.names(e)) say["joint"] <- paste0("Together the moderators ", if (x$joint$p.value < alpha) "explain differences between the studies (" else "do not clearly explain differences between the studies (", aw_its_pvalue(x$joint$p.value), ").")
    if (!is.na(x$explained)) say["explained"] <- paste0(if (sum(row.names(e) != "(Intercept)") > 1L) "They account for " else "It accounts for ", round(100 * x$explained), "% of the variance between the ", studies, "; ", if (h$p.value < 0.05) paste0("what is left is more than chance (", aw_its_pvalue(h$p.value), ").")
                                                   else if (alike < 0.025) paste0("what is left is less than chance explains (", aw_its_pvalue(alike), "): are the sampling variances right?")
                                                   else paste0("it is not shown that more than chance is left (", aw_its_pvalue(h$p.value), ")."))
  }
  if (!is.null(x$checks)) {
    b <- x$small
    if (is.null(b)) {
      if (x$single) say["small"] <- "With so few studies, or studies of equal size, a bias from unpublished small studies cannot be seen."
    } else if (b$p.value < alpha) {
      stronger <- x$single && sign(b$slope) == sign(e$estimate)
      say["small"] <- paste0("Small studies show ", if (!x$single) "other" else if (stronger) "stronger" else "weaker", " effects than large ones (", aw_its_pvalue(b$p.value), "); unpublished results can be the reason.",
                             if (!is.null(b$large)) paste0(" For a very large study the ", s$name, " would be ", num(b$large[["estimate"]]), " (", num(b$large[["lower"]]), " to ", num(b$large[["upper"]]), ")."))
    } else say["small"] <- paste0("It is not shown that small studies have other effects than large ones (", aw_its_pvalue(b$p.value), ").")
    q <- x$selection
    if (!is.null(q) && x$single && !is.na(e$p.value) && shown && q[["limit"]] > 1) {
      say["selection"] <- if (is.finite(q[["limit"]])) paste0("Selective publication alone could explain the effect only if significant results were published at least ", format(signif(q[["limit"]], 2)), " times as often as others.")
                          else "Selective publication of significant results alone cannot explain the effect, however strong it is."
    }
  }
  x$conclusion <- list(holds = holds)
  x$verdict <- unname(say)
  x
}

# Is the conclusion of the K studies the same with the other choices?
aw_meta_holds <- function(e, z, alpha, K) {
  if (is.na(e$p.value)) {
    far <- z$estimate < e$lower | z$estimate > e$upper
    return(if (any(far)) c(no = paste0("But it depends on the choices: it is outside of these limits ", aw_meta_cases(z[far, ], FALSE), ".")) else c(yes = ""))
  }
  shown <- e$p.value < alpha
  turned <- sign(z$estimate) != sign(e$estimate)
  far <- z$estimate < e$lower | z$estimate > e$upper
  bad <- if (shown) z$p.value >= alpha | turned else z$p.value < alpha
  if (!any(bad)) {
    same <- c(tau2 = "with every amount of heterogeneity that fits the data", rho = "with other correlations within the studies", signs = "without the normal distribution", without = "without any single study")
    # Without the only study of a group, for example, the model has no estimates.
    if (sum(z$kind == "without") < K) same["without"] <- "without any single study that can be left out"
    same <- same[names(same) %in% z$kind]
    return(c(yes = paste0("This is the same ", sub(", ([^,]*)$", " and \\1", paste(same, collapse = ", ")), ".")))
  }
  z <- z[bad, ]
  z <- z[order(if (shown) -z$p.value else z$p.value), ]
  if (!shown) return(c(weaker = paste0("But there would be an effect ", aw_meta_cases(z, TRUE), ".")))
  if (any(turned & bad & far)) return(c(no = paste0("But the conclusion depends on the choices: it is another one ", aw_meta_cases(z, TRUE), ".")))
  # One study less is also less evidence.
  c(weaker = paste0(if (all(z$kind == "without")) "But it needs all of the studies" else "The evidence is not strong", ": chance can explain it ", aw_meta_cases(z, TRUE), "."))
}

# Both variances in words.
aw_meta_both <- function(tau2, omega2) {
  paste(aw_meta_number(tau2), "between and", aw_meta_number(omega2), "within studies")
}

# The choices in words: of each kind the most different one, of the studies up to three.
aw_meta_cases <- function(z, p) {
  what <- paste0(z$what, if (p) paste0(" (", vapply(z$p.value, aw_its_pvalue, ""), ")"))
  one <- function(kind) {
    w <- what[z$kind == kind]
    n <- length(w)
    if (kind != "without") return(paste0(c(tau2 = "with a heterogeneity (tau2) of ", rho = "with the correlation ", signs = "")[[kind]], w[1L]))
    if (n > 4L) w <- c(w[1:3], paste("one of", n - 3L, "others"))
    n <- length(w)
    paste0("without ", if (n > 1L) paste0(paste(w[-n], collapse = ", "), " or "), w[n])
  }
  paste(vapply(unique(z$kind), one, ""), collapse = ", and ")
}

# ---- The main function ------------------------------------------------------------------------------

#' Meta-analysis: what do the studies say together?
#'
#' Combines the effects of several studies: the mean effect with its limits, how much the
#' studies differ, what to expect in a new study, and which properties of the studies
#' (`moderators`) explain the differences. A study can have several effects (`study`).
#'
#' **Limits that hold with few studies.** The usual limits of a meta-analysis are right
#' only for many studies. In simulated meta-analyses of 3 to 20 studies without an effect,
#' the usual method (DerSimonian and Laird, with the normal distribution) finds one in
#' up to 34% of the cases and that of Hartung and Knapp in up to 26%, not in 5%.
#' `aw_meta()` does so in at most 6%
#' ([design record](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0023-meta-analysis.md)).
#'
#' - **Ten studies or more, mean effect:** without a mean effect, each study's effect could
#'   as well have had the other sign (Follmann and Proschan, 1999). The p-value is the
#'   share of all combinations of signs whose test statistic is as large as the observed
#'   one. This holds whatever the heterogeneity and, for studies with several effects,
#'   whatever their correlation, when the true effects lie symmetrically around their mean.
#' - **Fewer studies, and moderators that are the same for all effects of a study:** the t
#'   value of Knapp and Hartung (2003), whose distribution comes from `B` simulated data sets
#'   for every heterogeneity that fits the data; the largest p-value counts (Berger and Boos,
#'   1994). Such moderators compare whole studies, so if studies have several effects, those
#'   of each study are averaged first.
#' - **Moderators that differ within studies:** two tests, of which the more careful one
#'   counts. One flips the signs of whole studies in the model with the tested value (the wild
#'   bootstrap; Joshi, Pustejovsky and Beretvas, 2022). The other one has robust standard
#'   errors with corrections for few studies (Bell and McCaffrey, 2002; Tipton, 2015;
#'   Pustejovsky and Tipton, 2018). Where one study alone decides about a coefficient, for
#'   example the only one in which the moderator differs, nothing is known: p = 1 and no limits.
#'
#' **What to expect in a new study** is often the real question: a mean effect above zero
#' does not say that the effect is above zero everywhere. The limits for a new study count
#' that the heterogeneity itself is not known exactly (Nagashima, Noma and Furukawa, 2019),
#' and always include the limits of the mean effect.
#'
#' **Does the conclusion hold?** With `checks`, the analysis is repeated with every
#' heterogeneity that fits the data, with other correlations within the studies, without
#' each of the studies and without assuming a normal distribution. (For few studies and for
#' moderators, the test for a given heterogeneity is the t test that is exact if this is
#' the true one; its p-value is never smaller than the main one, which counts that nobody
#' knows the heterogeneity.) The verdict says whether the conclusion is the same, whether
#' only the evidence is weaker, or whether it depends on the choice. For the mean effect of
#' studies with one effect each, there are also the mean effects of all subsets of at least
#' half of the studies (Olkin, Dahabreh and Trikalinos, 2012), the number of studies that
#' seem to be missing on one side (Duval and Tweedie, 2000), and how much more often
#' significant results must have been published to explain the effect (Mathur and
#' VanderWeele, 2020). From ten studies on, a test compares small and large studies, with a
#' measure of their size that does not contain the effect itself, which makes Egger's test
#' go wrong (Pustejovsky and Rodgers, 2019), and the effect of a very large study is given.
#' A study with several effects counts with the average size of them.
#'
#' **Several effects per study.** The model has a variance between studies and one within
#' them, and the sampling errors of a study have the correlation `rho` (Pustejovsky and
#' Tipton, 2022). Where the effects of each study are averaged first, the p-values and limits
#' hold for every correlation.
#'
#' @param data A data frame with one row for each effect, for example from [aw_effect()].
#' @param moderators Properties of the studies that may explain their differences, as a
#'   formula: `~ year + region`.
#' @param study What belongs together when studies have several effects: a column of `data`
#'   (or a vector) with the name or number of the study.
#' @param labels The names of the studies, for output and plots.
#' @param effect,variance,se,size The effects, their sampling variances or standard errors,
#'   and a measure of the studies' sizes for the test of small studies (see [aw_effect()]), if
#'   they are not in the columns `effect`, `variance` and `size` of `data`.
#' @param measure The kind of effect, see [aw_effect()]. Ratios, correlations and proportions
#'   are analysed as logarithms, Fisher's z and logits, and shown as ratios, correlations and
#'   proportions. Mean proportions have limits, but no p-value.
#' @param level The probability of the confidence intervals.
#' @param B The number of simulated data sets or combinations of signs. Up to 13 studies all
#'   combinations are used, and with more than 80 studies fewer data sets, at least 999.
#' @param rho The assumed correlation of the sampling errors within a study; the checks try
#'   others.
#' @param checks Repeat the analysis with other choices.
#' @return A list of class `"aw_meta"`: `estimates` has the mean effect or the coefficients of
#'   the moderators, with standard errors, limits and p-values, on the scale of the analysis
#'   (logarithms of ratios, Fisher's z); `new.study` the limits for the effect in a new study;
#'   `groups` the mean effects of the groups when the only moderator is a factor;
#'   `heterogeneity` the variance between the true effects of the studies (`tau2`; within
#'   studies `omega2`) with limits, `I2` and the test Q; `explained` the share of this variance
#'   that the moderators explain; `usual` what the usual analyses give; `repeated`,
#'   `subsets`, `small`, `filled` and `selection` the checks; `verdict` the conclusion in words,
#'   and `conclusion$holds` whether it holds (`"yes"`, `"weaker"`, `"no"`). [coef()],
#'   [confint()], [logLik()], [nobs()], [predict()] and [plot()] work.
#' @references
#' Bell, R. M., & McCaffrey, D. F. (2002). Bias reduction in standard errors for linear
#' regression with multi-stage samples. *Survey Methodology*, 28(2), 169-181.
#'
#' Berger, R. L., & Boos, D. D. (1994). P values maximized over a confidence set for the
#' nuisance parameter. *Journal of the American Statistical Association*, 89(427), 1012-1016.
#'
#' Duval, S., & Tweedie, R. (2000). Trim and fill: A simple funnel-plot-based method of
#' testing and adjusting for publication bias in meta-analysis. *Biometrics*, 56(2), 455-463.
#'
#' Follmann, D. A., & Proschan, M. A. (1999). Valid inference in random effects
#' meta-analysis. *Biometrics*, 55(3), 732-737.
#'
#' Joshi, M., Pustejovsky, J. E., & Beretvas, S. N. (2022). Cluster wild bootstrapping to
#' handle dependent effect sizes in meta-analysis with a small number of studies. *Research
#' Synthesis Methods*, 13(4), 457-477.
#'
#' Knapp, G., & Hartung, J. (2003). Improved tests for a random effects meta-regression with a
#' single covariate. *Statistics in Medicine*, 22(17), 2693-2710.
#'
#' Mathur, M. B., & VanderWeele, T. J. (2020). Sensitivity analysis for publication bias in
#' meta-analyses. *Journal of the Royal Statistical Society Series C*, 69(5), 1091-1119.
#'
#' Nagashima, K., Noma, H., & Furukawa, T. A. (2019). Prediction intervals for random-effects
#' meta-analysis: A confidence distribution approach. *Statistical Methods in Medical
#' Research*, 28(6), 1689-1702.
#'
#' Olkin, I., Dahabreh, I. J., & Trikalinos, T. A. (2012). GOSH - a graphical display of study
#' heterogeneity. *Research Synthesis Methods*, 3(3), 214-223.
#'
#' Peters, J. L., Sutton, A. J., Jones, D. R., Abrams, K. R., & Rushton, L. (2008).
#' Contour-enhanced meta-analysis funnel plots help distinguish publication bias from other
#' causes of asymmetry. *Journal of Clinical Epidemiology*, 61(10), 991-996.
#'
#' Pustejovsky, J. E., & Rodgers, M. A. (2019). Testing for funnel plot asymmetry of
#' standardized mean differences. *Research Synthesis Methods*, 10(1), 57-71.
#'
#' Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for cluster-robust variance
#' estimation and hypothesis testing in fixed effects models. *Journal of Business & Economic
#' Statistics*, 36(4), 672-683.
#'
#' Pustejovsky, J. E., & Tipton, E. (2022). Meta-analysis with robust variance estimation:
#' Expanding the range of working models. *Prevention Science*, 23(3), 425-438.
#'
#' Tipton, E. (2015). Small sample adjustments for robust variance estimation with
#' meta-regression. *Psychological Methods*, 20(3), 375-393.
#'
#' Viechtbauer, W. (2007). Confidence intervals for the amount of heterogeneity in
#' meta-analysis. *Statistics in Medicine*, 26(1), 37-52.
#' @seealso [aw_effect()], [predict.aw_meta()]
#' @examples
#' # Does a vaccine protect against tuberculosis? Thirteen trials (Colditz et al., 1994):
#' # cases and persons with and without the vaccine, and the distance from the equator.
#' bcg <- data.frame(
#'   cases = c(4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27),
#'   vaccinated = c(123, 306, 231, 13598, 5069, 1541, 2545, 88391, 7499, 1716, 50634, 2498, 16913),
#'   cases0 = c(11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29),
#'   others = c(139, 303, 220, 12867, 5808, 1451, 629, 88391, 7277, 1665, 27338, 2341, 17854),
#'   latitude = c(44, 55, 42, 52, 13, 44, 19, 13, 27, 42, 18, 33, 33))
#' trials <- aw_effect("RR", cases, vaccinated, cases0, others, data = bcg)
#' set.seed(1)
#' all <- aw_meta(trials)
#' all
#' plot(all)
#' plot(all, "funnel")
#'
#' # Does it protect better far from the equator?
#' climate <- aw_meta(trials, ~ latitude, B = 999, checks = FALSE)
#' climate
#' predict(climate, data.frame(latitude = c(10, 50)))
#' @export
aw_meta <- function(data = NULL, moderators = NULL, study = NULL, labels = NULL, effect = NULL, variance = NULL, se = NULL, size = NULL, measure = attr(data, "measure"),
                    level = 0.95, B = 4999L, rho = 0.6, checks = TRUE) {
  call <- match.call()
  here <- parent.frame()
  column <- function(arg, name) {
    v <- eval(arg, if (is.data.frame(data)) data, here)
    if (is.null(v) && !is.null(name) && is.data.frame(data)) data[[name]] else v
  }
  if (!is.null(data) && !is.data.frame(data)) stop("`data` must be a data frame, for example the result of aw_effect().", call. = FALSE)
  if (!is.null(measure) && (!is.character(measure) || length(measure) != 1L || !measure %in% names(aw_meta_scales))) stop("`measure` must be one of ", paste0("\"", names(aw_meta_scales), "\"", collapse = ", "), ".", call. = FALSE)
  if (!is.numeric(B) || length(B) != 1L || is.na(B)) stop("`B` must be one whole number.", call. = FALSE)
  aw_its_enough(B, level)
  if (!is.numeric(rho) || length(rho) != 1L || is.na(rho) || rho < 0 || rho > 0.99) stop("`rho`, the correlation of the sampling errors within a study, must be one number from 0 to 0.99.", call. = FALSE)
  s <- column(substitute(se), NULL)
  d <- aw_meta_data(column(substitute(effect), "effect"), column(substitute(variance), "variance"), s, column(substitute(study), NULL), column(substitute(labels), NULL), column(substitute(size), "size"),
                    moderators, if (is.data.frame(data)) data else here, measure, rho)
  B <- as.integer(B)
  # predict() needs the same random numbers again.
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) set.seed(NULL)
  seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  single <- identical(d$names, "(Intercept)")
  m <- if (single) aw_meta_mean(d, level, B) else aw_meta_coefs(d, level, B)
  h <- aw_meta_hetero(m$data, m$fit, level)
  shown <- if (is.null(m$whole)) h else aw_meta_hetero(m$whole$data, m$whole$fit, level)
  # A proportion of zero, or one of a half, is not the absence of an effect: no test.
  untested <- if (!is.null(measure) && measure %in% c("PLO", "PR")) d$names == "(Intercept)" | vapply(d$words, function(w) w$kind == "mean", NA) else logical(length(d$names))
  m$p.value[untested] <- NA_real_
  if (all(untested[m$joint])) m$p.joint <- NA_real_
  # What only rounding makes different from zero is zero.
  tidy <- function(v, by) ifelse(is.finite(by) & abs(v) < 1e-10 * by, 0, v)
  wide <- m$upper - m$lower
  m$estimate <- tidy(m$estimate, m$se)
  m$lower <- tidy(m$lower, wide)
  m$upper <- tidy(m$upper, wide)
  out <- list(estimates = data.frame(estimate = m$estimate, se = m$se, lower = m$lower, upper = m$upper, p.value = m$p.value, row.names = if (single) "mean" else d$names),
              heterogeneity = shown[setdiff(names(shown), c("quantile", "fits"))], scale = aw_meta_show(measure), single = single, kind = m$kind, data = d, test = m, call = call, level = level, B = B, measure = measure, seed = seed)
  if (single) {
    # Where the mean effect can be, the effect in a new study can be too.
    n <- aw_meta_new(m$data, m$fit, h, 1, level)
    out$new.study <- c(lower = min(n[["lower"]], m$lower), upper = max(n[["upper"]], m$upper))
    out$usual <- aw_meta_usual(d, level)
  } else {
    out$usual <- aw_meta_usual(d, level)
    out$joint <- list(which = m$joint, F = m$F, p.value = m$p.joint)
    out$groups <- m$groups
    out$usual[, untested] <- NA_real_
    zero <- d
    zero$X <- matrix(1, d$n, 1L)
    t0 <- aw_meta_fit(zero)
    t0 <- t0$tau2[1L] + t0$omega2[1L]
    out$explained <- if (t0 > 0 && (is.null(m$data$ways) || !is.null(m$whole))) max(0, 1 - (shown$tau2 + if (is.null(shown$omega2)) 0 else shown$omega2) / t0) else NA_real_
  }
  if (isTRUE(checks)) {
    out$repeated <- (if (single) aw_meta_repeat else aw_meta_repeat_coefs)(m, h, level, B)
    j <- if (single) rep(1L, nrow(out$repeated)) else out$repeated$coef
    out$repeated$p.value[untested[j]] <- NA_real_
    out$repeated$estimate <- tidy(out$repeated$estimate, m$se[j])
    out$small <- aw_meta_small(d, level, B)
    out$checks <- TRUE
    if (single && is.null(d$several)) {
      out$filled <- aw_meta_fill(d$y, d$v)
      out$selection <- aw_meta_selection(d$y, d$v, m$fit$tau2[1L], m$estimate, level)
      out$subsets <- aw_meta_subsets(d$y, d$v)
    }
  }
  aw_meta_verdict(structure(out, class = "aw_meta"))
}

# ---- Methods -------------------------------------------------------------------------------------------

#' @export
print.aw_meta <- function(x, digits = 3, ...) {
  d <- x$data
  s <- x$scale
  big <- function(v) format(v, big.mark = ",")
  cat("Meta-analysis of ", if (!is.null(d$several)) paste0(big(d$n), " effects from "), big(d$K), " studies: ", s$name, if (d$omitted) paste0(" (", d$omitted, if (d$omitted > 1L) " rows" else " row", " with missing values left out)"), "\n",
      "Random effects (REML); limits and p-values from ",
      if (x$kind == "normal") "simulated data for every heterogeneity that fits" else paste0(big(x$test$flips), " combinations of the studies' signs"), if (x$kind == "wild") " and\nrobust standard errors (CR2): the more careful one counts", "\n",
      if (!is.null(x$test$data$ways)) paste0(if (d$K < 10L) "Few studies: t" else "T", "he effects of each study are averaged first\n"), "\n", sep = "")
  pv <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", vapply(signif(p, 2), format, "", scientific = FALSE)))
  lim <- paste0(format(100 * c(1 - x$level, 1 + x$level) / 2, trim = TRUE), "%")
  num <- function(v, from = s$from) aw_meta_number(from(v), digits)
  e <- x$estimates
  h <- x$heterogeneity
  first <- paste0(toupper(substr(s$name, 1L, 1L)), substring(s$name, 2L))
  if (x$single) {
    n <- x$new.study
    tab <- cbind(c(num(e$estimate), ""), c(num(e$lower), num(n[["lower"]])), c(num(e$upper), num(n[["upper"]])), c(pv(e$p.value), ""))
    dimnames(tab) <- list(c("Mean effect", "Effect in a new study"), c(first, lim, "p"))
    if (is.na(e$p.value)) tab <- tab[, 1:3]
  } else {
    tab <- cbind(num(e$estimate, identity), num(e$se, identity), num(e$lower, identity), num(e$upper, identity), pv(e$p.value))
    dimnames(tab) <- list(row.names(e), c(if (s$ratio) paste("Log", s$name) else "Coefficient", "Std. Error", lim, "p"))
  }
  print(tab, quote = FALSE, right = TRUE)
  if (!is.null(x$groups)) {
    g <- x$groups
    tab <- cbind(num(g$estimate), num(g$lower), num(g$upper))
    dimnames(tab) <- list(paste(d$words[[2L]]$name, "=", row.names(g)), c(paste("Mean", s$name), lim))
    cat("\n")
    print(tab, quote = FALSE, right = TRUE)
  }
  cat("\nHeterogeneity", if (!x$single) " left", ": tau ", num(sqrt(h$tau2), identity), if (!is.null(h$omega2)) paste0(" between and ", num(sqrt(h$omega2), identity), " within studies, together ", num(sqrt(h$total), identity)),
      " (", num(sqrt(h$lower), identity), " to ", num(sqrt(h$upper), identity), "), I2 ", round(100 * h$I2), "%, Q(", h$df, ") = ", num(h$Q, identity), ", ", aw_its_pvalue(h$p.value), "\n", sep = "")
  if (!x$single && length(x$joint$which) > 1L && "(Intercept)" %in% row.names(e)) cat("All moderators together: ", aw_its_pvalue(x$joint$p.value), "\n", sep = "")
  if (x$single || any(!is.na(x$usual))) {
    u <- x$usual
    if (x$single) {
      tab <- cbind(num(u$estimate), num(u$lower), num(u$upper), pv(u$p.value))
      dimnames(tab) <- list(row.names(u), c(first, lim, "p"))
      if (is.na(e$p.value)) tab <- tab[, 1:3]
      cat("\nUsual analyses, for comparison\n")
    } else {
      tab <- array(pv(t(u)), c(ncol(u), nrow(u)), list(colnames(u), row.names(u)))
      cat("\nUsual p-values, for comparison\n")
    }
    print(tab, quote = FALSE, right = TRUE)
  }
  if (!is.null(x$repeated)) {
    z <- x$repeated
    span <- function(v) paste(unique(v), collapse = " to ")
    line <- function(z, name) if (nrow(z)) c(name, span(num(range(z$estimate), if (x$single) s$from else identity)), span(pv(range(z$p.value))))
    what <- c(tau2 = "every heterogeneity that fits", rho = "other correlations within studies", signs = "without the normal distribution", without = "without one study")
    cat("\nThe same with other choices\n")
    for (j in if (x$single) 1L else setdiff(seq_len(nrow(e)), if ("(Intercept)" %in% row.names(e)) 1L)) {
      now <- if (x$single) z else z[z$coef == j, ]
      tab <- do.call(rbind, lapply(names(what), function(k) line(now[now$kind == k, ], what[[k]])))
      if (!is.null(x$subsets) && x$single) tab <- rbind(tab, c(paste0(if (x$subsets$all) "all " else "", big(length(x$subsets$estimate)), " subsets of at least half of them"), span(num(stats::quantile(x$subsets$estimate, c(0.025, 0.975), names = FALSE))), ""))
      if (!is.null(x$small$large)) tab <- rbind(tab, c("very large study", num(x$small$large[["estimate"]]), ""))
      if (!is.null(x$filled) && x$filled$missing) tab <- rbind(tab, c(paste(x$filled$missing, if (x$filled$missing > 1L) "studies" else "study", "added (trim and fill)"), num(x$filled$estimate), ""))
      out <- tab[, 2:3, drop = FALSE]
      dimnames(out) <- list(tab[, 1L], c(if (x$single) first else row.names(e)[j], "p"))
      print(if (all(is.na(now$p.value))) out[, 1L, drop = FALSE] else out, quote = FALSE, right = TRUE)
    }
  }
  cat("\n", paste(strwrap(paste(x$verdict[nzchar(x$verdict)], collapse = " "), 90L), collapse = "\n"), "\n", sep = "")
  invisible(x)
}

#' @export
coef.aw_meta <- function(object, ...) stats::setNames(object$estimates$estimate, row.names(object$estimates))

#' @export
confint.aw_meta <- function(object, parm = NULL, level = object$level, ...) {
  if (!isTRUE(all.equal(level, object$level))) stop("The limits of this analysis are for the level ", object$level, "; repeat it with `level = ", format(level), "`.", call. = FALSE)
  out <- as.matrix(object$estimates[c("lower", "upper")])
  colnames(out) <- paste(format(100 * c(1 - level, 1 + level) / 2, trim = TRUE), "%")
  if (is.null(parm)) out else out[parm, , drop = FALSE]
}

#' @export
nobs.aw_meta <- function(object, ...) object$data$n

# The restricted likelihood, with the constant that metafor adds.
#' @export
logLik.aw_meta <- function(object, ...) {
  d <- object$test$data
  p <- ncol(d$X)
  structure(object$test$fit$loglik[1L] - (d$n - p) / 2 * log(2 * pi), df = p + if (is.null(d$several)) 1L else 2L, nobs = d$n - p, class = "logLik")
}

# Evaluates `expr` with the random numbers that follow `seed`, and leaves those of the
# session as they were.
aw_meta_again <- function(seed, expr) {
  old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (is.null(old)) rm(list = ".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()))
  assign(".Random.seed", seed, envir = globalenv())
  expr
}

#' The mean effect of studies with given properties
#'
#' The mean effect that a meta-analysis with moderators expects for studies with the
#' properties in `newdata`, and the limits for the effect of one new study of that kind.
#'
#' @param object A meta-analysis of [aw_meta()].
#' @param newdata A data frame with values of the moderators; not needed without moderators.
#' @param transform Give ratios, correlations and proportions as such; `FALSE` gives them on
#'   the scale of the analysis (logarithms, Fisher's z).
#' @param ... Not used.
#' @return A data frame: the mean effect `estimate` with the limits `lower` and `upper`, and
#'   the limits `new.lower` and `new.upper` for a new study.
#' @seealso [aw_meta()]
#' @examples
#' studies <- data.frame(effect = c(0.1, 0.4, 0, 0.7, 0.3, 0.8, 0.5, 1.1), variance = 0.02,
#'                       years = c(1, 2, 2, 4, 5, 5, 7, 8))
#' predict(aw_meta(studies, ~ years, B = 999, checks = FALSE), data.frame(years = c(2, 6)))
#' @export
predict.aw_meta <- function(object, newdata = NULL, transform = TRUE, ...) {
  d <- object$test$data
  m <- object$test
  level <- object$level
  from <- if (transform) object$scale$from else identity
  whole <- if (is.null(m$whole)) m else m$whole
  if (object$single) {
    e <- object$estimates
    n <- object$new.study
    out <- data.frame(estimate = e$estimate, lower = e$lower, upper = e$upper, new.lower = n[["lower"]], new.upper = n[["upper"]])
  } else {
    if (is.null(newdata)) stop("`newdata` must be a data frame with values of the moderators.", call. = FALSE)
    X0 <- stats::model.matrix(d$terms, stats::model.frame(d$terms, newdata, xlev = d$xlev), contrasts.arg = d$contrasts)
    if (m$kind == "normal") {
      w <- aw_meta_worst(aw_meta_again(object$seed, aw_meta_draws(d$v, d$X, t(X0), B = object$B, ways = d$ways, y = d$y, level = level)), d$y, level)
      t <- aw_meta_t(d$y, d$v, d$X, t(X0))
      # Without an intercept the effect can be zero by the model.
      half <- vapply(seq_len(nrow(X0)), function(i) if (all(X0[i, ] == 0)) 0 else t$se[1L, i] * w$limit(i), 0)
      r <- rbind(t$estimate[1L, ], t$estimate[1L, ] - half, t$estimate[1L, ] + half)
    } else {
      S <- aw_meta_again(object$seed, aw_meta_signs(d$K, object$B))
      r <- vapply(seq_len(nrow(X0)), function(i) aw_meta_line(d, m$fit, S, X0[i, ], level), numeric(3L))
    }
    # What only rounding makes different from zero is zero.
    wide <- rep(r[3L, ] - r[2L, ], each = 3L)
    r[is.finite(wide) & abs(r) < 1e-10 * wide] <- 0
    h <- aw_meta_hetero(whole$data, whole$fit, level)
    n <- vapply(seq_len(nrow(X0)), function(i) aw_meta_new(whole$data, whole$fit, h, X0[i, ], level), numeric(2L))
    out <- data.frame(estimate = r[1L, ], lower = r[2L, ], upper = r[3L, ], new.lower = pmin(n[1L, ], r[2L, ]), new.upper = pmax(n[2L, ], r[3L, ]), row.names = row.names(newdata))
  }
  out[] <- lapply(out, from)
  out
}

# Tick marks at round values of the scale that is shown.
aw_meta_ticks <- function(limits, s) {
  at <- if (s$ratio) {
    v <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000)
    v <- v[log(v) >= limits[1L] & log(v) <= limits[2L]]
    if (length(v) > 7L) v[v %in% 10^(-3:3)] else if (length(v) > 2L) v else pretty(exp(limits), 5L)
  } else pretty(s$from(limits), 5L)
  x <- suppressWarnings(s$to(at))
  ok <- is.finite(x) & x >= limits[1L] & x <= limits[2L]
  list(at = x[ok], labels = format(at[ok], trim = TRUE, drop0trailing = TRUE, scientific = FALSE))
}

#' @rdname aw_meta
#' @param x A meta-analysis of [aw_meta()].
#' @param type The figure: the effects of all studies with the mean effect and the limits for a
#'   new study (`"forest"`); the effects against their standard errors, with the region where a
#'   single study is not significant in white and the studies that seem to be missing as white
#'   points (`"funnel"`; Peters et al., 2008); or the mean effects of all subsets of the
#'   studies (`"subsets"`).
#' @param sort Put the studies in the order of their effects.
#' @param xlab,cex,... Arguments for the figure: the title of the axis, the size of the letters
#'   and what [plot()] takes.
#' @export
plot.aw_meta <- function(x, type = c("forest", "funnel", "subsets"), sort = FALSE, xlab = NULL, cex = 1.2, ...) {
  type <- match.arg(type)
  s <- x$scale
  d <- x$data
  if (is.null(xlab)) xlab <- paste0(toupper(substr(s$name, 1L, 1L)), substring(s$name, 2L))
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old))
  graphics::par(cex = 1, font.lab = 2, mgp = c(2.6, 0.7, 0))
  none <- !(!is.null(x$measure) && x$measure %in% c("PLO", "PR"))
  q <- stats::qnorm((1 + x$level) / 2)
  axis <- function(limits) {
    t <- aw_meta_ticks(limits, s)
    graphics::axis(1, at = t$at, labels = t$labels, cex.axis = cex, font = 2)
  }
  if (type == "forest") {
    o <- if (sort) order(d$y) else order(d$rows)
    if (!is.null(d$several) && !sort) o <- o[order(match(d$study[o], unique(d$study[o])))]
    y <- d$y[o]
    half <- q * sqrt(d$v[o])
    label <- d$label[o]
    if (!is.null(d$several) && !sort) label[duplicated(d$study[o])] <- ""
    n <- length(y)
    last <- if (x$single) 2L else 0L
    num <- function(v) ifelse(abs(s$from(v)) >= 1e4, aw_meta_number(s$from(v)), sub("^-(0\\.0+)$", "\\1", formatC(s$from(v), format = "f", digits = 2L)))
    text <- paste0(num(y), " [", num(y - half), ", ", num(y + half), "]")
    e <- x$estimates
    if (x$single) {
      label <- c(label, "Mean effect", "New study")
      text <- c(text, paste0(num(e$estimate), " [", num(e$lower), ", ", num(e$upper), "]"), paste0("[", num(x$new.study[["lower"]]), ", ", num(x$new.study[["upper"]]), "]"))
    }
    rows <- n + last + (last > 0L)
    # The letters shrink when there are many rows, and the margins follow the longest text.
    line <- (graphics::par("din")[2L] - 0.9) / (rows + 1)
    cex <- min(cex, 0.95 * line / graphics::par("csi"))
    wide <- function(t, font) max(graphics::strwidth(t, "inches", cex = cex, font = font)) + 0.15
    cex <- cex * min(1, 0.7 * graphics::par("din")[1L] / (wide(label, 2) + wide(text, 1)))
    graphics::par(mai = c(0.75 * max(1, cex), wide(label, 2), 0.1, wide(text, 1)))
    mean <- if (x$single) c(e$lower, e$upper)
    mean <- mean[is.finite(mean)]
    limits <- range(y - half, y + half, mean, if (none) 0)
    # Wide limits of single studies are cut, marked by an arrow.
    span <- stats::quantile(c(y - half, y + half), c(0.04, 0.96), names = FALSE)
    limits <- c(max(limits[1L], span[1L] - diff(span) / 2), min(limits[2L], span[2L] + diff(span) / 2))
    limits <- range(limits, mean)
    at <- c(seq_len(n), if (last) n + 1L + seq_len(last))
    graphics::plot(NA, xlim = limits, ylim = c(max(at) + 0.6, 0.4), xaxt = "n", yaxt = "n", xlab = "", ylab = "", bty = "n", ...)
    axis(limits)
    graphics::title(xlab = xlab, cex.lab = cex)
    if (none) graphics::segments(0, 0.4, 0, max(at) + 0.6, lty = 2, lwd = 1.5, col = "grey40")
    box <- graphics::par("usr")[1:2]
    graphics::segments(pmax(y - half, box[1L]), seq_len(n), pmin(y + half, box[2L]), seq_len(n), lwd = 2, col = "grey30")
    short <- 0.03 * diff(box)
    for (i in which(y - half < box[1L])) graphics::arrows(min(max(y[i], box[1L] + short), box[2L]), i, box[1L], i, length = 0.09, lwd = 2, col = "grey30")
    for (i in which(y + half > box[2L])) graphics::arrows(max(min(y[i], box[2L] - short), box[1L]), i, box[2L], i, length = 0.09, lwd = 2, col = "grey30")
    w <- 1 / (d$v[o] + sum(x$test$fit$tau2[1L], x$test$fit$omega2[1L]))
    inside <- y > box[1L] & y < box[2L]
    graphics::points(y[inside], which(inside), pch = 15, cex = (cex * (0.5 + 1.6 * sqrt(w / max(w))))[inside])
    if (x$single) {
      at2 <- n + 2L
      graphics::abline(h = n + 1L, lwd = 1, col = "grey60")
      graphics::polygon(pmin(pmax(c(e$lower, e$estimate, e$upper, e$estimate), box[1L]), box[2L]), at2 + c(0, -0.38, 0, 0.38), col = "black", border = NA)
      z <- pmin(pmax(c(x$new.study[["lower"]], x$new.study[["upper"]]), box[1L]), box[2L])
      graphics::segments(z[1L], at2 + 1, z[2L], at2 + 1, lwd = 5, col = "grey55")
      graphics::segments(e$estimate, 0.4, e$estimate, at2, lty = 3, lwd = 1.5)
    }
    gap <- 0.08 * diff(box) / graphics::par("pin")[1L]
    graphics::text(box[1L] - gap, at, label, adj = c(1, 0.45), xpd = NA, cex = cex, font = ifelse(at > n, 2, 1))
    graphics::text(box[2L] + gap, at, text, adj = c(0, 0.45), xpd = NA, cex = cex, font = ifelse(at > n, 2, 1))
  } else if (type == "funnel") {
    se <- sqrt(d$v)
    f <- x$filled
    more <- if (!is.null(f)) f$filled else FALSE
    top <- max(se) * 1.05
    middle <- if (x$single) x$estimates$estimate else 0
    y <- if (x$single) d$y else d$y - drop(d$X %*% x$estimates$estimate)
    limits <- range(y, middle - q * top, middle + q * top, if (any(more)) f$effect)
    graphics::par(mar = c(4.2, 5.4, 0.8, 0.8))
    graphics::plot(NA, xlim = limits, ylim = c(top, 0), xaxt = "n", yaxs = "i", las = 1, xlab = "", ylab = "", cex.axis = cex, bty = "l", ...)
    # White: not significant by itself; grey: significant.
    if (none && x$single) {
      u <- graphics::par("usr")
      graphics::rect(u[1L], u[3L], u[2L], u[4L], col = "grey90", border = NA)
      graphics::polygon(c(0, -q * top, q * top), c(0, top, top), col = "white", border = NA)
    }
    if (x$single) axis(limits) else graphics::axis(1, cex.axis = cex)
    graphics::title(xlab = if (x$single) xlab else paste("Difference from the model:", xlab), cex.lab = cex)
    graphics::title(ylab = "Standard error", cex.lab = cex, line = 3.8)
    graphics::segments(middle, 0, middle, top, lwd = 2)
    graphics::segments(middle, 0, middle + c(-1, 1) * q * top, top, lty = 2, lwd = 1.5)
    graphics::points(y, se, pch = 21, bg = "grey40", cex = cex * 1.1)
    if (any(more)) graphics::points(f$effect[more], sqrt(f$variance[more]), pch = 21, bg = "white", lwd = 2, cex = cex * 1.1)
    graphics::box(bty = "l")
  } else {
    z <- x$subsets
    if (is.null(z)) stop("There are no results for subsets: they need 4 to 50 studies with one effect each, no moderators and `checks = TRUE`.", call. = FALSE)
    tau <- sqrt(z$tau2)
    g <- 60L
    limits <- stats::quantile(z$estimate, c(0.001, 0.999), names = FALSE)
    mean <- unlist(x$estimates[c("estimate", "lower", "upper")])
    limits <- range(limits, mean[is.finite(mean)], if (none) 0)
    # Effects without any difference.
    if (diff(limits) < 1e-6 * stats::median(sqrt(d$v))) limits <- mean(limits) + c(-1, 1) * stats::median(sqrt(d$v))
    high <- max(tau, 1e-9)
    n <- table(cut(z$estimate, seq(limits[1L], limits[2L], length.out = g + 1L), include.lowest = TRUE), cut(tau, seq(0, high, length.out = g + 1L), include.lowest = TRUE))
    n <- matrix(as.numeric(n), g)
    n[n == 0] <- NA
    graphics::par(mar = c(4.2, 5.4, 0.8, 0.8))
    graphics::plot(NA, xlim = limits, ylim = c(0, high), xaxt = "n", las = 1, xlab = "", ylab = "", cex.axis = cex, bty = "l", ...)
    graphics::image(seq(limits[1L], limits[2L], length.out = g + 1L), seq(0, high, length.out = g + 1L), sqrt(n), col = grDevices::grey(seq(0.88, 0.1, length.out = 40L)), add = TRUE)
    axis(limits)
    graphics::title(xlab = paste(xlab, "in a subset of the studies"), cex.lab = cex)
    graphics::title(ylab = "Heterogeneity (tau)", cex.lab = cex, line = 3.8)
    if (none) graphics::abline(v = 0, lty = 2, lwd = 1.5, col = "grey40")
    graphics::points(x$estimates$estimate, sqrt(x$heterogeneity$tau2), pch = 23, bg = "white", cex = 1.8 * cex, lwd = 2.5)
  }
  invisible(x)
}
