# ARIMA models with the exact likelihood (ADR-0020): the native kernel, aw_arima(),
# aw_arima_select(), the forecasts and aw_forecast_check().

# ---- The kernel -----------------------------------------------------------------

# Exact Gaussian likelihood of ARMA models with regressors, maximised for many
# series at once. The innovations are e = e0 - G c: e0 are the innovations that
# start from a past of zeros, c is the contribution of the true past, normal with
# covariance s2 C, and column i of G holds the coefficients g of 1 / theta(B) from
# row i on (Newbold, 1974; Ljung and Box, 1979). With S = G'G = L L' and
# M = I + L' C L,
#   |V| = |M|,  e0' V^-1 e0 = e0'e0 - z'z + z' M^-1 z,  z = L^-1 G'e0.
# G'e0 is a filter that runs backwards, and S follows from the backward filter of
# g and a downdate along its diagonals. C = T P T' in Harvey's state-space form,
# from the autocovariances. Regression coefficients are profiled out by
# generalised least squares.
#
# A pure autoregression needs none of this for most evaluations: with a = (1,
# -phi) the products x' V^-1 y are the sums of a[i] a[j] times the products of x
# and y with lags i and j (Box and Jenkins, 1976, appendix A7.5), which are
# calculated once, and |V| follows from the partial autocorrelations. Where these
# sums cancel to less than a millionth of their terms (near unit roots), and for
# the final result, the filters are used.
#
# w, X      the series one after the other (already differenced), the regressors
# from, len the first row and the number of rows of each problem in w
# xfrom     the first row of each problem in X
# gone      so many of the first regressors are integrated out instead of
#           maximised: marks of missing values, or all of them (restricted
#           maximum likelihood)
# ord       p, q, P, Q, s
# start     candidate values, one row each: the inverse tanh of the partial
#           autocorrelations of phi, theta, Phi, Theta
# own       a further candidate for each problem (one row each), or no rows
# tries     how many of the best candidates are followed to an optimum
# maxit     the largest number of steps (0: only evaluate the candidates)
# tol       a search ends when two steps in a row gain less than this
# One row per problem: the objective log(s2) + log(determinants) / (n - gone), s2,
# evaluations, steps of the best search, its largest gradient component, the d
# parameters, the k regression coefficients, and the k by k Cholesky factor of
# X' V^-1 X (upper, by column).
aw_arima_kernel <- function(w, X, from, len, xfrom, gone, ord, start, own, tries, maxit, tol) {
  p <- ord[1L]
  q <- ord[2L]
  pp <- ord[3L]
  qq <- ord[4L]
  s <- ord[5L]
  d <- p + q + pp + qq
  k <- ncol(X)
  k1 <- k + 1L
  N <- length(from)
  nc <- nrow(start)
  hp <- p + s * pp
  hq <- q + s * qq
  h <- hp
  if (hq > h) h <- hq
  r <- h + 1L
  r1 <- r + 1L
  most <- 0L
  for (i in seq_len(N)) if (len[i] > most) most <- len[i]
  cols <- k1
  if (hq > 0L) cols <- k + 2L
  out <- matrix(0, N, 5L + d + k + k * k)
  # Columns with h zeros on both sides: the data, the innovations e0 (and g, the
  # last column), and G' times them.
  size <- most + 2L * h
  U <- matrix(0, size, k1)
  E <- matrix(0, size, cols)
  W <- matrix(0, size, cols)
  Q <- matrix(0, cols, cols)
  cf <- numeric(d + 1L)
  a1 <- numeric(d + 1L)
  a2 <- numeric(d + 1L)
  ph <- numeric(r1)
  th <- numeric(r1)
  psi <- numeric(r1 + 1L)
  gm <- numeric(r1 + 1L)
  A <- matrix(0, hp + 1L, hp + 2L)
  P <- matrix(0, r1, r1)
  S <- matrix(0, h, h)
  L <- matrix(0, h, h)
  C <- matrix(0, h, h)
  M <- matrix(0, h, h)
  Z <- matrix(0, h, k1)
  B <- matrix(0, k1, k1)
  bt <- numeric(k1)
  bb <- numeric(k1)
  bB <- matrix(0, k1, k1)
  x <- numeric(d)
  y <- numeric(d)
  gr <- numeric(d)
  go <- numeric(d)
  cv <- numeric(d)
  sv <- numeric(d)
  dir <- numeric(d)
  bx <- numeric(d)
  hy <- numeric(d)
  H <- matrix(0, d, d)
  opt <- matrix(0, tries + 1L, d)
  fc <- numeric(nc + 1L)
  used <- integer(nc + 1L)
  step <- 0
  # Products of the columns with their lags, one row for each pair of lags; they
  # pay when many evaluations share them.
  nl <- (p + 1L) * (pp + 1L)
  nd <- 0L
  if (N > 9L) if (xfrom[1L] == xfrom[10L]) nd <- 1L
  if (hq > 0L || (nd == 0L && (d == 0L || maxit == 0L))) nl <- 0L
  nd <- (nl * (nl + 1L)) %/% 2L
  D <- matrix(0, nd, (k1 * (k1 + 1L)) %/% 2L)
  lag <- integer(nl)
  if (nl > 0L) for (j in 0:pp) for (i in 0:p) lag[j * (p + 1L) + i + 1L] <- i + s * j
  al <- numeric(nl)
  pr <- numeric(nd)
  mag <- numeric(k1)
  for (b in seq_len(N)) {
    n <- len[b]
    nn <- n - gone
    # Only what is new since the last problem.
    m <- 1L
    if (b > 1L) if (len[b] == len[b - 1L] && xfrom[b] == xfrom[b - 1L]) {
      m <- 2L
      if (from[b] == from[b - 1L]) m <- 3L
    }
    i <- from[b] - 1L
    for (t in seq_len(n)) U[h + t, 1L] <- w[i + t]
    if (m == 1L) {
      i <- xfrom[b] - 1L
      for (c in seq_len(k)) for (t in seq_len(n)) U[h + t, c + 1L] <- X[i + t, c]
      for (c in seq_len(cols)) for (t in seq_len(size - h - n)) {
        E[h + n + t, c] <- 0
        W[h + n + t, c] <- 0
      }
    }
    auto <- 0L
    if (nd > 0L && n > 2L * hp) {
      auto <- 1L
      if (m < 3L) for (c in seq_len(k1)) for (l in seq_len(c)) if (m == 1L || l == 1L) {
        i0 <- (c * (c - 1L)) %/% 2L + l
        at <- 0L
        for (j in seq_len(nl)) for (i in seq_len(j)) {
          v <- 0
          at <- at + 1L
          o <- h + lag[i]
          u <- h + lag[j]
          for (t in seq_len(n - lag[i] - lag[j])) v <- v + U[o + t, l] * U[u + t, c]
          if (i < j) for (t in seq_len(n - lag[i] - lag[j])) v <- v + U[u + t, l] * U[o + t, c]
          D[at, i0] <- v
        }
      }
    }
    slow <- 0L
    evals <- 0
    best <- Inf
    bs2 <- 0
    bit <- 0L
    bgr <- 0
    cand <- nc
    if (nrow(own) > 0L) cand <- nc + 1L
    # mode 0: a candidate; 1: a gradient component; 2: a step; 3: the result.
    mode <- 0L
    at <- 1L
    comp <- 1L
    sg <- 1
    fx <- 0
    fp <- 0
    fy <- 0
    slope <- 0
    it <- 0L
    big <- 0
    run <- 0L
    known <- 0L
    low <- 0L
    fresh <- TRUE
    repeat {
      # ---- The point to evaluate ----
      if (mode == 0L) {
        if (at <= nc) for (j in seq_len(d)) y[j] <- start[at, j]
        if (at > nc) for (j in seq_len(d)) y[j] <- own[b, j]
      }
      if (mode == 1L) {
        for (j in seq_len(d)) y[j] <- x[j]
        y[comp] <- x[comp] + sg * 1e-4
      }
      # Beyond 9 (a partial autocorrelation of 0.99999997) lies the unit root.
      if (mode == 2L) for (j in seq_len(d)) {
        v <- x[j] + step * dir[j]
        if (v > 9) v <- 9
        if (v < -9) v <- -9
        y[j] <- v
      }
      if (mode == 3L) for (j in seq_len(d)) y[j] <- bx[j]
      quick <- auto
      if (mode == 3L || slow == 1L) quick <- 0L
      slow <- 0L
      for (j in seq_len(d)) if (abs(y[j]) > 6) quick <- 0L
      ld <- 0
      bad <- 0L
      # ---- Coefficients from the partial autocorrelations ----
      # Every polynomial is 1 - cf[1] B - cf[2] B^2 - ...
      l <- 0L
      for (part in 1:4) {
        m <- p
        if (part == 2L) m <- q
        if (part == 3L) m <- pp
        if (part == 4L) m <- qq
        for (j in seq_len(m)) {
          v <- y[l + j]
          v <- 1 - 2 / (exp(2 * v) + 1)
          if (pp == 0L && quick == 1L) ld <- ld - j * log(1 - v * v)
          for (i in seq_len(j)) a2[i] <- a1[i]
          a1[j] <- v
          if (j > 1L) for (i in 1:(j - 1L)) a1[i] <- a2[i] - v * a2[j - i]
        }
        for (j in seq_len(m)) cf[l + j] <- a1[j]
        l <- l + m
      }
      if (quick == 1L) {
        # ---- An autoregression: from the products of the lags ----
        for (j in 0:pp) for (i in 0:p) {
          v <- 1
          if (i > 0L) v <- -cf[i]
          if (j > 0L) v <- -v * cf[p + q + j]
          al[j * (p + 1L) + i + 1L] <- v
        }
        m <- 0L
        for (j in seq_len(nl)) for (i in seq_len(j)) {
          m <- m + 1L
          pr[m] <- al[i] * al[j]
        }
        for (c in seq_len(k1)) for (l in seq_len(c)) {
          i0 <- (c * (c - 1L)) %/% 2L + l
          v <- 0
          for (i in seq_len(nd)) v <- v + pr[i] * D[i, i0]
          B[l, c] <- v
          if (l == c) {
            v <- 0
            for (i in seq_len(nd)) v <- v + abs(pr[i] * D[i, i0])
            mag[c] <- 1e-6 * v
          }
        }
        # The partial autocorrelations of the product of the two polynomials.
        if (pp > 0L) {
          for (i in seq_len(hp)) ph[i] <- 0
          for (j in 0:pp) for (i in 0:p) if (i + j > 0L) ph[i + s * j] <- ph[i + s * j] - al[j * (p + 1L) + i + 1L]
          for (j0 in seq_len(hp)) {
            j <- hp + 1L - j0
            v <- ph[j]
            f <- 1 - v * v
            if (!(f > 0)) {
              bad <- 1L
              break
            }
            ld <- ld - j * log(f)
            for (i in seq_len(j - 1L)) th[i] <- (ph[i] + v * ph[j - i]) / f
            for (i in seq_len(j - 1L)) ph[i] <- th[i]
          }
        }
      }
      if (quick == 0L) {
        # ---- Filters: phi(B) Phi(B^s) / theta(B) Theta(B^s) with a past of zeros ----
        for (c in seq_len(cols)) {
          if (c <= k1) {
            for (t in (h + 1L):(h + n)) E[t, c] <- U[t, c]
            for (part in 1:2) {
              m <- p
              l <- 1L
              i <- 0L
              if (part == 2L) {
                m <- pp
                l <- s
                i <- p + q
              }
              if (m == 1L) {
                v <- cf[i + 1L]
                for (t0 in seq_len(n)) {
                  t <- h + n + 1L - t0
                  E[t, c] <- E[t, c] - v * E[t - l, c]
                }
              }
              if (m > 1L) for (t0 in seq_len(n)) {
                t <- h + n + 1L - t0
                v <- E[t, c]
                u <- t
                for (j in seq_len(m)) {
                  u <- u - l
                  v <- v - cf[i + j] * E[u, c]
                }
                E[t, c] <- v
              }
            }
          }
          if (c > k1) {
            for (t in (h + 1L):(h + n)) E[t, c] <- 0
            E[h + 1L, c] <- 1
          }
          if (hq > 0L) {
            for (part in 1:2) {
              m <- q
              l <- 1L
              i <- p
              if (part == 2L) {
                m <- qq
                l <- s
                i <- p + q + pp
              }
              if (m == 1L) {
                v <- cf[i + 1L]
                for (t in (h + 1L):(h + n)) E[t, c] <- E[t, c] + v * E[t - l, c]
              }
              if (m > 1L) for (t in (h + 1L):(h + n)) {
                v <- E[t, c]
                u <- t
                for (j in seq_len(m)) {
                  u <- u - l
                  v <- v + cf[i + j] * E[u, c]
                }
                E[t, c] <- v
              }
            }
            # G' times the column: the same filter, backwards.
            for (t in (h + 1L):(h + n)) W[t, c] <- E[t, c]
            for (part in 1:2) {
              m <- q
              l <- 1L
              i <- p
              if (part == 2L) {
                m <- qq
                l <- s
                i <- p + q + pp
              }
              if (m == 1L) {
                v <- cf[i + 1L]
                for (t0 in seq_len(n)) {
                  t <- h + n + 1L - t0
                  W[t, c] <- W[t, c] + v * W[t + l, c]
                }
              }
              if (m > 1L) for (t0 in seq_len(n)) {
                t <- h + n + 1L - t0
                v <- W[t, c]
                u <- t
                for (j in seq_len(m)) {
                  u <- u + l
                  v <- v + cf[i + j] * W[u, c]
                }
                W[t, c] <- v
              }
            }
          }
        }
        if (h > 0L) {
          # ---- phi(B) Phi(B^s) = 1 - ph[1] B - ..., theta(B) Theta(B^s) = 1 + th[1] B + ... ----
          for (i in seq_len(r1)) {
            ph[i] <- 0
            th[i] <- 0
          }
          for (i in seq_len(p)) ph[i] <- cf[i]
          for (j in seq_len(pp)) {
            v <- cf[p + q + j]
            ph[s * j] <- ph[s * j] + v
            for (i in seq_len(p)) ph[i + s * j] <- ph[i + s * j] - cf[i] * v
          }
          for (i in seq_len(q)) th[i] <- -cf[p + i]
          for (j in seq_len(qq)) {
            v <- cf[p + q + pp + j]
            th[s * j] <- th[s * j] - v
            for (i in seq_len(q)) th[i + s * j] <- th[i + s * j] + cf[p + i] * v
          }
          # ---- S = G'G and its Cholesky factor (of rank n when n < h) ----
          if (hq > 0L) {
            for (j in seq_len(h)) S[1L, j] <- W[h + j, cols]
            if (h > 1L) for (i in 1:(h - 1L)) {
              v <- E[h + n + 1L - i, cols]
              for (j in i:(h - 1L)) S[i + 1L, j + 1L] <- S[i, j] - v * E[h + n + 1L - j, cols]
            }
            for (j in seq_len(h)) {
              v <- S[j, j]
              f <- 1e-13 * v
              for (l in seq_len(j - 1L)) v <- v - L[j, l] * L[j, l]
              if (v > f) {
                v <- sqrt(v)
                L[j, j] <- v
                if (j < h) for (i in (j + 1L):h) {
                  f <- S[j, i]
                  for (l in seq_len(j - 1L)) f <- f - L[i, l] * L[j, l]
                  L[i, j] <- f / v
                }
              } else {
                for (i in j:h) L[i, j] <- 0
              }
            }
          }
          # ---- The autocovariances: 0 to hp solve a linear system, the others follow ----
          psi[1L] <- 1
          for (j in seq_len(r)) {
            v <- th[j]
            for (i in seq_len(j)) v <- v + ph[i] * psi[j - i + 1L]
            psi[j + 1L] <- v
          }
          for (j in 0:hp) {
            v <- 0
            if (j == 0L) v <- 1
            if (hq > 0L && j <= hq) for (i in j:hq) if (i > 0L) v <- v + th[i] * psi[i - j + 1L]
            for (i in 0:hp) A[j + 1L, i + 1L] <- 0
            A[j + 1L, hp + 2L] <- v
            A[j + 1L, j + 1L] <- 1
            for (i in seq_len(hp)) {
              l <- j - i
              if (l < 0L) l <- -l
              A[j + 1L, l + 1L] <- A[j + 1L, l + 1L] - ph[i]
            }
          }
          for (j in seq_len(hp + 1L)) {
            l <- j
            for (i in j:(hp + 1L)) if (abs(A[i, j]) > abs(A[l, j])) l <- i
            if (l != j) for (i in j:(hp + 2L)) {
              v <- A[j, i]
              A[j, i] <- A[l, i]
              A[l, i] <- v
            }
            if (!(abs(A[j, j]) > 0)) {
              bad <- 1L
              break
            }
            if (j <= hp) for (i in (j + 1L):(hp + 1L)) if (A[i, j] != 0) {
              f <- A[i, j] / A[j, j]
              for (l in (j + 1L):(hp + 2L)) A[i, l] <- A[i, l] - f * A[j, l]
            }
          }
          if (bad == 0L) {
            for (j0 in seq_len(hp + 1L)) {
              j <- hp + 2L - j0
              v <- A[j, hp + 2L]
              if (j <= hp) for (i in (j + 1L):(hp + 1L)) v <- v - A[j, i] * gm[i]
              gm[j] <- v / A[j, j]
            }
            for (j in (hp + 1L):r) {
              v <- 0
              if (hq > 0L && j <= hq) for (i in j:hq) v <- v + th[i] * psi[i - j + 1L]
              for (i in seq_len(hp)) v <- v + ph[i] * gm[j - i + 1L]
              gm[j + 1L] <- v
            }
            if (!(gm[1L] > 0)) bad <- 1L
          }
          if (bad == 0L) {
            # ---- C, the covariance of the past's contribution ----
            P[1L, 1L] <- gm[1L]
            for (i in 2:r) {
              v <- 0
              for (j in i:r) v <- v + ph[j] * gm[j - i + 2L] + th[j - 1L] * psi[j - i + 1L]
              P[1L, i] <- v
            }
            for (j0 in seq_len(h)) {
              j <- r + 1L - j0
              for (i0 in j0:h) {
                i <- r + 1L - i0
                P[i, j] <- ph[i] * ph[j] * P[1L, 1L] + ph[i] * P[1L, j + 1L] + ph[j] * P[1L, i + 1L] + P[i + 1L, j + 1L] + th[i - 1L] * th[j - 1L]
              }
            }
            for (j in seq_len(h)) for (i in seq_len(j)) {
              v <- ph[i] * ph[j] * P[1L, 1L] + ph[i] * P[1L, j + 1L] + ph[j] * P[1L, i + 1L] + P[i + 1L, j + 1L]
              C[i, j] <- v
              C[j, i] <- v
            }
            # ---- M = I + L' C L and its Cholesky factor (kept in M) ----
            M <- C
            if (hq > 0L) {
              M <- crossprod(L, C)
              M <- M %*% L
            }
            for (j in seq_len(h)) {
              for (i in seq_len(j)) {
                v <- M[i, j]
                for (l in seq_len(i - 1L)) v <- v - M[l, i] * M[l, j]
                if (i < j) M[i, j] <- v / M[i, i]
                if (i == j) {
                  v <- v + 1
                  if (!(v > 0)) {
                    bad <- 1L
                    break
                  }
                  M[j, j] <- sqrt(v)
                  ld <- ld + log(v)
                }
              }
              if (bad == 1L) break
            }
          }
        }
        if (bad == 0L) {
          # ---- Sums of squares and products of the true innovations ----
          Q <- crossprod(E)
          for (c in seq_len(k1)) {
            for (i in seq_len(h)) {
              v <- E[h + i, c]
              if (hq > 0L) {
                v <- W[h + i, c]
                for (l in seq_len(i - 1L)) v <- v - L[i, l] * Z[l, c]
                if (L[i, i] > 0) v <- v / L[i, i]
                if (!(L[i, i] > 0)) v <- 0
              }
              Z[i, c] <- v
            }
            for (l in seq_len(c)) {
              v <- Q[l, c]
              for (i in seq_len(h)) v <- v - Z[i, c] * Z[i, l]
              B[l, c] <- v
            }
          }
          if (h > 0L) for (c in seq_len(k1)) {
            for (i in seq_len(h)) {
              v <- Z[i, c]
              for (l in seq_len(i - 1L)) v <- v - M[l, i] * Z[l, c]
              Z[i, c] <- v / M[i, i]
            }
            for (l in seq_len(c)) {
              v <- B[l, c]
              for (i in seq_len(h)) v <- v + Z[i, c] * Z[i, l]
              B[l, c] <- v
            }
          }
        }
      }
      if (bad == 0L) {
        # ---- Generalised least squares: column 1 on the others ----
        for (c in seq_len(k)) {
          for (l in seq_len(c)) {
            v <- B[l + 1L, c + 1L]
            for (i in seq_len(l - 1L)) v <- v - B[i + 1L, l + 1L] * B[i + 1L, c + 1L]
            if (l < c) B[l + 1L, c + 1L] <- v / B[l + 1L, l + 1L]
            if (l == c) {
              if (quick == 1L && !(v > mag[c + 1L])) slow <- 1L
              if (!(v > 0)) {
                bad <- 1L
                break
              }
              B[c + 1L, c + 1L] <- sqrt(v)
              if (c <= gone) ld <- ld + log(v)
            }
          }
          if (bad == 1L) break
          v <- B[1L, c + 1L]
          for (i in seq_len(c - 1L)) v <- v - B[i + 1L, c + 1L] * bt[i]
          bt[c] <- v / B[c + 1L, c + 1L]
          B[1L, 1L] <- B[1L, 1L] - bt[c] * bt[c]
        }
      }
      if (quick == 1L && bad == 0L && !(B[1L, 1L] > mag[1L])) slow <- 1L
      if (slow == 1L) next
      fy <- Inf
      s2 <- 0
      if (bad == 0L) {
        s2 <- B[1L, 1L] / nn
        if (s2 > 0) fy <- log(s2) + ld / nn
        if (is.na(fy)) fy <- Inf
      }
      evals <- evals + 1
      # ---- What the value is for ----
      if (mode == 3L || (mode != 1L && fy < best)) {
        best <- fy
        bs2 <- s2
        for (j in seq_len(d)) bx[j] <- y[j]
        for (c0 in seq_len(k)) {
          c <- k + 1L - c0
          v <- bt[c]
          if (c < k) for (i in (c + 1L):k) v <- v - B[c + 1L, i + 1L] * bb[i]
          bb[c] <- v / B[c + 1L, c + 1L]
          for (i in seq_len(c)) bB[i, c] <- B[i + 1L, c + 1L]
        }
      }
      if (mode == 3L) break
      done <- 0L
      if (mode == 0L) {
        fc[at] <- fy
        used[at] <- 0L
        at <- at + 1L
        if (at <= cand) next
        done <- 1L
      }
      if (mode == 1L) {
        if (sg > 0) {
          fp <- fy
          sg <- -1
          next
        }
        # Central differences give the slope and the curvature along the axis.
        gr[comp] <- (fp - fy) / 2e-4
        if (fresh) cv[comp] <- (fp - 2 * fx + fy) / 1e-8
        sg <- 1
        comp <- comp + 1L
        if (comp <= d) next
        # The gradient is complete: update the inverse Hessian, choose a direction.
        big <- 0
        for (j in seq_len(d)) {
          if (is.na(gr[j]) || abs(gr[j]) > 1e100) {
            bad <- 1L
            gr[j] <- 0
          }
          if (abs(gr[j]) > big) big <- abs(gr[j])
        }
        if (fresh) for (i in seq_len(d)) {
          v <- 1
          if (!is.na(cv[i])) v <- abs(cv[i])
          if (v < 0.05) v <- 0.05
          if (v > 1e100) v <- 1
          for (j in seq_len(d)) H[i, j] <- 0
          H[i, i] <- 1 / v
        }
        if (!fresh) {
          v <- 0
          for (j in seq_len(d)) v <- v + sv[j] * (gr[j] - go[j])
          if (v > 1e-14) {
            f <- 0
            for (i in seq_len(d)) {
              hy[i] <- 0
              for (j in seq_len(d)) hy[i] <- hy[i] + H[i, j] * (gr[j] - go[j])
              f <- f + hy[i] * (gr[i] - go[i])
            }
            for (i in seq_len(d)) for (j in seq_len(d)) H[i, j] <- H[i, j] + (1 + f / v) * sv[i] * sv[j] / v - (hy[i] * sv[j] + sv[i] * hy[j]) / v
          }
        }
        slope <- 0
        for (i in seq_len(d)) {
          v <- 0
          for (j in seq_len(d)) v <- v - H[i, j] * gr[j]
          dir[i] <- v
          slope <- slope + v * gr[i]
        }
        if (!(slope < 0)) {
          slope <- 0
          for (i in seq_len(d)) {
            dir[i] <- -gr[i]
            slope <- slope - gr[i] * gr[i]
            for (j in seq_len(d)) H[i, j] <- 0
            H[i, i] <- 1
          }
        }
        # Steps of at most 1.5 in any parameter.
        f <- 0
        for (j in seq_len(d)) if (abs(dir[j]) > f) f <- abs(dir[j])
        step <- 1
        if (f > 1.5) step <- 1.5 / f
        if (big < 1e-9 || it >= maxit || bad == 1L) done <- 1L
        if (done == 0L) {
          mode <- 2L
          next
        }
      }
      if (mode == 2L && done == 0L) {
        if (fy <= fx + 1e-4 * step * slope) {
          f <- fx - fy
          for (j in seq_len(d)) {
            sv[j] <- y[j] - x[j]
            x[j] <- y[j]
            go[j] <- gr[j]
          }
          fx <- fy
          it <- it + 1L
          fresh <- FALSE
          mode <- 1L
          comp <- 1L
          # Nothing left to gain: rounding decides now, or the maximum lies at the
          # edge (a unit root) and is approached in ever smaller steps.
          if (f < 1e-14 * (1 + abs(fx)) && big < 1e-6) done <- 1L
          low <- low + 1L
          if (f > tol * (1 + abs(fx))) low <- 0L
          if (low >= 2L) done <- 1L
          # On the way to an optimum that is known already.
          for (i in seq_len(known)) {
            v <- 0
            for (j in seq_len(d)) if (abs(x[j] - opt[i, j]) > v) v <- abs(x[j] - opt[i, j])
            if (v < 0.02) done <- 1L
          }
          if (done == 0L) next
        }
        if (done == 0L) {
          v <- 0.5
          if (fy < Inf) v <- -slope * step / (2 * (fy - fx - slope * step))
          if (v > 0.5) v <- 0.5
          if (!(v > 0.1)) v <- 0.1
          step <- step * v
          if (step * step * slope * slope > 1e-32 * (1 + fx * fx)) next
          done <- 1L
        }
      }
      # ---- A search has ended, or all candidates are known: the next start ----
      if (run > 0L) {
        known <- known + 1L
        for (j in seq_len(d)) opt[known, j] <- x[j]
        if (fx <= best) {
          bit <- it
          bgr <- big
        }
      }
      i <- 0L
      f <- Inf
      if (run < tries && maxit > 0L && d > 0L) for (j in seq_len(cand)) if (used[j] == 0L && fc[j] < f) {
        f <- fc[j]
        i <- j
      }
      if (i == 0L) {
        if (auto == 0L || (hp < 2L && N > 1L) || maxit == 0L || !(best < Inf)) break
        mode <- 3L
        next
      }
      used[i] <- 1L
      if (i <= nc) for (j in seq_len(d)) x[j] <- start[i, j]
      if (i > nc) for (j in seq_len(d)) x[j] <- own[b, j]
      fx <- fc[i]
      run <- run + 1L
      it <- 0L
      low <- 0L
      fresh <- TRUE
      mode <- 1L
      comp <- 1L
      sg <- 1
    }
    out[b, 1L] <- best
    out[b, 2L] <- bs2
    out[b, 3L] <- evals
    out[b, 4L] <- bit
    out[b, 5L] <- bgr
    for (j in seq_len(d)) out[b, 5L + j] <- bx[j]
    for (j in seq_len(k)) {
      out[b, 5L + d + j] <- bb[j]
      for (i in seq_len(j)) out[b, 5L + d + k + (j - 1L) * k + i] <- bB[i, j]
    }
  }
  out
}

# Building native code takes a few seconds, once per computer.
aw_arima_unit <- function() {
  if (is.null(aw_state$arima)) aw_state$arima <- aw_compile(aw_arima_kernel, name = "aw_arima")
  aw_state$arima
}

# ---- The model in R's terms -------------------------------------------------

# x to a plain numeric vector with its period.
aw_arima_series <- function(x, what = "`x`") {
  if (NCOL(x) != 1L || !(is.numeric(x) || is.logical(x))) stop(what, " must be one numeric series.", call. = FALSE)
  y <- as.numeric(x)
  if (any(is.infinite(y))) stop(what, " contains infinite values (at ", aw_arima_list(which(is.infinite(y))), ").", call. = FALSE)
  y
}

# The number of periods in a season; 1 without one, also for values every ten years.
aw_arima_period <- function(x) if (stats::is.ts(x)) max(1L, as.integer(round(stats::frequency(x)))) else 1L

# The number of decimals that shows this many digits of a standard error.
aw_arima_decimals <- function(se, digits) if (is.finite(se) && se > 0) min(max(digits - 1 - floor(log10(se)), 0), 12) else 4

aw_arima_list <- function(v, most = 5L) paste0(paste(utils::head(v, most), collapse = ", "), if (length(v) > most) paste(" and", length(v) - most, "more"))

aw_arima_order <- function(order, seasonal, freq) {
  whole <- function(v, what) {
    if (!is.numeric(v) || length(v) != 3L || anyNA(v) || any(v < 0) || any(v != round(v))) {
      stop(what, " must be three whole numbers: autoregressive terms, differences, moving-average terms.", call. = FALSE)
    }
    as.integer(v)
  }
  o <- whole(order, "`order`")
  if (!is.list(seasonal)) seasonal <- list(order = seasonal)
  so <- whole(if (is.null(seasonal$order)) c(0L, 0L, 0L) else seasonal$order, "The seasonal order")
  s <- seasonal$period
  if (is.null(s) || is.na(s[1L])) s <- max(1, round(freq))
  if (length(s) != 1L || s < 1 || abs(s - round(s)) > 1e-6) stop("The seasonal period must be one whole number.", call. = FALSE)
  s <- as.integer(round(s))
  if (sum(so) && s < 2L) {
    stop("A seasonal model needs the number of periods in a year: make `x` a time series, for example ts(x, frequency = 12) for months, or give seasonal = list(order = ",
         deparse1(as.numeric(so)), ", period = 12).", call. = FALSE)
  }
  list(p = o[1L], d = o[2L], q = o[3L], P = so[1L], D = so[2L], Q = so[3L], s = s, ord = c(o[1L], o[3L], so[1L], so[3L], s))
}

# The regressors as a matrix with names.
aw_arima_xreg <- function(xreg, n, name, what = "`xreg`") {
  if (is.null(xreg)) return(matrix(0, n, 0L))
  z <- if (is.data.frame(xreg)) data.matrix(xreg) else as.matrix(xreg)
  if (!is.numeric(z) && !is.logical(z)) stop(what, " must be numeric.", call. = FALSE)
  if (nrow(z) != n) stop(what, " has ", nrow(z), " rows instead of ", n, ".", call. = FALSE)
  if (is.null(colnames(z))) colnames(z) <- if (ncol(z) == 1L) name else paste0(name, seq_len(ncol(z)))
  if (any(!is.finite(z))) stop(what, " has missing or infinite values (rows ", aw_arima_list(which(rowSums(!is.finite(z)) > 0)), ").", call. = FALSE)
  matrix(as.numeric(z), n, dimnames = list(NULL, colnames(z)))
}

aw_arima_diff <- function(z, o) {
  if (o$d > 0L) z <- diff(z, 1L, o$d)
  if (o$D > 0L) z <- diff(z, o$s, o$D)
  z
}

# Marks: the differences of series that are 1 at one position and 0 elsewhere.
aw_arima_marks <- function(at, n, o) {
  cf <- 1
  for (i in seq_len(o$d)) cf <- c(cf, 0) - c(0, cf)
  for (i in seq_len(o$D)) cf <- c(cf, numeric(o$s)) - c(numeric(o$s), cf)
  lost <- length(cf) - 1L
  A <- matrix(0, n - lost, length(at))
  cell <- cbind(rep(at, each = lost + 1L) + 0:lost - lost, rep(seq_along(at), each = lost + 1L))
  ok <- cell[, 1L] >= 1L & cell[, 1L] <= n - lost
  A[cell[ok, , drop = FALSE]] <- rep(cf, length(at))[ok]
  A
}

# The differenced series and an orthonormal basis of the differenced regressors;
# marks of the missing values come first.
aw_arima_data <- function(y, Z, o) {
  n <- length(y)
  miss <- which(is.na(y))
  y[miss] <- 0
  lost <- o$d + o$D * o$s
  if (n - lost < 1L) stop("The series is too short for the differences.", call. = FALSE)
  w <- as.numeric(aw_arima_diff(y, o))
  A <- cbind(aw_arima_marks(miss, n, o), aw_arima_diff(Z, o))
  k <- ncol(A)
  m <- length(miss)
  size <- sqrt(colSums(A^2))
  if (k > m && any(zero <- size[(m + 1L):k] < 1e-10 * pmax(1, sqrt(colSums(Z^2))))) {
    stop("Nothing is left of ", paste(colnames(Z)[zero], collapse = ", "), " after the differences.", call. = FALSE)
  }
  q <- qr(A, tol = 1e-9)
  if (q$rank < k) {
    bad <- setdiff(q$pivot[(q$rank + 1L):k] - m, (1L - m):0L)
    stop("The regressors are linearly dependent", if (length(bad)) paste0(": leave out ", paste(colnames(Z)[bad], collapse = ", ")),
         if (o$d + o$D > 0L) " (after the differences)", ".", call. = FALSE)
  }
  Q <- if (k) qr.Q(q) else matrix(0, length(w), 0L)
  R <- if (k) qr.R(q) else matrix(0, 0L, 0L)
  g <- as.numeric(crossprod(Q, w))
  list(w = as.numeric(w - Q %*% g), X = Q, R = R, g = g, m = m, k = k, n = length(w), used = length(w) - m,
       # The marks' share of the determinant that the basis leaves out.
       det = 2 * sum(log(abs(diag(R)[seq_len(m)]))))
}

# ---- Coefficients and partial autocorrelations --------------------------------

# phi, theta, Phi, Theta (R's signs) from the kernel's parameters, one row each.
aw_arima_coef <- function(eta, ord) {
  eta <- matrix(eta, ncol = sum(ord[1:4]))
  out <- eta
  at <- 0L
  for (part in 1:4) {
    m <- ord[part]
    if (m) {
      a <- matrix(0, nrow(eta), 0L)
      for (j in seq_len(m)) {
        v <- tanh(eta[, at + j])
        a <- cbind(if (j > 1L) a - v * a[, (j - 1L):1L, drop = FALSE], v)
      }
      out[, at + seq_len(m)] <- if (part %in% c(2L, 4L)) -a else a
    }
    at <- at + m
  }
  unname(out)
}

aw_arima_names <- function(ord) {
  c(if (ord[1L]) paste0("ar", seq_len(ord[1L])), if (ord[2L]) paste0("ma", seq_len(ord[2L])),
    if (ord[3L]) paste0("sar", seq_len(ord[3L])), if (ord[4L]) paste0("sma", seq_len(ord[4L])))
}

# ---- The search -----------------------------------------------------------------

# Candidates spread evenly (a Halton sequence) over a normal distribution with
# standard deviation 1.5, which also covers the neighbourhood of unit roots.
aw_arima_points <- function(m, d) {
  primes <- c(2L, 3L, 5L, 7L, 11L, 13L, 17L, 19L, 23L, 29L, 31L, 37L, 41L, 43L, 47L, 53L, 59L, 61L, 67L, 71L)
  if (d > length(primes)) stop("Models with more than ", length(primes), " autoregressive and moving-average terms are not supported.", call. = FALSE)
  one <- function(b) {
    i <- seq_len(m) + 20L
    f <- 1
    v <- numeric(m)
    while (any(i > 0L)) {
      f <- f / b
      v <- v + f * (i %% b)
      i <- i %/% b
    }
    v
  }
  z <- matrix(vapply(primes[seq_len(d)], one, numeric(m)), m, d)
  rbind(0, 1.5 * stats::qnorm(z))
}

aw_arima_run <- function(dat, ord, own, maxit, gone = dat$m, tol = 1e-11) {
  N <- nrow(own)
  one <- rep(1L, N)
  aw_arima_unit()(dat$w, dat$X, one, rep(dat$n, N), one, as.integer(gone), as.integer(ord), matrix(0, 0L, ncol(own)), own, 1L, as.integer(maxit), tol)
}

# Searches from the best candidates, unless a better one is close by, and what
# they find: the maximum and the other maxima.
aw_arima_climb <- function(dat, ord, gone = dat$m, own = NULL, points = NULL, searches = NULL) {
  d <- sum(ord[1:4])
  if (d == 0L) return(list(best = aw_arima_run(dat, ord, matrix(0, 1L, 0L), 0L, gone), other = NULL))
  if (is.null(points)) points <- min(25L + 25L * d, 250L)
  if (is.null(searches)) searches <- min(4L * d, 20L)
  Y <- rbind(own, aw_arima_points(points, d))
  f <- aw_arima_run(dat, ord, Y, 0L, gone)[, 1L]
  f[seq_len(NROW(own))] <- -Inf
  at <- order(f)
  at <- at[f[at] < Inf]
  pick <- integer()
  for (i in at) {
    if (length(pick) >= searches + NROW(own)) break
    near <- at[seq_len(match(i, at) - 1L)]
    if (f[i] > -Inf && length(near) && any(apply(abs(sweep(Y[near, , drop = FALSE], 2L, Y[i, ])), 1L, max) < 0.5)) next
    pick <- c(pick, i)
  }
  r <- aw_arima_run(dat, ord, Y[pick, , drop = FALSE], 200L, gone)
  r <- r[order(r[, 1L]), , drop = FALSE]
  list(best = r[1L, , drop = FALSE], other = r[-1L, , drop = FALSE])
}

# ---- Standard errors --------------------------------------------------------------

# Second derivatives of f, which takes a matrix with one point per row, at v:
# central differences with steps h and h / 2, extrapolated.
aw_arima_hessian <- function(f, v, h) {
  p <- length(v)
  ij <- which(upper.tri(diag(p)), arr.ind = TRUE)
  pts <- function(h) {
    E <- diag(h, p)
    a <- rbind(E, -E)
    if (nrow(ij)) {
      i <- E[ij[, 1L], , drop = FALSE]
      j <- E[ij[, 2L], , drop = FALSE]
      a <- rbind(a, i + j, i - j, j - i, -i - j)
    }
    sweep(a, 2L, v, "+")
  }
  val <- f(rbind(v, pts(h), pts(h / 2)))
  m <- 2L * p + 4L * nrow(ij)
  one <- function(z, h) {
    H <- diag((z[seq_len(p)] - 2 * val[1L] + z[p + seq_len(p)]) / h^2, p)
    if (nrow(ij)) {
      e <- matrix(z[-seq_len(2L * p)], ncol = 4L)
      H[ij] <- (e[, 1L] - e[, 2L] - e[, 3L] + e[, 4L]) / (4 * h[ij[, 1L]] * h[ij[, 2L]])
      H[lower.tri(H)] <- t(H)[lower.tri(H)]
    }
    H
  }
  (4 * one(val[1L + m + seq_len(m)], h / 2) - one(val[1L + seq_len(m)], h)) / 3
}

# The covariance matrix of the coefficients: the inverse of the observed
# information. Coefficients at a unit root have no standard error.
aw_arima_cov <- function(dat, ord, b, gone) {
  d <- sum(ord[1:4])
  m <- dat$m
  kz <- dat$k - m
  eta <- b[5L + seq_len(d)]
  gam <- b[5L + d + seq_len(dat$k)]
  nn <- dat$n - gone
  U <- matrix(b[5L + d + dat$k + seq_len(dat$k^2)], dat$k)
  V <- matrix(0, dat$k, dat$k)
  if (dat$k) V <- b[2L] * chol2inv(U)
  z <- m + seq_len(kz)
  Vz <- V[z, z, drop = FALSE]
  Qm <- dat$X[, seq_len(m), drop = FALSE]
  Qz <- dat$X[, z, drop = FALSE]
  inside <- which(abs(eta) < 7)
  nd <- length(inside)
  C <- matrix(NA_real_, d + kz, d + kz)
  joint <- gone == m
  if (nd || (joint && kz)) {
    v <- c(eta[inside], if (joint) gam[z])
    h <- c(rep(0.02, nd), if (joint) 0.02 * sqrt(dat$n * diag(Vz)))
    f <- function(P) {
      N <- nrow(P)
      own <- matrix(eta, N, d, byrow = TRUE)
      own[, inside] <- P[, seq_len(nd)]
      if (!joint) return(aw_arima_run(dat, ord, own, 0L, gone)[, 1L])
      W <- dat$w - Qz %*% t(P[, nd + seq_len(kz), drop = FALSE])
      n <- dat$n
      aw_arima_unit()(as.numeric(W), Qm, 1L + n * (seq_len(N) - 1L), rep(n, N), rep(1L, N), as.integer(m), as.integer(ord),
                      matrix(0, 0L, d), own, 1L, 0L, 0)[, 1L]
    }
    H <- nn / 2 * aw_arima_hessian(f, v, h)
    S <- tryCatch(solve(H), error = function(e) NULL)
    if (!is.null(S) && all(is.finite(S)) && all(diag(S) > 0)) {
      at <- c(inside, if (joint) d + seq_len(kz))
      C[at, at] <- S
    }
  }
  if (!joint && kz) {
    C[d + seq_len(kz), d + seq_len(kz)] <- Vz
    C[inside, d + seq_len(kz)] <- 0
    C[d + seq_len(kz), inside] <- 0
  }
  # From the parameters of the search to the coefficients.
  J <- diag(d + kz)
  if (d) {
    e <- 1e-3
    P <- rbind(diag(e, d), diag(-e, d), diag(e / 2, d), diag(-e / 2, d))
    a <- aw_arima_coef(sweep(P, 2L, eta, "+"), ord)
    i <- seq_len(d)
    big <- (a[i, , drop = FALSE] - a[d + i, , drop = FALSE]) / (2 * e)
    J[i, i] <- t((4 * (a[2L * d + i, , drop = FALSE] - a[3L * d + i, , drop = FALSE]) / e - big) / 3)
  }
  if (kz) J[d + seq_len(kz), d + seq_len(kz)] <- backsolve(dat$R[z, z, drop = FALSE], diag(kz))
  ok <- rowSums(is.na(C)) < ncol(C)
  out <- matrix(NA_real_, nrow(C), ncol(C))
  if (any(ok)) {
    # A coefficient that depends on a parameter at the edge has none either.
    S <- C
    S[is.na(S)] <- 0
    out <- J %*% S %*% t(J)
    if (any(!ok)) {
      lost <- rowSums(abs(J[, !ok, drop = FALSE]) > 1e-4) > 0 | !ok
      out[lost, ] <- NA
      out[, lost] <- NA
    }
  }
  (out + t(out)) / 2
}

# The smallest distance of a root of phi or theta from the unit circle, as the
# modulus of the largest inverse root.
aw_arima_root <- function(a, A, s) {
  one <- function(v) {
    while (length(v) && v[length(v)] == 0) v <- v[-length(v)]
    if (!length(v)) 0 else max(1 / Mod(polyroot(c(1, v))))
  }
  c(one(a), one(A)^(1 / s))
}

# ---- aw_arima() -------------------------------------------------------------

# One model from its prepared data: everything but the "Arima" parts of the result.
aw_arima_result <- function(dat, o, Z, best, gone) {
  d <- sum(o$ord[1:4])
  nn <- dat$n - gone
  value <- function(f) -0.5 * (nn * (log(2 * pi) + f + 1) + dat$det)
  eta <- best[5L + seq_len(d)]
  cf <- as.numeric(aw_arima_coef(eta, o$ord))
  full <- if (dat$k) backsolve(dat$R, dat$g + best[5L + d + seq_len(dat$k)])
  cf <- c(cf, full[dat$m + seq_len(ncol(Z))])
  names(cf) <- c(aw_arima_names(o$ord), colnames(Z))
  at <- split(cf[seq_len(d)], factor(rep(1:4, o$ord[1:4]), 1:4))
  list(coef = cf, sigma2 = best[[2L]], loglik = value(best[[1L]]), value = value, eta = eta, marks = full[seq_len(dat$m)],
       roots = c(ar = max(aw_arima_root(-at[[1L]], -at[[3L]], o$s)), ma = max(aw_arima_root(at[[2L]], at[[4L]], o$s))))
}

# Everything about the series and the model that does not depend on the orders.
aw_arima_setup <- function(x, o, Z, include.mean, include.drift) {
  y <- aw_arima_series(x)
  n <- length(y)
  mean <- isTRUE(include.mean) && o$d + o$D == 0L
  drift <- isTRUE(include.drift) && o$d + o$D == 1L
  if (isTRUE(include.drift) && !drift) {
    stop("A drift needs exactly one difference", if (o$d + o$D == 0L) "; for a trend without differences, put the time into `xreg`", ".", call. = FALSE)
  }
  if (mean) Z <- cbind(intercept = rep(1, n), Z)
  if (drift) Z <- cbind(drift = as.numeric(seq_len(n)), Z)
  if (anyDuplicated(colnames(Z))) stop("Two regressors have the same name: ", colnames(Z)[duplicated(colnames(Z))][1L], ".", call. = FALSE)
  list(y = y, Z = Z, mean = mean, drift = drift, dat = aw_arima_data(y, Z, o))
}

# The result as an "Arima" object, with the state-space form that R's methods
# (predict, residuals, tsdiag) need; stats::arima() builds it at our estimates.
aw_arima_object <- function(x, o, setup, res, V, call, series, method) {
  Z <- setup$Z
  own <- if (setup$mean) Z[, -1L, drop = FALSE] else Z
  build <- function(cf) {
    stats::arima(x, c(o$p, o$d, o$q), list(order = c(o$P, o$D, o$Q), period = o$s), xreg = if (ncol(own)) own,
                 include.mean = setup$mean, transform.pars = FALSE, fixed = cf, method = "ML")
  }
  # At a unit root, a hair's breadth inside.
  fit <- tryCatch(build(res$coef), error = function(e) {
    build(c(as.numeric(aw_arima_coef(pmin(pmax(res$eta, -7), 7), o$ord)), res$coef[-seq_along(res$eta)]))
  })
  fit$coef <- res$coef
  fit$sigma2 <- res$sigma2
  fit$var.coef <- V
  fit$mask <- rep(TRUE, length(res$coef))
  fit$loglik <- res$loglik
  fit$aic <- -2 * res$loglik + 2 * (length(res$coef) + 1)
  fit$call <- call
  fit$series <- series
  fit$code <- 0L
  fit$nobs <- setup$dat$used
  fit$method <- method
  fit$roots <- res$roots
  fit$x <- x
  fit$xreg <- if (ncol(own)) own
  fit$drift <- setup$drift
  fit$order <- o
  fit$parameters <- res$eta
  fit$design <- Z
  if (setup$dat$m) fit$missing <- stats::setNames(-res$marks, which(is.na(setup$y)))
  class(fit) <- c("aw_arima", "Arima")
  fit
}

#' ARIMA models at the maximum of the likelihood
#'
#' Fits a (seasonal) ARIMA model, with regressors if there are any, by exact
#' maximum likelihood. The arguments are those of [stats::arima()], and so is the
#' result, an object of class `"Arima"`: `predict()`, `residuals()`, [tsdiag()],
#' [AIC()] and [confint()] work as usual. Three things are different.
#'
#' **It finds the maximum.** The likelihood of a model with autoregressive and
#' moving-average terms often has several peaks. [stats::arima()] climbs one of
#' them, or stops with an error. `aw_arima()` evaluates up to 250 starting
#' points and follows up to 20 of them to the top; when another peak is almost as
#' high, the printed result says so, because the series then does not settle the
#' coefficients.
#'
#' **The likelihood is exact.** [stats::arima()] leaves values out of the
#' likelihood when the model is close to a unit root, and it uses an approximation
#' when the series is differenced. For the logarithm of the gas consumption in
#' [datasets::UKgas] and the model (2,0,0)(1,0,0), it reports a log-likelihood of
#' 77.03 for estimates whose log-likelihood is 59.68, so that a comparison of
#' models by their AIC goes wrong. The
#' [design record](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0020-arima.md)
#' has the calculation.
#'
#' **Missing values** are part of the exact likelihood too, and `missing` in the
#' result has the best guess for each.
#'
#' With `method = "REML"` the regression coefficients do not count as known when
#' the other parameters are estimated (restricted maximum likelihood). This
#' reduces the bias in short series with regressors. The log-likelihoods of two
#' such models can be compared only when they have the same regressors.
#'
#' The first call on a computer builds native code, which takes a few seconds.
#'
#' @param x A series, usually a time series ([ts()]). Missing values are allowed.
#' @param order The numbers of autoregressive terms, differences and
#'   moving-average terms.
#' @param seasonal The same three for the season, as a vector, or a list with
#'   `order` and `period`; the period is that of the time series otherwise.
#' @param xreg A vector or matrix of regressors with one row for each value of
#'   `x`.
#' @param include.mean Include a mean. It has no effect in a model with
#'   differences.
#' @param include.drift Include a constant change per period, in a model with one
#'   difference.
#' @param method `"ML"` or `"REML"`.
#' @param searches The number of starting points that are followed to a maximum;
#'   by default four for each autoregressive and moving-average term, up to 20.
#' @return An object of class `c("aw_arima", "Arima")`: the elements of
#'   [stats::arima()], and `roots`, the largest inverse roots of the autoregressive
#'   and of the moving-average part (1 is a unit root), `maxima`, the other peaks
#'   less than 2 below the maximum, and `missing`, estimates of the missing values.
#' @references
#' Newbold, P. (1974). The exact likelihood function for a mixed
#' autoregressive-moving average process. *Biometrika*, 61(3), 423-426.
#'
#' Ljung, G. M., & Box, G. E. P. (1979). The likelihood function of stationary
#' autoregressive-moving average models. *Biometrika*, 66(2), 265-270.
#' @seealso [aw_arima_select()] chooses the orders, [aw_forecast_check()] asks
#'   whether the forecasts are any good, [aw_its()] tests the effect of an
#'   intervention.
#' @examples
#' fit <- aw_arima(log(AirPassengers), c(0, 1, 1), c(0, 1, 1))
#' fit
#' predict(fit, 12)
#' @export
aw_arima <- function(x, order = c(0L, 0L, 0L), seasonal = list(order = c(0L, 0L, 0L), period = NA), xreg = NULL,
                     include.mean = TRUE, include.drift = FALSE, method = c("ML", "REML"), searches = NULL) {
  call <- match.call()
  series <- deparse1(substitute(x))
  name <- deparse1(substitute(xreg))
  method <- match.arg(method)
  o <- aw_arima_order(order, seasonal, aw_arima_period(x))
  setup <- aw_arima_setup(x, o, aw_arima_xreg(xreg, NROW(x), name), include.mean, include.drift)
  if (!is.null(searches) && (!is.numeric(searches) || length(searches) != 1L || is.na(searches) || searches < 1)) {
    stop("`searches` must be one whole number of at least 1.", call. = FALSE)
  }
  aw_arima_fit(x, o, setup, method, searches, NULL, call, series)
}

aw_arima_fit <- function(x, o, setup, method, searches, own, call, series) {
  dat <- setup$dat
  d <- sum(o$ord[1:4])
  free <- d + ncol(setup$Z) + 1L
  if (dat$used <= free) {
    stop("The model has ", free, " parameters, but only ", dat$used, " values are left", if (o$d + o$D) " after the differences", ".", call. = FALSE)
  }
  gone <- if (method == "REML") dat$k else dat$m
  r <- aw_arima_climb(dat, o$ord, gone, own = own, searches = searches)
  best <- r$best[1L, ]
  if (!is.finite(best[1L]) || sqrt(best[2L]) < 1e-12 * max(abs(setup$y), na.rm = TRUE)) {
    stop("The model fits the series perfectly, or the series does not vary: there is nothing to estimate.", call. = FALSE)
  }
  res <- aw_arima_result(dat, o, setup$Z, best, gone)
  V <- aw_arima_cov(dat, o$ord, best, gone)
  dimnames(V) <- list(names(res$coef), names(res$coef))
  fit <- aw_arima_object(x, o, setup, res, V, call, series, method)
  if (NROW(r$other)) {
    v <- res$value(r$other[, 1L])
    keep <- v < fit$loglik - 1e-4 & v > fit$loglik - 2 & !duplicated(round(v, 3))
    if (any(keep)) {
      a <- aw_arima_coef(r$other[keep, 5L + seq_len(d), drop = FALSE], o$ord)
      colnames(a) <- aw_arima_names(o$ord)
      fit$maxima <- data.frame(loglik = v[keep], a)
    }
  }
  fit
}

aw_arima_label <- function(o, constant = "") {
  paste0("ARIMA(", o$p, ",", o$d, ",", o$q, ")", if (o$P + o$D + o$Q) paste0("(", o$P, ",", o$D, ",", o$Q, ")[", o$s, "]"), constant)
}

#' @export
print.aw_arima <- function(x, digits = 3, ...) {
  o <- x$order
  cat(aw_arima_label(o), if (isTRUE(x$drift)) " with drift", " of ", x$series, ", ", x$nobs, " values", if (o$d + o$D) " after the differences", "\n",
      if (x$method == "REML") "Restricted" else "Exact", " maximum likelihood\n\n", sep = "")
  if (length(x$coef)) {
    se <- sqrt(diag(x$var.coef))
    v <- cbind(x$coef, se, x$coef - 1.96 * se, x$coef + 1.96 * se)
    tab <- as.data.frame(t(vapply(seq_along(se), function(i) formatC(v[i, ], format = "f", digits = aw_arima_decimals(se[i], digits)), character(4))))
    dimnames(tab) <- list(names(x$coef), c("Estimate", "Std. Error", "2.5%", "97.5%"))
    print(tab, right = TRUE)
    cat("\n")
  }
  k <- length(x$coef) + 1
  cat("sigma^2 ", format(x$sigma2, digits = digits), ", log-likelihood ", format(round(x$loglik, 2), nsmall = 2), sep = "")
  if (x$method == "ML") {
    ic <- aw_arima_ic(x$loglik, k, x$nobs)
    cat(", AIC ", format(round(ic[, "aic"], 1), nsmall = 1), ", AICc ", format(round(ic[, "aicc"], 1), nsmall = 1), ", BIC ", format(round(ic[, "bic"], 1), nsmall = 1), sep = "")
  }
  cat("\n")
  for (z in aw_arima_notes(x)) cat("\n", paste(strwrap(z, 90L), collapse = "\n"), "\n", sep = "")
  if (!is.null(x$models)) {
    m <- x$models[!x$models$edge, ]
    top <- utils::head(m, 5L)
    size <- if (o$s > 1L && any(m$P + m$Q > 0L)) paste0("(", top$P, ",", o$D, ",", top$Q, ")") else ""
    cat("\nChosen from ", nrow(x$models), " models by ", c(aicc = "AICc", aic = "AIC", bic = "BIC")[[x$ic]], "; the best five:\n", sep = "")
    print(data.frame(model = paste0("(", top$p, ",", o$d, ",", top$q, ")", size, ifelse(top$constant, if (o$d + o$D) " with drift" else " with mean", "")),
                     worse.by = round(top[[x$ic]] - top[[x$ic]][1L], 2)), row.names = FALSE, right = FALSE)
    if (length(z <- aw_arima_levels(x))) cat("\n", paste(strwrap(z, 90L), collapse = "\n"), "\n", sep = "")
  }
  invisible(x)
}

# How clearly the series chose the number of differences.
aw_arima_levels <- function(x) {
  z <- x$differences$compared
  if (is.null(z)) return(NULL)
  d <- x$order$d
  by <- c(if (d > 0L) stats::setNames(z$as.is[z$d == d - 1L] - z$one.more[z$d == d - 1L], d - 1L),
          if (d %in% z$d) stats::setNames(z$one.more[z$d == d] - z$as.is[z$d == d], d + 1L))
  by <- by[is.finite(by)]
  if (!length(by)) return(NULL)
  num <- function(v) format(round(v, 1), nsmall = 1, trim = TRUE)
  close <- names(by)[by < 2]
  paste0(if (x$order$D) "Further differences: " else "Differences: ", d, ". The AICc of small models is ", paste0(num(by), " larger with ", names(by), collapse = " and "), ".",
    if (length(close)) paste0(" So the series hardly tells whether it needs ", paste(sort(c(d, as.integer(close))), collapse = " or "), ": compare the forecasts, aw_forecast_check(), with those for d = ",
                              paste(close, collapse = " and d = "), "."))
}

# What a reader of the model should know.
aw_arima_notes <- function(x) {
  o <- x$order
  out <- character()
  if (x$roots[["ar"]] > 0.99) {
    out <- c(out, paste0("The autoregressive part is close to a unit root (inverse root ", format(round(x$roots[["ar"]], 4), nsmall = 4), "). ",
                         if (o$P && !o$D) "Try a seasonal difference, seasonal = c(P, 1, Q)" else "Try one more difference", ", and compare the forecasts with aw_forecast_check()."))
  }
  if (x$roots[["ma"]] > 0.9999) {
    out <- c(out, paste0("The moving-average part has a unit root", if (o$d + o$D) ": there may be one difference too many.", "."))
  }
  if (!is.null(x$maxima) && x$maxima$loglik[1L] > x$loglik - 0.5) {
    out <- c(out, paste0("Another solution is almost as good (log-likelihood ", format(round(x$loglik - x$maxima$loglik[1L], 2), nsmall = 2), " lower): ",
                         paste(names(x$maxima)[-1L], format(round(unlist(x$maxima[1L, -1L]), 2), nsmall = 2, trim = TRUE), collapse = ", "),
                         ". The series does not settle these coefficients; a smaller model is safer."))
  }
  gsub("..", ".", out, fixed = TRUE)
}

# ---- Forecasts ----------------------------------------------------------------

# Forecasts 1 to h periods ahead of each origin, with the parameters in the rows of
# eta. A mark for each future value absorbs its forecast error, whatever the series
# has there, so the covariance matrix of the marks is that of the errors, and the
# uncertainty of the regression coefficients is part of it.
aw_arima_ahead <- function(y, Z, o, eta, origins, h, restricted) {
  miss <- which(is.na(y))
  y[miss] <- 0
  w <- as.numeric(aw_arima_diff(y, o))
  B <- aw_arima_diff(Z, o)
  kz <- ncol(Z)
  if (kz) B <- unname(B %*% backsolve(qr.R(qr(B)), diag(kz)))
  d <- ncol(eta)
  lost <- length(y) - length(w)
  out <- list(pred = matrix(NA_real_, length(origins), h), se = matrix(NA_real_, length(origins), h))
  before <- findInterval(origins, miss)
  for (g in unique(before)) {
    k <- g + h + kz
    same <- which(before == g)
    for (i in split(same, ceiling(cumsum((origins[same] + h) * as.numeric(k)) / 4e6))) {
      len <- as.integer(origins[i] + h - lost)
      N <- length(i)
      X <- do.call(rbind, lapply(origins[i], function(a) {
        cbind(aw_arima_marks(c(miss[seq_len(g)], a + seq_len(h)), a + h, o), B[seq_len(a + h - lost), , drop = FALSE])
      }))
      r <- aw_arima_unit()(w, X, rep(1L, N), len, as.integer(cumsum(c(1L, len))[seq_len(N)]), if (restricted) k else g + h, as.integer(o$ord),
                           matrix(0, 0L, d), eta[i, , drop = FALSE], 1L, 0L, 0)
      ahead <- g + seq_len(h)
      for (j in which(is.finite(r[, 1L]))) {
        V <- chol2inv(matrix(r[j, 5L + d + k + seq_len(k^2)], k))
        out$pred[i[j], ] <- y[origins[i[j]] + seq_len(h)] - r[j, 5L + d + ahead]
        out$se[i[j], ] <- sqrt(r[j, 2L] * diag(V)[ahead])
      }
    }
  }
  out
}

#' Forecasts of an ARIMA model
#'
#' @param object A model of [aw_arima()] or [aw_arima_select()].
#' @param n.ahead The number of periods.
#' @param newxreg The regressors in these periods, if the model has any (not the
#'   drift).
#' @param level The probability of the interval.
#' @param x,digits,main,ylab The forecast, and how to show it.
#' @param ... Further arguments for [plot()].
#' @return A list with the forecasts `pred`, their standard errors `se`, and the
#'   limits `lower` and `upper`. The standard errors allow for the estimation of the
#'   mean, the drift and the regression coefficients, which those of
#'   [stats::arima()] do not, but not for the estimation of the other coefficients
#'   or for a wrong model; [aw_forecast_check()] shows how often the intervals were
#'   right in the past.
#' @seealso [aw_arima()]
#' @examples
#' p <- predict(aw_arima(lh, c(1, 0, 0)), 6)
#' p
#' plot(p)
#' @export
predict.aw_arima <- function(object, n.ahead = 1L, newxreg = NULL, level = 0.95, ...) {
  if (!is.numeric(n.ahead) || length(n.ahead) != 1L || is.na(n.ahead) || n.ahead < 1) stop("`n.ahead` must be one whole number of at least 1.", call. = FALSE)
  aw_its_level(level)
  h <- as.integer(n.ahead)
  Z <- object$design
  n <- nrow(Z)
  new <- matrix(0, h, 0L)
  need <- setdiff(colnames(object$xreg), if (isTRUE(object$drift)) "drift")
  if (length(need)) {
    if (is.null(newxreg)) stop("The model has regressors: give their values for the ", h, " periods in `newxreg`.", call. = FALSE)
    new <- aw_arima_xreg(newxreg, h, need[1L], "`newxreg`")
    if (ncol(new) != length(need)) stop("`newxreg` needs ", length(need), " columns: ", paste(need, collapse = ", "), ".", call. = FALSE)
    if (all(need %in% colnames(new))) new <- new[, need, drop = FALSE]
  }
  if (isTRUE(object$drift)) new <- cbind(n + seq_len(h), new)
  if (ncol(new) < ncol(Z)) new <- cbind(1, new)
  o <- object$order
  f <- aw_arima_ahead(c(as.numeric(object$x), rep(NA_real_, h)), rbind(unname(Z), unname(new)), o, matrix(object$parameters, 1L), n, h, object$method == "REML")
  x <- stats::as.ts(object$x)
  as_ts <- function(v) stats::ts(v, start = stats::tsp(x)[2L] + stats::deltat(x), frequency = stats::frequency(x))
  q <- stats::qnorm((1 + level) / 2)
  p <- f$pred[1L, ]
  se <- f$se[1L, ]
  structure(list(pred = as_ts(p), se = as_ts(se), lower = as_ts(p - q * se), upper = as_ts(p + q * se), level = level, x = object$x,
                 method = aw_arima_label(o, if (isTRUE(object$drift)) " with drift" else ""), series = object$series), class = "aw_forecast")
}

#' @rdname predict.aw_arima
#' @export
print.aw_forecast <- function(x, digits = 4, ...) {
  cat("Forecasts of ", x$series, ", ", x$method, "\n\n", sep = "")
  lim <- paste0(format(100 * c(1 - x$level, 1 + x$level) / 2, trim = TRUE), "%")
  tab <- data.frame(as.numeric(x$pred), as.numeric(x$lower), as.numeric(x$upper))
  f <- stats::frequency(x$pred)
  when <- if (f %in% c(4, 7, 12)) {
    paste(floor(stats::time(x$pred) + 1e-6), if (f == 12) month.abb[stats::cycle(x$pred)] else paste0(if (f == 4) "Q" else "day ", stats::cycle(x$pred)))
  } else format(as.numeric(stats::time(x$pred)), digits = 7)
  dimnames(tab) <- list(when, c("Forecast", lim))
  print(tab, digits = digits)
  invisible(x)
}

#' @rdname predict.aw_arima
#' @export
plot.aw_forecast <- function(x, main = "", ylab = x$series, ...) {
  y <- stats::as.ts(x$x)
  n <- length(y)
  f <- stats::frequency(y)
  show <- max(1L, n - max(5L * length(x$pred), 3L * f) + 1L)
  y <- stats::window(y, start = stats::time(y)[show])
  t <- as.numeric(stats::time(x$pred))
  graphics::plot(range(stats::time(y), t), range(y, x$lower, x$upper, na.rm = TRUE), type = "n", xlab = "", ylab = ylab, main = main, las = 1, bty = "l", ...)
  graphics::polygon(c(t, rev(t)), c(x$lower, rev(x$upper)), col = "grey85", border = NA)
  graphics::lines(as.numeric(stats::time(y)), as.numeric(y), lwd = 1.5)
  graphics::lines(c(stats::time(y)[length(y)], t), c(y[length(y)], x$pred), lwd = 1.5, lty = 2)
  graphics::points(t, x$pred, pch = 21, bg = "white", cex = 0.8)
  invisible(x)
}

# ---- Choosing the orders ------------------------------------------------------

# Strength of the seasonal pattern (Wang, Smith and Hyndman, 2006): the share of
# the variance around the trend that it explains, from an STL decomposition.
aw_season_strength <- function(y, s) {
  n <- length(y)
  if (s < 2L || n < 3L * s) return(0)
  if (anyNA(y)) y <- stats::approx(which(!is.na(y)), y[!is.na(y)], seq_len(n), rule = 2)$y
  z <- stats::stl(stats::ts(y, frequency = s), s.window = 11)$time.series
  v <- stats::var(z[, "seasonal"] + z[, "remainder"])
  if (!(v > 0)) 0 else max(0, 1 - stats::var(z[, "remainder"]) / v)
}

# One more difference, or not? A model of the values with an unknown constant is also
# one of their differences: with the constant integrated out, its likelihood is the
# density of the differences. So the AICc of both can be compared, and the best of
# some small models decides.
aw_arima_differences <- function(x, y, s, d, D, max.d, max.D, Z, g) {
  strength <- aw_season_strength(y, s)
  if (is.na(D)) D <- as.integer(max.D > 0L && strength > 0.64)
  compared <- NULL
  if (is.na(d)) {
    d <- 0L
    g <- g[g[, 1L] <= 2L & g[, 2L] <= 2L & g[, 3L] <= 1L & g[, 4L] <= 1L & rowSums(g) <= 3L, , drop = FALSE]
    least <- function(d, constant, gone) {
      o <- aw_arima_order(c(0L, d, 0L), list(order = c(0L, D, 0L), period = s), s)
      set <- aw_arima_setup(x, o, Z, constant, constant && d + D == 1L)
      dat <- set$dat
      all <- dat$m + gone
      nn <- dat$n - all
      k <- rowSums(g) + ncol(set$Z) - gone + 1L
      ok <- nn - k - 1L >= 1L
      if (!any(ok)) return(Inf)
      # The constant itself, not a basis vector, has to be integrated out.
      det <- 2 * sum(log(abs(diag(dat$R)[seq_len(all)]))) - 2 * gone * log(if (D) s else 1)
      f <- vapply(aw_arima_grid(dat, g[ok, , drop = FALSE], s, all), function(r) r[1L], 0)
      min(aw_arima_ic(-0.5 * (nn * (log(2 * pi) + f + 1) + det), k[ok], nn)[, "aicc"])
    }
    while (d < max.d && d + D < 2L) {
      as.is <- least(d, TRUE, 1L)
      more <- least(d + 1L, FALSE, 0L)
      if (d + D == 0L) more <- min(more, least(1L, TRUE, 0L))
      compared <- rbind(compared, data.frame(d = d, as.is = as.is, one.more = more))
      if (as.is <= more) break
      d <- d + 1L
    }
  }
  list(d = as.integer(d), D = as.integer(D), strength = strength, compared = compared)
}

aw_arima_ic <- function(loglik, k, n) {
  cbind(aicc = -2 * loglik + 2 * k + ifelse(n - k - 1 > 0, 2 * k * (k + 1) / (n - k - 1), Inf), aic = -2 * loglik + 2 * k, bic = -2 * loglik + log(n) * k)
}

# Two searches, with less precision: from the best solution of a smaller model
# and from the best new point.
aw_arima_quick <- function(dat, ord, own, gone) {
  d <- sum(ord[1:4])
  if (d == 0L) return(aw_arima_run(dat, ord, matrix(0, 1L, 0L), 0L, gone)[1L, ])
  Y <- rbind(own, aw_arima_points(20L + 10L * d, d))
  f <- aw_arima_run(dat, ord, Y, 0L, gone)[, 1L]
  new <- seq_len(nrow(Y)) > NROW(own)
  i <- c(if (NROW(own)) which.min(ifelse(new, Inf, f)), which.min(ifelse(new, f, Inf)))
  r <- aw_arima_run(dat, ord, Y[i, , drop = FALSE], 100L, gone, 1e-7)
  r[which.min(r[, 1L]), ]
}

# The kernel's results for every model in the rows of g (p, q, P, Q; small models
# first), each from the solutions of the models with one term less and a new point.
aw_arima_grid <- function(dat, g, s, gone = dat$m) {
  key <- function(v) paste(v, collapse = " ")
  best <- list()
  lapply(seq_len(nrow(g)), function(i) {
    v <- as.integer(g[i, ])
    own <- NULL
    for (part in which(v > 0L)) {
      less <- v
      less[part] <- less[part] - 1L
      e <- best[[key(less)]]
      if (!is.null(e)) own <- rbind(own, append(e, 0, sum(v[seq_len(part)]) - 1L))
    }
    r <- aw_arima_quick(dat, c(v, s), own, gone)
    if (is.finite(r[1L])) best[[key(v)]] <<- r[5L + seq_len(sum(v))]
    r
  })
}

#' Choose an ARIMA model from all models
#'
#' Fits every ARIMA model up to the given orders and returns the one with the
#' smallest AICc (or AIC, BIC). `auto.arima()` in the forecast package takes a
#' shortcut by default and compares a few models near the first good one; its
#' complete search is slow. `aw_arima_select()` always compares all of them, with
#' the exact likelihood, and shows how close the next best models are.
#'
#' **The differences** come first. A seasonal difference is taken when the seasonal
#' pattern is strong (more than 0.64 of the variance around the trend; Wang, Smith
#' and Hyndman, 2006). Whether to model the values or their changes is then decided
#' by the likelihood as well. The usual way is a test for a unit root beforehand,
#' since models with and without a difference describe different data. But a model
#' of the values with an unknown mean is also a model of their changes, and with the
#' restricted likelihood both have the same data (Harville, 1974; Chen and Deo,
#' 2009). The smaller AICc among small models decides, up to two differences. In our
#' simulations this rule forecast as well as the KPSS test and told stable from
#' wandering series much better; the
#' [design record](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0020-arima.md)
#' has the numbers. When both are about equally good, the printed result says so.
#' Give `d` and `D` when you know better.
#'
#' **The search.** Each model starts from the solutions of the models with one
#' term less, so that a larger model never fits worse than a smaller one, and from
#' new points. The five best are then estimated as in [aw_arima()]. Models with a
#' root within one percent of the unit circle are listed but not chosen.
#'
#' A model chosen this way fits the past by construction. [aw_forecast_check()]
#' shows whether it forecasts better than repeating the last value.
#'
#' @inheritParams aw_arima
#' @param d,D The numbers of differences and of seasonal differences; `NA` lets
#'   the series decide.
#' @param max.p,max.q,max.P,max.Q The largest orders.
#' @param max.order The largest sum of the four orders.
#' @param max.d,max.D The largest numbers of differences to choose from.
#' @param constant `TRUE` or `FALSE` for models with or without a mean (or a
#'   drift, with one difference); `NA` for both.
#' @param ic `"aicc"`, `"aic"` or `"bic"`.
#' @return The chosen model, as from [aw_arima()], with the elements `models`, a
#'   table of all models from the best to the worst (the `edge` ones, close to a
#'   unit root, at the end), and `differences`: the strength of the season and, in
#'   `compared`, the AICc of the best small models as they are and with one more
#'   difference.
#' @references
#' Chen, W. W., & Deo, R. S. (2009). The restricted likelihood ratio test at the
#' boundary in autoregressive series. *Journal of Time Series Analysis*, 30(6),
#' 618-630.
#'
#' Harville, D. A. (1974). Bayesian inference for variance components using only
#' error contrasts. *Biometrika*, 61(2), 383-385.
#'
#' Hurvich, C. M., & Tsai, C.-L. (1989). Regression and time series model
#' selection in small samples. *Biometrika*, 76(2), 297-307.
#'
#' Hyndman, R. J., & Khandakar, Y. (2008). Automatic time series forecasting: The
#' forecast package for R. *Journal of Statistical Software*, 27(3), 1-22.
#'
#' Wang, X., Smith, K., & Hyndman, R. (2006). Characteristic-based clustering for
#' time series data. *Data Mining and Knowledge Discovery*, 13(3), 335-364.
#' @seealso [aw_arima()], [aw_forecast_check()]
#' @examples
#' fit <- aw_arima_select(LakeHuron)
#' fit
#' predict(fit, 5)
#' @export
aw_arima_select <- function(x, d = NA, D = NA, xreg = NULL, max.p = 5L, max.q = 5L, max.P = 2L, max.Q = 2L, max.order = 5L,
                            max.d = 2L, max.D = 1L, constant = NA, ic = c("aicc", "aic", "bic")) {
  call <- match.call()
  series <- deparse1(substitute(x))
  name <- deparse1(substitute(xreg))
  ic <- match.arg(ic)
  y <- aw_arima_series(x)
  n <- length(y)
  s <- aw_arima_period(x)
  if (s < 2L) max.P <- max.Q <- max.D <- 0L
  g <- as.matrix(expand.grid(p = 0:max.p, q = 0:max.q, P = 0:max.P, Q = 0:max.Q))
  g <- g[rowSums(g) <= max.order, , drop = FALSE]
  g <- g[order(rowSums(g)), , drop = FALSE]
  Z0 <- aw_arima_xreg(xreg, n, name)
  dif <- aw_arima_differences(x, y, s, d, D, max.d, max.D, Z0, g)
  o <- aw_arima_order(c(0L, dif$d, 0L), list(order = c(0L, dif$D, 0L), period = s), s)
  use <- if (o$d + o$D > 1L) FALSE else if (is.na(constant)) c(TRUE, FALSE) else isTRUE(constant)
  sets <- lapply(use, function(k) aw_arima_setup(x, o, Z0, k, k && o$d + o$D == 1L))
  key <- function(j, v) paste(c(j, v), collapse = " ")
  line <- function(j, v, res, k) {
    data.frame(p = v[1L], q = v[2L], P = v[3L], Q = v[4L], constant = use[j], parameters = k, loglik = res$loglik,
               aw_arima_ic(res$loglik, k, sets[[1L]]$dat$used), ar.root = res$roots[["ar"]], ma.root = res$roots[["ma"]])
  }
  best <- list()
  rows <- list()
  for (j in seq_along(use)) {
    dat <- sets[[j]]$dat
    k <- rowSums(g) + ncol(sets[[j]]$Z) + 1L
    fits <- aw_arima_grid(dat, g[dat$used - k - 1L >= 1L, , drop = FALSE], s)
    for (i in seq_along(fits)) if (is.finite(fits[[i]][1L])) {
      v <- as.integer(g[i, ])
      oi <- o
      oi$ord <- c(v, s)
      res <- aw_arima_result(dat, oi, sets[[j]]$Z, fits[[i]], dat$m)
      best[[key(j, v)]] <- res$eta
      rows[[length(rows) + 1L]] <- line(j, v, res, k[i])
    }
  }
  if (!length(rows)) stop("The series is too short for any of the models, or it does not vary.", call. = FALSE)
  tab <- do.call(rbind, rows)
  sort <- function(tab) {
    # Roots within one percent of the unit circle: such a model is about to cancel
    # a difference or a term, and its likelihood says little.
    tab$edge <- pmax(tab$ar.root, tab$ma.root) > 1 / 1.01
    tab <- tab[order(tab$edge, tab[[ic]]), ]
    rownames(tab) <- NULL
    tab
  }
  tab <- sort(tab)
  # The leaders once more, as aw_arima() fits them.
  done <- character()
  repeat {
    id <- paste(match(tab$constant, use), tab$p, tab$q, tab$P, tab$Q)
    i <- which(!(id %in% done))[1L]
    if (is.na(i) || i > 5L) break
    done <- c(done, id[i])
    j <- match(tab$constant[i], use)
    oi <- o
    oi$ord <- c(as.integer(tab[i, c("p", "q", "P", "Q")]), s)
    r <- aw_arima_climb(sets[[j]]$dat, oi$ord, own = if (sum(oi$ord[1:4])) matrix(best[[id[i]]], 1L))$best[1L, ]
    res <- aw_arima_result(sets[[j]]$dat, oi, sets[[j]]$Z, r, sets[[j]]$dat$m)
    best[[id[i]]] <- res$eta
    tab[i, setdiff(names(tab), "edge")] <- line(j, oi$ord[1:4], res, tab$parameters[i])
    tab <- sort(tab)
  }
  v <- as.integer(tab[1L, c("p", "q", "P", "Q")])
  j <- match(tab$constant[1L], use)
  o <- aw_arima_order(c(v[1L], o$d, v[2L]), list(order = c(v[3L], o$D, v[4L]), period = s), s)
  fit <- aw_arima_fit(x, o, sets[[j]], "ML", NULL, if (sum(v)) matrix(best[[key(j, v)]], 1L), call, series)
  fit$models <- tab
  fit$ic <- ic
  fit$differences <- dif
  fit
}

# ---- Are the forecasts any good? -------------------------------------------------

#' Does an ARIMA model forecast better than the simplest rule?
#'
#' A model can describe the past well and forecast badly. This function replays
#' the past: it stands at each period of the second part of the series, estimates
#' the model again from the values up to then, forecasts the next `h`, and compares
#' with what came. The yardstick is the better of two rules that need no model:
#' the last value stays, or, for seasonal series, the value of a year before
#' returns.
#'
#' The verdict rests on the mean absolute error of the forecasts 1 to `h` periods
#' ahead and on a test whether both are equally good on average (Diebold and Mariano,
#' 1995). Forecasts made at neighbouring times are for almost the same periods, so
#' that their errors are alike. The usual form of the test does not allow for this
#' enough: when the forecasts cover two to five times `h` periods, it finds a
#' difference that is not there in 10% to 28% of the cases, also with the correction of
#' Harvey, Leybourne and Newbold (1997). `aw_forecast_check()` uses the variance of
#' Coroneo and Iacone (2020) with the distribution for forecasts that overlap. This is
#' exact when the periods add independent, normally distributed errors of equal size, and
#' close to it otherwise: in simulated series the test found a difference that is not
#' there in 4% to 5% of the cases, also with heavy tails.
#'
#' `inside` says how often the values fell into the 95% intervals; much less than 95%
#' means that the intervals are too narrow for decisions.
#'
#' The orders of the model stay the same; when they were chosen from the whole
#' series, the check is a little too kind to the model. Regressors enter with
#' their actual later values.
#'
#' @param model A model of [aw_arima()] or [aw_arima_select()].
#' @param h How many periods ahead; by default one season, or 3 when the series
#'   has none.
#' @param first The number of values before the first forecast; by default half of
#'   the series, but enough for the model.
#' @param level The probability of the intervals.
#' @return A list of class `"aw_forecast_check"`: `errors`, the mean absolute
#'   errors of the model and of the rules for each distance; `ratio`, the model's
#'   error divided by that of the better rule; `p.value`; `inside`; `verdict`, one
#'   sentence; and `forecasts`, all forecasts with the actual values.
#' @references
#' Coroneo, L., & Iacone, F. (2020). Comparing predictive accuracy in small samples
#' using fixed-smoothing asymptotics. *Journal of Applied Econometrics*, 35(4),
#' 391-409.
#'
#' Diebold, F. X., & Mariano, R. S. (1995). Comparing predictive accuracy.
#' *Journal of Business & Economic Statistics*, 13(3), 253-263.
#'
#' Harvey, D., Leybourne, S., & Newbold, P. (1997). Testing the equality of
#' prediction mean squared errors. *International Journal of Forecasting*, 13(2),
#' 281-291.
#'
#' Tashman, L. J. (2000). Out-of-sample tests of forecasting accuracy: An analysis
#' and review. *International Journal of Forecasting*, 16(4), 437-450.
#' @seealso [aw_arima()], [aw_arima_select()]
#' @examples
#' fit <- aw_arima(log(UKgas), c(0, 1, 1), c(0, 1, 1))
#' aw_forecast_check(fit)
#' @export
aw_forecast_check <- function(model, h = NULL, first = NULL, level = 0.95) {
  if (!inherits(model, "aw_arima")) stop("`model` must be a model of aw_arima() or aw_arima_select().", call. = FALSE)
  aw_its_level(level)
  y <- as.numeric(model$x)
  n <- length(y)
  o <- model$order
  Z <- model$design
  s <- aw_arima_period(model$x)
  if (o$P + o$D + o$Q) s <- o$s
  whole <- function(v, what, least) {
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < least) stop("`", what, "` must be one whole number of at least ", least, ".", call. = FALSE)
    as.integer(v)
  }
  h <- if (is.null(h)) if (s > 1L) s else 3L else whole(h, "h", 1L)
  lost <- o$d + o$D * o$s
  least <- max(lost + sum(o$ord[1:4]) + ncol(Z) + 5L, if (s > 1L) s)
  first <- if (is.null(first)) as.integer(max(ceiling(n / 2), least, if (s > 1L) 2L * s)) else whole(first, "first", least)
  if (n - h - first < 7L) {
    stop("The series is too short for this check: with ", n, " values, ", first, " of them before the first forecast, and ", h, " periods ahead, ",
         max(0L, n - h - first + 1L), " forecasts are possible; it needs 8. Take a smaller `h` or `first`.", call. = FALSE)
  }
  origins <- first:(n - h)
  eta <- aw_arima_again(y, Z, o, model$parameters, origins, model$method == "REML")
  f <- aw_arima_ahead(y, Z, o, eta, origins, h, model$method == "REML")
  q <- stats::qnorm((1 + level) / 2)
  from <- rep(origins, h)
  ahead <- rep(seq_len(h), each = length(origins))
  f <- data.frame(from = from, ahead = ahead, actual = y[from + ahead], model = as.numeric(f$pred), lower = as.numeric(f$pred - q * f$se),
                  upper = as.numeric(f$pred + q * f$se), last = y[from])
  if (s > 1L) f$season <- y[from + ahead - s * ceiling(ahead / s)]
  # Missing values cannot be compared; every origin counts with the rest.
  err <- abs(as.matrix(f[c("model", "last", if (s > 1L) "season")]) - f$actual)
  ok <- stats::complete.cases(err)
  hit <- f$actual >= f$lower & f$actual <= f$upper
  by <- function(v) as.numeric(tapply(v[ok], factor(f$ahead[ok], seq_len(h)), mean))
  errors <- data.frame(ahead = seq_len(h), apply(err, 2L, by, simplify = FALSE), inside = by(hit))
  left <- length(unique(f$from[ok]))
  if (left < 8L) {
    stop("The series has too many missing values for this check: it needs 8 periods from which a forecast can be compared with later values, and there ",
         if (left == 1L) "is 1." else paste0("are ", left, "."), call. = FALSE)
  }
  all <- colMeans(err[ok, , drop = FALSE])
  rule <- names(all)[-1L][which.min(all[-1L])]
  test <- aw_dm_test(as.numeric(tapply((err[, "model"] - err[, rule])[ok], f$from[ok], mean)), h)
  out <- list(errors = errors, ratio = all[["model"]] / all[[rule]], p.value = test$p, statistic = test$t, rule = rule, inside = mean(hit[ok]),
              forecasts = f, h = h, first = first, origins = length(origins), level = level,
              model = aw_arima_label(o, if (isTRUE(model$drift)) " with drift" else ""), series = model$series, n = n, season = s)
  out$verdict <- aw_forecast_verdict(out)
  structure(out, class = "aw_forecast_check")
}

aw_forecast_verdict <- function(x) {
  what <- if (x$rule == "last") "repeating the last value" else if (x$season %in% c(4L, 12L, 52L)) "repeating the value of a year before" else "repeating the value of the last season"
  size <- paste0(format(round(100 * abs(1 - x$ratio)), trim = TRUE), "%")
  p <- paste0("p ", if (x$p.value < 1e-4) "< 0.0001" else paste("=", format(signif(x$p.value, 2), scientific = FALSE)))
  if (x$ratio < 1 && x$p.value < 0.05) return(paste0("The model forecasts better than ", what, ": its errors are ", size, " smaller (", p, ")."))
  if (x$ratio < 1) {
    return(paste0("It is not shown that the model forecasts better than ", what, ": its errors are ", size, " smaller, which chance can explain (", p, ")."))
  }
  paste0("The model does not forecast better than ", what, ": its errors are ", size, " larger (", p, ").")
}

# The parameters estimated again from the values up to each origin: from the
# solution for the whole series and from the best new point.
aw_arima_again <- function(y, Z, o, eta, origins, restricted) {
  d <- length(eta)
  out <- matrix(0, length(origins), d)
  if (d == 0L) return(out)
  n <- length(y)
  miss <- which(is.na(y))
  y[miss] <- 0
  w <- as.numeric(aw_arima_diff(y, o))
  B <- aw_arima_diff(Z, o)
  if (ncol(Z)) B <- unname(B %*% backsolve(qr.R(qr(B)), diag(ncol(Z))))
  A <- aw_arima_marks(miss, n, o)
  size <- as.integer(origins - (n - length(w)))
  start <- rbind(pmin(pmax(eta, -3), 3), aw_arima_points(20L + 10L * d, d))
  before <- findInterval(origins, miss)
  for (g in unique(before)) {
    i <- which(before == g)
    X <- cbind(A[, seq_len(g), drop = FALSE], B)
    if (ncol(B) && qr(X[seq_len(size[i[1L]]), , drop = FALSE])$rank < ncol(X)) {
      stop("A regressor does not vary in the first ", origins[i[1L]], " values, so the model cannot be estimated from them: take a larger `first`.", call. = FALSE)
    }
    one <- rep(1L, length(i))
    r <- aw_arima_unit()(w, X, one, size[i], one, if (restricted) ncol(X) else g, as.integer(o$ord), start, matrix(0, 0L, d), 2L, 200L, 1e-9)
    out[i, ] <- r[, 5L + seq_len(d)]
  }
  out
}

# Are two forecasts equally good on average (Diebold and Mariano, 1995)? `d` are the
# differences of their losses at k times one after the other. Their mean is measured
# against the variation of the m longest waves in d (Coroneo and Iacone, 2020), so that
# autocorrelation counts. Forecasts for the next h periods share most of these periods with
# those of the neighbouring times; the p-value is the exact one for differences that are
# means over h independent normal periods. For h = 1 this is the t distribution with 2 m
# degrees of freedom, otherwise the integral of Imhof (1961).
aw_dm_test <- function(d, h) {
  k <- length(d)
  m <- max(1L, floor(k^(1 / 3) + 1e-9))
  w <- 2 * pi * outer(seq_len(m), seq_len(k)) / k
  A <- rbind(1, sqrt(2) * cos(w), sqrt(2) * sin(w)) / sqrt(k)
  a <- drop(A %*% d)
  s <- mean(a[-1L]^2)
  if (!(s > 1e-20 * a[1L]^2)) return(list(t = NA_real_, p = 1))
  t <- a[1L] / sqrt(s)
  if (h == 1L) return(list(t = t, p = 2 * stats::pt(-abs(t), 2 * m)))
  # The waves as sums over the k + h - 1 periods.
  at <- seq_len(k + h - 1L)
  S <- rbind(0, apply(A, 1L, cumsum))
  L <- qr.R(qr(S[pmin(at, k) + 1L, ] - S[pmax(at - h, 0L) + 1L, ]))
  v <- eigen(L %*% (c(1, rep(-t^2 / (2 * m), 2L * m)) * t(L)), symmetric = TRUE, only.values = TRUE)$values
  v <- v / max(abs(v))
  f <- function(x) vapply(x / (1 - x), function(u) sin(sum(atan(v * u)) / 2) / (u * prod((1 + (v * u)^2)^0.25)), 0) / (1 - x)^2
  p <- 0.5 + stats::integrate(f, 0, 1, rel.tol = 1e-8, subdivisions = 2000L, stop.on.error = FALSE)$value / pi
  list(t = t, p = min(1, max(0, p)))
}

#' @export
print.aw_forecast_check <- function(x, digits = 4, ...) {
  cat("Forecasts of ", x$series, " by ", x$model, "\n", x$origins, " times ", if (x$h > 1L) paste0("1 to ", x$h, " periods") else "one period",
      " ahead, the first after ", x$first, " of ", x$n, " values, each from a new estimate\n\nMean absolute errors\n", sep = "")
  tab <- x$errors
  if (nrow(tab) > 12L) tab <- tab[unique(round(seq(1, nrow(tab), length.out = 12L))), ]
  tab$inside <- paste0(round(100 * tab$inside), "%")
  names(tab) <- c("ahead", "model", "last value", if ("season" %in% names(tab)) "last season", "in the interval")
  print(tab, digits = digits, row.names = FALSE)
  cat("\n", paste(strwrap(x$verdict, 90L), collapse = "\n"), "\n", sep = "")
  cat("The ", format(100 * x$level), "% intervals contained ", round(100 * x$inside), "% of the values", if (x$inside < x$level - 0.1) ": they are too narrow", ".\n", sep = "")
  invisible(x)
}
