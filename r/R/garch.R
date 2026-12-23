# GARCH models of volatility (ADR-0022): the native kernel, aw_garch() with its tests by
# simulated series and its checks, the forecasts and aw_garch_check().

# ---- The kernel -----------------------------------------------------------------------

# The likelihood with its exact derivatives, maximised for many windows of a series in
# one call.
#
#   u[t] = y[t] - mu - X[t, ] b - lambda h[t]^(1/2 or 1)
#   e[t] = u[t] - ar[1] u[t - 1] - ... - ma[1] e[t - 1] - ...
#   GARCH   h[t] = omega exp(V[t, ] zeta) + alpha[i] e[t - i]^2 + beta[j] h[t - j]
#   GJR     the same with alpha[i] + gamma[i] after a negative e[t - i]
#   EGARCH  log h[t] = omega + V[t, ] zeta + alpha[i] z[t - i] +
#           gamma[i] (|z[t - i]| - E|z|) + beta[j] log h[t - j],  z = e / sqrt(h)
#
# with e / sqrt(h) normal, or Student's t with variance one. The first residuals (as
# many as ar has terms) have no ARMA terms. The recursion of h starts from the mean of
# the squared residuals calculated without lambda, s0. Either h and e^2 have this value
# before the series (e^2 after a negative e: the mean of those squares, with zeros for
# the others), or the first variances, as many as the longest lag, are s0.
#
# A change of one variance changes the later ones. In GARCH this influence dies out. In
# EGARCH, and where h is part of the mean, there are parameters for which it grows, so
# that the likelihood is chaotic and has false peaks (Wintenberger, 2013; Blasques et al.,
# 2018). The search keeps to parameters for which the influence of a variance at any time
# never grows more than tenfold. At real peaks it hardly grows at all. A search that ends
# at the border of this region has found no peak; its result counts only when no other
# search finds one.
#
# y, X, V   the series and the regressors of the mean and of the variance; one row
#           more than the last window needs when `more` > 0
# from, len the first row and the number of rows of each window
# spec      type (1 GARCH, 2 GJR, 3 EGARCH), orders of alpha and beta, of ar and ma,
#           lambda (0 none, 1 standard deviation, 2 variance), 1 for Student's t, 1 for
#           values before the series (0: the first variances are s0)
# start     candidate values, one row each, on the scale of the search: ar, ma and
#           the beta of EGARCH as the inverse tanh of partial autocorrelations; the
#           parts of the persistence as logarithms of their ratio to one minus the
#           persistence; omega as the logarithm of the long-run variance; the first
#           gamma of EGARCH as the sum of all, which is not negative, as the alpha of
#           GARCH; degrees of freedom as log(nu - 2); the others as they are
# own       a further candidate for each window (one row each), or no rows
# metric    the inverse second derivatives of the mean log-likelihood on the scale of
#           the search, from which each search begins, or no rows (then from the squared
#           scores). A search never leaves the space that the columns of this matrix
#           span, so that it can also hold a linear restriction.
# tries     how many of the best candidates are followed to an optimum
# maxit     the largest number of steps (0: only evaluate the candidates)
# tol       a search ends when two steps in a row gain less than this
# falls     GJR: the share that negative e are taken to have in the squares e^2 / h of each
#           window, one half for symmetric e. The persistence, which stays below one, counts
#           gamma with it.
# more      1: also the variance and the mean one step ahead; 2: also the matrix of
#           second derivatives and the sum of the squared scores; 3: the series instead;
#           4: as 2, with second derivatives from differences to one side, in half the time
# One row per window: minus the mean log-likelihood, evaluations, steps of the best
# search (-1: no search has found a peak), its largest gradient component, variance and
# mean one step ahead, the K parameters, the same on the scale of the search, and with
# more = 2 or 4 the two K by K matrices. With more = 3, for the first window, one row per
# period: e, h, the K scores and the K derivatives of e / sqrt(h).
aw_garch_kernel <- function(y, X, V, from, len, spec, start, own, metric, tries, maxit, tol, falls, more) {
  type <- spec[1L]
  p <- spec[2L]
  q <- spec[3L]
  a <- spec[4L]
  m <- spec[5L]
  inm <- spec[6L]
  st <- spec[7L]
  pre <- spec[8L]
  r <- ncol(X)
  v <- ncol(V)
  N <- length(from)
  nc <- nrow(start)
  # The parameters: mu, b, ar, ma, lambda, omega, zeta, alpha, gamma, beta, nu; i.. is
  # the position before the first of a kind.
  g <- 0L
  if (type > 1L) g <- p
  la <- 0L
  if (inm > 0L) la <- 1L
  iar <- 1L + r
  ima <- iar + a
  iin <- ima + m
  iom <- iin + la + 1L
  iz <- iom
  ial <- iz + v
  iga <- ial + p
  ibe <- iga + g
  inu <- ibe + q
  K <- inu + st
  # The residuals depend on the parameters of the mean, with lambda on all.
  ke <- iin
  if (inm > 0L) ke <- K
  np <- p + g + q
  mx <- p
  if (q > mx) mx <- q
  if (a > mx) mx <- a
  if (m > mx) mx <- m
  R <- mx + 1L
  # The first variances that are s0.
  fix <- mx
  if (pre == 1L) fix <- 0L
  most <- 0L
  for (i in seq_len(N)) if (len[i] > most) most <- len[i]
  most <- most + 1L
  # The columns before the second derivatives and before the squared scores.
  oh <- 6L + 2L * K
  ob <- oh + K * K
  wide <- oh
  if (more == 2L || more == 4L) wide <- ob + K * K
  out <- matrix(0, N, wide)
  if (more == 3L) out <- matrix(0, len[1L], 2L + 2L * K)
  u0 <- matrix(0, most, 1L)
  e0 <- matrix(0, most, 1L)
  # For every period: u, e, h (or log h); for EGARCH z, |z| and 1 / sqrt(h), otherwise the
  # variance of the regressors; the derivatives of the likelihood by e and h, and the sums
  # of the second pass.
  un <- matrix(0, most, 1L)
  en <- matrix(0, most, 1L)
  hn <- matrix(0, most, 1L)
  zn <- matrix(0, most, 1L)
  qn <- matrix(0, most, 1L)
  rn <- matrix(0, most, 1L)
  pe <- matrix(0, most, 1L)
  ph <- matrix(0, most, 1L)
  # This influence: on h (or log h), on the news that the next variances react to, on u
  # and on e.
  dl <- matrix(0, most, 1L)
  dz <- matrix(0, most, 1L)
  du <- matrix(0, most, 1L)
  dv <- matrix(0, most, 1L)
  ae <- matrix(0, most + mx, 1L)
  ah <- matrix(0, most + mx, 1L)
  de0 <- matrix(0, iin, most)
  # The last values, in turn: e, u, h, log h, and the derivatives of e, u and h (or
  # of log h for EGARCH).
  re <- numeric(R)
  ru <- numeric(R)
  rh <- numeric(R)
  rl <- numeric(R)
  dE <- matrix(0, K, R)
  dU <- matrix(0, K, R)
  dH <- matrix(0, K, R)
  dn <- matrix(0, K, 1L)
  sc <- matrix(0, K, 1L)
  ds0 <- matrix(0, K, 1L)
  ds1 <- matrix(0, K, 1L)
  gn <- matrix(0, K, 1L)
  g0 <- matrix(0, K, 1L)
  B <- matrix(0, K, K)
  J <- matrix(0, K, K)
  U <- matrix(0, K, K)
  H <- matrix(0, K, K)
  A2 <- matrix(0, K, K)
  G2 <- matrix(0, K, K)
  D1 <- matrix(0, mx + 1L, mx + 1L)
  D2 <- matrix(0, mx + 1L, mx + 1L)
  a1 <- numeric(mx + 1L)
  a2 <- numeric(mx + 1L)
  th <- numeric(K)
  pt <- numeric(K)
  x <- numeric(K)
  bx <- numeric(K)
  bt <- numeric(K)
  gr <- numeric(K)
  go <- numeric(K)
  dir <- numeric(K)
  sv <- numeric(K)
  hy <- numeric(K)
  lo <- numeric(K)
  hi <- numeric(K)
  del <- numeric(K)
  fc <- numeric(nc + 1L)
  used <- integer(nc + 1L)
  opt <- matrix(0, nc + 1L, K)
  kind <- integer(nc + 1L)
  tx <- numeric(K)
  rx <- numeric(K)
  rt <- numeric(K)
  # The edges: partial autocorrelations of 0.99999997, parts of the persistence of
  # 3e-7, degrees of freedom between 2.02 and 500.
  for (j in seq_len(K)) {
    lo[j] <- -1e6
    hi[j] <- 1e6
  }
  for (j in seq_len(a + m)) {
    lo[iar + j] <- -9
    hi[iar + j] <- 9
  }
  lo[iom] <- -30
  hi[iom] <- 30
  if (type < 3L) for (j in seq_len(np)) {
    lo[ial + j] <- -15
    hi[ial + j] <- 15
  }
  if (type == 3L) lo[iga + 1L] <- 0
  if (type == 3L) for (j in seq_len(q)) {
    lo[ibe + j] <- -9
    hi[ibe + j] <- 9
  }
  if (st == 1L) {
    lo[K] <- log(0.02)
    hi[K] <- log(498)
  }
  for (b in seq_len(N)) {
    n <- len[b]
    o <- from[b] - 1L
    n1 <- n
    if (more > 0L) n1 <- n + 1L
    evals <- 0
    best <- Inf
    bit <- 0L
    bgr <- 0
    ahh <- 0
    ahm <- 0
    cand <- nc
    if (nrow(own) > 0L) cand <- nc + 1L
    # mode 0: a candidate; 1: the first point of a search; 2: a step; 3: the result;
    # 4: a neighbour of the result, for the second derivatives.
    mode <- 0L
    at <- 1L
    comp <- 1L
    sg <- 1
    fx <- 0
    fy <- 0
    slope <- 0
    step <- 1
    it <- 0L
    big <- 0
    run <- 0L
    good <- 0L
    top <- Inf
    known <- 0L
    same <- 0L
    hit <- 0L
    low <- 0L
    off <- 0
    repeat {
      # ---- The point to evaluate ----
      if (mode == 0L) {
        if (at <= nc) for (j in seq_len(K)) pt[j] <- start[at, j]
        if (at > nc) for (j in seq_len(K)) pt[j] <- own[b, j]
      }
      if (mode == 1L) for (j in seq_len(K)) pt[j] <- x[j]
      if (mode == 2L) for (j in seq_len(K)) {
        w <- x[j] + step * dir[j]
        if (w > hi[j]) w <- hi[j]
        if (w < lo[j]) w <- lo[j]
        pt[j] <- w
      }
      if (mode == 3L) for (j in seq_len(K)) pt[j] <- bx[j]
      # What is needed: 0 the value, 1 the gradient too, 2 the squared scores too.
      need <- 1L
      if (mode == 0L) need <- 0L
      if (mode == 1L && nrow(metric) == 0L || mode == 3L) need <- 2L
      full <- 0L
      if (need == 2L) full <- 1L
      if (mode == 4L) {
        for (j in seq_len(K)) th[j] <- bt[j]
        if (comp > 0L) th[comp] <- bt[comp] + sg * del[comp]
      }
      if (mode != 4L) {
        # ---- Parameters and their derivatives, J ----
        for (j in seq_len(K)) {
          th[j] <- pt[j]
          for (i in seq_len(K)) J[i, j] <- 0
          J[j, j] <- 1
        }
        # Autoregression, moving average and beta of EGARCH from partial
        # autocorrelations.
        for (part in 1:3) {
          i0 <- iar
          mm <- a
          sgn <- 1
          if (part == 2L) {
            i0 <- ima
            mm <- m
            sgn <- -1
          }
          if (part == 3L) {
            i0 <- ibe
            mm <- q
            if (type < 3L) mm <- 0L
          }
          for (j in seq_len(mm)) {
            w <- 1 - 2 / (exp(2 * pt[i0 + j]) + 1)
            for (i in seq_len(j)) {
              a2[i] <- a1[i]
              for (l in seq_len(j)) D2[i, l] <- D1[i, l]
            }
            a1[j] <- w
            for (l in seq_len(mm)) D1[j, l] <- 0
            for (i in seq_len(j)) D1[i, j] <- 0
            D1[j, j] <- 1 - w * w
            if (j > 1L) for (i in 1:(j - 1L)) {
              a1[i] <- a2[i] - w * a2[j - i]
              for (l in 1:(j - 1L)) D1[i, l] <- D2[i, l] - w * D2[j - i, l]
              D1[i, j] <- -(1 - w * w) * a2[j - i]
            }
          }
          for (j in seq_len(mm)) {
            th[i0 + j] <- sgn * a1[j]
            for (l in seq_len(mm)) J[i0 + j, i0 + l] <- sgn * D1[j, l]
          }
        }
        if (type < 3L) {
          # The persistence is a sum of parts between 0 and 1; for GJR the parts of
          # positive and of negative residuals.
          w <- 1
          for (j in seq_len(np)) w <- w + exp(pt[ial + j])
          for (j in seq_len(np)) sc[j, 1L] <- exp(pt[ial + j]) / w
          f <- exp(pt[iom])
          th[iom] <- f / w
          J[iom, iom] <- f / w
          for (l in seq_len(np)) J[iom, ial + l] <- -f / w * sc[l, 1L]
          for (j in seq_len(np)) for (l in seq_len(np)) {
            f <- -sc[j, 1L] * sc[l, 1L]
            if (j == l) f <- f + sc[j, 1L]
            U[j, l] <- f
          }
          for (j in seq_len(np)) {
            th[ial + j] <- sc[j, 1L]
            for (l in seq_len(np)) J[ial + j, ial + l] <- U[j, l]
          }
          if (type == 2L) for (j in seq_len(p)) {
            th[ial + j] <- sc[j, 1L] / (1 - falls[b])
            th[iga + j] <- sc[p + j, 1L] / falls[b] - th[ial + j]
            for (l in seq_len(np)) {
              J[ial + j, ial + l] <- U[j, l] / (1 - falls[b])
              J[iga + j, ial + l] <- U[p + j, l] / falls[b] - J[ial + j, ial + l]
            }
          }
        }
        if (type == 3L) {
          w <- 1
          for (j in seq_len(q)) w <- w - th[ibe + j]
          th[iom] <- w * pt[iom]
          J[iom, iom] <- w
          for (l in seq_len(q)) {
            f <- 0
            for (j in seq_len(q)) f <- f + J[ibe + j, ibe + l]
            J[iom, ibe + l] <- -pt[iom] * f
          }
          if (p > 1L) for (j in 2:p) {
            th[iga + 1L] <- th[iga + 1L] - pt[iga + j]
            J[iga + 1L, iga + j] <- -1
          }
        }
        if (st == 1L) {
          w <- exp(pt[K])
          th[K] <- 2 + w
          J[K, K] <- w
        }
      }
      # ---- Constants of the distribution ----
      const <- -0.91893853320467274178
      dconst <- 0
      nu <- 0
      nu2 <- 1
      kap <- 0.79788456080286535588
      dkap <- 0
      if (st == 1L) {
        nu <- th[K]
        nu2 <- nu - 2
        lgd <- 0
        psd <- 0
        for (i in 1:2) {
          # log Gamma and its derivative at (nu + 1) / 2 and nu / 2, by Stirling's
          # series from 15 on.
          w <- (nu + 1) / 2
          if (i == 2L) w <- nu / 2
          f <- 1
          psi <- 0
          while (w < 15) {
            f <- f * w
            psi <- psi - 1 / w
            w <- w + 1
          }
          z2 <- 1 / (w * w)
          lg <- (w - 0.5) * log(w) - w - log(f) + (1 / 12 - z2 * (1 / 360 - z2 * (1 / 1260 - z2 * (1 / 1680 - z2 * (1 / 1188 - z2 * 691 / 360360))))) / w
          psi <- psi + log(w) - 0.5 / w - z2 * (1 / 12 - z2 * (1 / 120 - z2 * (1 / 252 - z2 * (1 / 240 - z2 * (1 / 132 - z2 * 691 / 32760)))))
          if (i == 1L) {
            lgd <- lg
            psd <- psi
          }
          if (i == 2L) {
            lgd <- lgd - lg
            psd <- 0.5 * (psd - psi)
          }
        }
        const <- lgd - 0.5 * log(3.14159265358979323846 * nu2)
        dconst <- psd - 0.5 / nu2
        kap <- exp(lgd + 0.69314718055994530942 + 0.5 * log(nu2 / 3.14159265358979323846) - log(nu - 1))
        dkap <- kap * (0.5 / nu2 + psd - 1 / (nu - 1))
      }
      # ---- Residuals without lambda, and the first variance ----
      s0 <- 0
      s1 <- 0
      for (k in seq_len(iin)) {
        ds0[k, 1L] <- 0
        ds1[k, 1L] <- 0
      }
      for (t in seq_len(n1)) {
        i <- o + t
        f <- y[i] - th[1L]
        for (j in seq_len(r)) f <- f - X[i, j] * th[1L + j]
        u0[t, 1L] <- f
        if (t > a) {
          for (j in seq_len(a)) f <- f - th[iar + j] * u0[t - j, 1L]
          for (j in seq_len(m)) if (t > j) f <- f - th[ima + j] * e0[t - j, 1L]
        }
        e0[t, 1L] <- f
        if (t <= n) {
          s0 <- s0 + f * f
          if (f < 0) s1 <- s1 + f * f
        }
        if (need == 2L) {
          de0[1L, t] <- -1
          for (j in seq_len(r)) de0[1L + j, t] <- -X[i, j]
          if (iin > iar) {
            for (k in (iar + 1L):iin) de0[k, t] <- 0
            if (t > a) {
              for (j in seq_len(a)) {
                de0[1L, t] <- de0[1L, t] + th[iar + j]
                for (l in seq_len(r)) de0[1L + l, t] <- de0[1L + l, t] + th[iar + j] * X[i - j, l]
                de0[iar + j, t] <- de0[iar + j, t] - u0[t - j, 1L]
              }
              for (j in seq_len(m)) if (t > j) {
                for (k in seq_len(iin)) de0[k, t] <- de0[k, t] - th[ima + j] * de0[k, t - j]
                de0[ima + j, t] <- de0[ima + j, t] - e0[t - j, 1L]
              }
            }
          }
          if (t <= n) {
            for (k in seq_len(iin)) ds0[k, 1L] <- ds0[k, 1L] + 2 * f * de0[k, t]
            if (type == 2L && f < 0) for (k in seq_len(iin)) ds1[k, 1L] <- ds1[k, 1L] + 2 * f * de0[k, t]
          }
        }
      }
      s0 <- s0 / n
      s1 <- s1 / n
      for (k in seq_len(iin)) {
        ds0[k, 1L] <- ds0[k, 1L] / n
        ds1[k, 1L] <- ds1[k, 1L] / n
      }
      # ---- Variances and scores ----
      for (k in seq_len(K)) {
        gn[k, 1L] <- 0
        dn[k, 1L] <- 0
        if (need == 2L) for (j in seq_len(K)) B[j, k] <- 0
      }
      om <- th[iom]
      # The likelihood of EGARCH has a kink wherever a residual is zero. Its second
      # derivatives are those of the model with sqrt(z^2 + 0.2^2) for |z|, less the mean
      # difference of the two: an average over the residuals close to zero.
      c2 <- 0
      if (mode == 4L && type == 3L) c2 <- 0.04
      sums <- 0
      sumz <- 0
      sumd <- 0
      logs <- 0
      logz <- 0
      prod <- 1
      prodz <- 1
      bad <- 0L
      if (!(s0 > 0) || !(s0 < 1e200)) bad <- 1L
      cur <- 0L
      # ---- The value, and the gradient by the adjoint method ----
      # The gradient takes a second pass, from the last period to the first, that collects
      # what a change of each variance and each residual does to the whole likelihood. So
      # it costs about as much as the value, whatever the number of parameters. The squared
      # scores and the series need the derivatives of every period: see below.
      if (bad == 0L && full == 0L) {
        lam <- 0
        if (inm > 0L) lam <- th[iom - 1L]
        l1 <- log(s0)
        w1 <- 1 / nu2
        wild <- 0L
        if ((type == 3L || inm > 0L) && mode != 4L) wild <- 1L
        d1 <- 1
        if (type < 3L) d1 <- s0
        for (t in seq_len(n)) {
          i <- o + t
          h <- s0
          lh <- l1
          if (t > fix && type < 3L) {
            h <- om
            if (v > 0L) {
              f <- 0
              for (j in seq_len(v)) f <- f + V[i, j] * th[iz + j]
              h <- om * exp(f)
              qn[t, 1L] <- h
            }
            for (j in seq_len(p)) {
              w <- th[ial + j]
              if (t > j) {
                f <- en[t - j, 1L]
                if (type == 2L && f < 0) w <- w + th[iga + j]
                h <- h + w * f * f
              }
              if (t <= j) {
                h <- h + w * s0
                if (type == 2L) h <- h + th[iga + j] * s1
              }
            }
            for (j in seq_len(q)) {
              w <- s0
              if (t > j) w <- hn[t - j, 1L]
              h <- h + th[ibe + j] * w
            }
          }
          if (t > fix && type == 3L) {
            lh <- om
            for (j in seq_len(v)) lh <- lh + V[i, j] * th[iz + j]
            for (j in seq_len(p)) if (t > j) lh <- lh + th[ial + j] * zn[t - j, 1L] + th[iga + j] * qn[t - j, 1L]
            for (j in seq_len(q)) {
              w <- l1
              if (t > j) w <- hn[t - j, 1L]
              lh <- lh + th[ibe + j] * w
            }
            if (!(abs(lh) < 200)) {
              bad <- 1L
              break
            }
            h <- exp(lh)
          }
          if (!(h > 0) || !(h < 1e200)) {
            bad <- 1L
            break
          }
          e <- e0[t, 1L]
          if (inm > 0L) {
            f <- h
            if (inm == 1L) f <- sqrt(h)
            e <- u0[t, 1L] - lam * f
            un[t, 1L] <- e
            if (t > a) {
              for (j in seq_len(a)) e <- e - th[iar + j] * un[t - j, 1L]
              for (j in seq_len(m)) if (t > j) e <- e - th[ima + j] * en[t - j, 1L]
            }
          }
          en[t, 1L] <- e
          f <- 1 / h
          z2 <- e * e * f
          if (wild == 1L) {
            w <- d1
            if (t > fix) {
              w <- 0
              for (j in seq_len(q)) {
                w0 <- d1
                if (t > j) w0 <- dl[t - j, 1L]
                w <- w + th[ibe + j] * w0
              }
              for (j in seq_len(p)) if (t > j) {
                w0 <- th[ial + j]
                if (type == 2L && en[t - j, 1L] < 0) w0 <- w0 + th[iga + j]
                if (type == 3L) {
                  if (en[t - j, 1L] < 0) w0 <- w0 - th[iga + j]
                  if (en[t - j, 1L] >= 0) w0 <- w0 + th[iga + j]
                }
                w <- w + w0 * dz[t - j, 1L]
              }
            }
            dl[t, 1L] <- w
            w0 <- 0
            if (inm > 0L) {
              w0 <- -lam * w
              if (inm == 1L) w0 <- 0.5 * w0 * sqrt(f)
              if (type == 3L) w0 <- w0 * h
              du[t, 1L] <- w0
              if (t > a) {
                for (j in seq_len(a)) w0 <- w0 - th[iar + j] * du[t - j, 1L]
                for (j in seq_len(m)) if (t > j) w0 <- w0 - th[ima + j] * dv[t - j, 1L]
              }
              dv[t, 1L] <- w0
            }
            if (type < 3L) dz[t, 1L] <- 2 * e * w0
            if (type == 3L) dz[t, 1L] <- (w0 - 0.5 * e * w) * sqrt(f)
            # The largest relative change of the last variances; less than one becomes one.
            w <- abs(w)
            if (type < 3L) w <- w * f
            if (mx > 1L) for (j in 2:mx) {
              w0 <- abs(d1)
              if (t >= j) w0 <- abs(dl[t + 1L - j, 1L])
              if (type < 3L && t >= j) w0 <- w0 / hn[t + 1L - j, 1L]
              if (type < 3L && t < j) w0 <- w0 / s0
              if (w0 > w) w <- w0
            }
            if (!(w < 10)) {
              bad <- 1L
              hit <- 1L
              break
            }
            if (w < 1) {
              if (w > 0) w <- 1 / w
              d1 <- d1 * w
              for (j in seq_len(mx)) if (t >= j) {
                l <- t + 1L - j
                dl[l, 1L] <- dl[l, 1L] * w
                dz[l, 1L] <- dz[l, 1L] * w
                du[l, 1L] <- du[l, 1L] * w
                dv[l, 1L] <- dv[l, 1L] * w
              }
            }
          }
          if (type < 3L) {
            hn[t, 1L] <- h
            prod <- prod * h
            if (prod > 1e90 || prod < 1e-90) {
              logs <- logs + log(prod)
              prod <- 1
            }
          }
          if (type == 3L) {
            hn[t, 1L] <- lh
            logs <- logs + lh
            # What the next variances react to: z, and |z| less its expectation.
            f <- sqrt(f)
            rn[t, 1L] <- f
            z <- e * f
            f <- f * f
            w <- abs(z)
            if (c2 > 0) w <- sqrt(z * z + c2) - off
            zn[t, 1L] <- z
            qn[t, 1L] <- w - kap
          }
          w <- 1
          if (st == 0L) sumz <- sumz + z2
          if (st == 1L) {
            w0 <- nu2 + z2
            w <- (nu + 1) / w0
            prodz <- prodz * (w0 * w1)
            sumd <- sumd + z2 * w
            if (prodz > 1e90) {
              logz <- logz + log(prodz)
              prodz <- 1
            }
          }
          if (need > 0L) {
            pe[t, 1L] <- -w * e * f
            w <- 0.5 * (w * z2 - 1)
            if (type < 3L) w <- w * f
            ph[t, 1L] <- w
          }
        }
        sumd <- sumd / (nu + 1)
        if (bad == 0L && need > 0L) {
          # ah and ae: what the likelihood gains when h (or log h) and e of a later period
          # grow, as far as they depend on earlier ones.
          x1 <- 0
          x2 <- 0
          w2 <- 0
          for (j in seq_len(mx)) {
            ah[n + j, 1L] <- 0
            ae[n + j, 1L] <- 0
          }
          for (k in seq_len(n)) {
            t <- n + 1L - k
            i <- o + t
            e <- en[t, 1L]
            h <- hn[t, 1L]
            f <- 0
            if (type < 3L) {
              z2 <- e * e
              for (j in seq_len(p)) {
                w <- ah[t + j, 1L]
                gn[ial + j, 1L] <- gn[ial + j, 1L] + w * z2
                f <- f + w * th[ial + j]
                if (type == 2L && e < 0) {
                  gn[iga + j, 1L] <- gn[iga + j, 1L] + w * z2
                  f <- f + w * th[iga + j]
                }
              }
              f <- 2 * e * f
            }
            w0 <- ph[t, 1L]
            if (type == 3L) {
              z <- zn[t, 1L]
              w1 <- 1
              if (z < 0) w1 <- -1
              if (c2 > 0) w1 <- z / sqrt(z * z + c2)
              for (j in seq_len(p)) {
                w <- ah[t + j, 1L]
                gn[ial + j, 1L] <- gn[ial + j, 1L] + w * z
                gn[iga + j, 1L] <- gn[iga + j, 1L] + w * qn[t, 1L]
                f <- f + w * (th[ial + j] + w1 * th[iga + j])
                w2 <- w2 + w * th[iga + j]
              }
              w0 <- w0 - 0.5 * z * f
              f <- f * rn[t, 1L]
            }
            for (j in seq_len(q)) {
              w <- ah[t + j, 1L]
              gn[ibe + j, 1L] <- gn[ibe + j, 1L] + w * h
              w0 <- w0 + w * th[ibe + j]
            }
            f <- f + pe[t, 1L]
            if (inm == 0L) pe[t, 1L] <- f
            if (inm > 0L) {
              # The residual contains the variance of its own period.
              pe[t, 1L] <- 0
              for (j in seq_len(m)) {
                w <- ae[t + j, 1L]
                gn[ima + j, 1L] <- gn[ima + j, 1L] - w * e
                f <- f - w * th[ima + j]
              }
              ae[t, 1L] <- f
              if (t <= a) ae[t, 1L] <- 0
              for (j in seq_len(a)) {
                w <- ae[t + j, 1L]
                gn[iar + j, 1L] <- gn[iar + j, 1L] - w * un[t, 1L]
                f <- f - w * th[iar + j]
              }
              gn[1L, 1L] <- gn[1L, 1L] - f
              for (j in seq_len(r)) gn[1L + j, 1L] <- gn[1L + j, 1L] - f * X[i, j]
              if (type == 3L) h <- exp(h)
              w <- h
              z <- 1
              if (inm == 1L) {
                w <- sqrt(h)
                z <- 0.5 / w
              }
              if (type == 3L) z <- z * h
              gn[iom - 1L, 1L] <- gn[iom - 1L, 1L] - f * w
              w0 <- w0 - f * lam * z
            }
            if (t <= fix) {
              ah[t, 1L] <- 0
              if (type < 3L) x1 <- x1 + w0
              if (type == 3L) x1 <- x1 + w0 / s0
            }
            if (t > fix) {
              ah[t, 1L] <- w0
              if (type < 3L) {
                w <- w0
                if (v > 0L) w <- w0 * qn[t, 1L] / om
                gn[iom, 1L] <- gn[iom, 1L] + w
                for (j in seq_len(v)) gn[iz + j, 1L] <- gn[iz + j, 1L] + w * om * V[i, j]
                if (t <= mx) {
                  for (j in seq_len(p)) if (t <= j) {
                    gn[ial + j, 1L] <- gn[ial + j, 1L] + w0 * s0
                    x1 <- x1 + w0 * th[ial + j]
                    if (type == 2L) {
                      gn[iga + j, 1L] <- gn[iga + j, 1L] + w0 * s1
                      x2 <- x2 + w0 * th[iga + j]
                    }
                  }
                  for (j in seq_len(q)) if (t <= j) {
                    gn[ibe + j, 1L] <- gn[ibe + j, 1L] + w0 * s0
                    x1 <- x1 + w0 * th[ibe + j]
                  }
                }
              }
              if (type == 3L) {
                gn[iom, 1L] <- gn[iom, 1L] + w0
                for (j in seq_len(v)) gn[iz + j, 1L] <- gn[iz + j, 1L] + w0 * V[i, j]
                if (t <= mx) for (j in seq_len(q)) if (t <= j) {
                  gn[ibe + j, 1L] <- gn[ibe + j, 1L] + w0 * l1
                  x1 <- x1 + w0 * th[ibe + j] / s0
                }
              }
            }
          }
          if (type == 3L && st == 1L) gn[K, 1L] <- gn[K, 1L] - w2 * dkap
          # The parameters of the mean, also through s0 and s1.
          x1 <- 2 * x1 / n
          x2 <- 2 * x2 / n
          for (k in seq_len(n)) {
            t <- n + 1L - k
            i <- o + t
            e <- e0[t, 1L]
            f <- pe[t, 1L] + x1 * e
            if (e < 0) f <- f + x2 * e
            if (iin > iar) {
              for (j in seq_len(m)) {
                w <- ae[t + j, 1L]
                gn[ima + j, 1L] <- gn[ima + j, 1L] - w * e
                f <- f - w * th[ima + j]
              }
              ae[t, 1L] <- f
              if (t <= a) ae[t, 1L] <- 0
              for (j in seq_len(a)) {
                w <- ae[t + j, 1L]
                gn[iar + j, 1L] <- gn[iar + j, 1L] - w * u0[t, 1L]
                f <- f - w * th[iar + j]
              }
            }
            gn[1L, 1L] <- gn[1L, 1L] - f
            for (j in seq_len(r)) gn[1L + j, 1L] <- gn[1L + j, 1L] - f * X[i, j]
          }
        }
      }
      # ---- With the derivatives of every period ----
      if (bad == 0L && full == 1L) for (t in seq_len(n1)) {
        i <- o + t
        cur <- cur + 1L
        if (cur > R) cur <- 1L
        h <- s0
        lh <- 0
        if (t <= fix) {
          if (type == 3L) lh <- log(s0)
          for (k in seq_len(K)) dn[k, 1L] <- 0
          for (k in seq_len(iin)) dn[k, 1L] <- ds0[k, 1L]
          if (type == 3L) for (k in seq_len(iin)) dn[k, 1L] <- ds0[k, 1L] / s0
        }
        if (t > fix && type < 3L) {
          w <- 1
          if (v > 0L) {
            f <- 0
            for (j in seq_len(v)) f <- f + V[i, j] * th[iz + j]
            w <- exp(f)
          }
          h <- om * w
          for (k in seq_len(inu)) dn[k, 1L] <- 0
          dn[iom, 1L] <- w
          for (j in seq_len(v)) dn[iz + j, 1L] <- om * w * V[i, j]
          for (j in seq_len(p)) if (t <= j) {
            w <- th[ial + j]
            h <- h + w * s0
            for (k in seq_len(iin)) dn[k, 1L] <- dn[k, 1L] + w * ds0[k, 1L]
            dn[ial + j, 1L] <- dn[ial + j, 1L] + s0
            if (type == 2L) {
              w <- th[iga + j]
              h <- h + w * s1
              for (k in seq_len(iin)) dn[k, 1L] <- dn[k, 1L] + w * ds1[k, 1L]
              dn[iga + j, 1L] <- dn[iga + j, 1L] + s1
            }
          }
          for (j in seq_len(q)) if (t <= j) {
            w <- th[ibe + j]
            h <- h + w * s0
            for (k in seq_len(iin)) dn[k, 1L] <- dn[k, 1L] + w * ds0[k, 1L]
            dn[ibe + j, 1L] <- dn[ibe + j, 1L] + s0
          }
          for (j in seq_len(p)) if (t > j) {
            c <- cur - j
            if (c < 1L) c <- c + R
            f <- re[c]
            w <- th[ial + j]
            if (type == 2L && f < 0) w <- w + th[iga + j]
            h <- h + w * f * f
            dn[ial + j, 1L] <- dn[ial + j, 1L] + f * f
            if (type == 2L && f < 0) dn[iga + j, 1L] <- dn[iga + j, 1L] + f * f
            f <- 2 * w * f
            for (k in seq_len(ke)) dn[k, 1L] <- dn[k, 1L] + f * dE[k, c]
          }
          for (j in seq_len(q)) if (t > j) {
            c <- cur - j
            if (c < 1L) c <- c + R
            w <- th[ibe + j]
            h <- h + w * rh[c]
            for (k in seq_len(inu)) dn[k, 1L] <- dn[k, 1L] + w * dH[k, c]
            dn[ibe + j, 1L] <- dn[ibe + j, 1L] + rh[c]
          }
        }
        if (t > fix && type == 3L) {
          lh <- om
          for (j in seq_len(v)) lh <- lh + V[i, j] * th[iz + j]
          for (k in seq_len(K)) dn[k, 1L] <- 0
          dn[iom, 1L] <- 1
          for (j in seq_len(v)) dn[iz + j, 1L] <- V[i, j]
          for (j in seq_len(p)) if (t > j) {
            c <- cur - j
            if (c < 1L) c <- c + R
            f <- sqrt(rh[c])
            z <- re[c] / f
            az <- abs(z)
            z2 <- 1
            if (z < 0) z2 <- -1
            lh <- lh + th[ial + j] * z + th[iga + j] * (az - kap)
            w <- th[ial + j] + th[iga + j] * z2
            for (k in seq_len(ke)) dn[k, 1L] <- dn[k, 1L] + w / f * dE[k, c]
            w <- 0.5 * w * z
            for (k in seq_len(K)) dn[k, 1L] <- dn[k, 1L] - w * dH[k, c]
            dn[ial + j, 1L] <- dn[ial + j, 1L] + z
            dn[iga + j, 1L] <- dn[iga + j, 1L] + az - kap
            if (st == 1L) dn[K, 1L] <- dn[K, 1L] - th[iga + j] * dkap
          }
          for (j in seq_len(q)) if (t <= j) {
            w <- th[ibe + j]
            lh <- lh + w * log(s0)
            for (k in seq_len(iin)) dn[k, 1L] <- dn[k, 1L] + w * ds0[k, 1L] / s0
            dn[ibe + j, 1L] <- dn[ibe + j, 1L] + log(s0)
          }
          for (j in seq_len(q)) if (t > j) {
            c <- cur - j
            if (c < 1L) c <- c + R
            w <- th[ibe + j]
            lh <- lh + w * rl[c]
            for (k in seq_len(K)) dn[k, 1L] <- dn[k, 1L] + w * dH[k, c]
            dn[ibe + j, 1L] <- dn[ibe + j, 1L] + rl[c]
          }
          if (!(abs(lh) < 200)) {
            bad <- 1L
            break
          }
          h <- exp(lh)
        }
        if (!(h > 0) || !(h < 1e200)) {
          bad <- 1L
          break
        }
        # The residual and its derivatives.
        e <- e0[t, 1L]
        if (inm == 0L) for (k in seq_len(iin)) dE[k, cur] <- de0[k, t]
        if (inm > 0L) {
          lam <- th[iom - 1L]
          f <- h
          w <- 1
          if (inm == 1L) {
            f <- sqrt(h)
            w <- 0.5 / f
          }
          if (type == 3L) w <- w * h
          e <- u0[t, 1L] - lam * f
          ru[cur] <- e
          w <- -lam * w
          for (k in seq_len(K)) dU[k, cur] <- w * dn[k, 1L]
          dU[1L, cur] <- dU[1L, cur] - 1
          for (j in seq_len(r)) dU[1L + j, cur] <- dU[1L + j, cur] - X[i, j]
          dU[iom - 1L, cur] <- dU[iom - 1L, cur] - f
          for (k in seq_len(K)) dE[k, cur] <- dU[k, cur]
          if (t > a) {
            for (j in seq_len(a)) {
              c <- cur - j
              if (c < 1L) c <- c + R
              w <- th[iar + j]
              e <- e - w * ru[c]
              for (k in seq_len(K)) dE[k, cur] <- dE[k, cur] - w * dU[k, c]
              dE[iar + j, cur] <- dE[iar + j, cur] - ru[c]
            }
            for (j in seq_len(m)) if (t > j) {
              c <- cur - j
              if (c < 1L) c <- c + R
              w <- th[ima + j]
              e <- e - w * re[c]
              for (k in seq_len(K)) dE[k, cur] <- dE[k, cur] - w * dE[k, c]
              dE[ima + j, cur] <- dE[ima + j, cur] - re[c]
            }
          }
        }
        re[cur] <- e
        rh[cur] <- h
        rl[cur] <- lh
        for (k in seq_len(K)) dH[k, cur] <- dn[k, 1L]
        if (t > n) {
          # One step ahead.
          if (mode == 3L) {
            ahh <- h
            ahm <- y[i] - e
          }
          break
        }
        # The density. Logarithms are taken of products.
        z2 <- e * e / h
        w <- 1
        if (type == 3L) {
          logs <- logs + lh
          if (mode == 3L) sums <- sums + sqrt(z2 + 0.04) - sqrt(z2)
        }
        if (type < 3L) {
          prod <- prod * h
          if (prod > 1e90 || prod < 1e-90) {
            logs <- logs + log(prod)
            prod <- 1
          }
        }
        if (st == 0L) sumz <- sumz + z2
        if (st == 1L) {
          w <- (nu + 1) / (nu2 + z2)
          prodz <- prodz * (1 + z2 / nu2)
          sumd <- sumd + z2 / (nu2 + z2)
          if (prodz > 1e90) {
            logz <- logz + log(prodz)
            prodz <- 1
          }
        }
        f <- -w * e / h
        w <- 0.5 * (w * z2 - 1)
        if (type < 3L) w <- w / h
        for (k in seq_len(K)) sc[k, 1L] <- w * dn[k, 1L]
        for (k in seq_len(ke)) sc[k, 1L] <- sc[k, 1L] + f * dE[k, cur]
        for (k in seq_len(K)) gn[k, 1L] <- gn[k, 1L] + sc[k, 1L]
        if (st == 1L) sc[K, 1L] <- sc[K, 1L] + dconst - 0.5 * log(1 + z2 / nu2) + 0.5 * (nu + 1) / nu2 * z2 / (nu2 + z2)
        for (k in seq_len(K)) for (j in seq_len(k)) B[j, k] <- B[j, k] + sc[j, 1L] * sc[k, 1L]
        if (mode == 3L && more == 3L) {
          out[t, 1L] <- e
          out[t, 2L] <- h
          w <- 0.5 * e / sqrt(h)
          if (type < 3L) w <- w / h
          for (k in seq_len(K)) {
            out[t, 2L + k] <- sc[k, 1L]
            out[t, 2L + K + k] <- -w * dn[k, 1L]
          }
          for (k in seq_len(ke)) out[t, 2L + K + k] <- out[t, 2L + K + k] + dE[k, cur] / sqrt(h)
        }
      }
      evals <- evals + 1
      fy <- Inf
      if (bad == 0L) {
        logs <- logs + log(prod)
        if (st == 0L) fy <- -const + 0.5 * (logs + sumz) / n
        if (st == 1L) {
          logz <- logz + log(prodz)
          fy <- -const + (0.5 * logs + 0.5 * (nu + 1) * logz) / n
          gn[K, 1L] <- gn[K, 1L] + n * dconst - 0.5 * logz + 0.5 * (nu + 1) / nu2 * sumd
        }
        if (!(abs(fy) < Inf)) fy <- Inf
      }
      # ---- What the value is for ----
      if (mode == 4L) {
        if (bad == 1L) for (k in seq_len(K)) gn[k, 1L] <- NaN
        if (more == 4L && comp == 0L) for (k in seq_len(K)) g0[k, 1L] <- gn[k, 1L]
        if (more == 4L && comp > 0L) for (k in seq_len(K)) A2[k, comp] <- (g0[k, 1L] - gn[k, 1L]) / del[comp]
        if (more == 2L && sg > 0) {
          for (k in seq_len(K)) G2[k, comp] <- gn[k, 1L]
          sg <- -1
          next
        }
        if (more == 2L) for (k in seq_len(K)) A2[k, comp] <- (gn[k, 1L] - G2[k, comp]) / (2 * del[comp])
        sg <- 1
        comp <- comp + 1L
        if (comp <= K) next
        for (k in seq_len(K)) for (j in seq_len(K)) out[b, oh + (k - 1L) * K + j] <- 0.5 * (A2[j, k] + A2[k, j])
        break
      }
      if (mode != 3L && fy < best) {
        best <- fy
        for (j in seq_len(K)) {
          bx[j] <- pt[j]
          bt[j] <- th[j]
        }
      }
      if (mode == 3L) {
        if (more < 2L || more == 3L) break
        for (k in seq_len(K)) for (j in seq_len(k)) {
          out[b, ob + (k - 1L) * K + j] <- B[j, k]
          out[b, ob + (j - 1L) * K + k] <- B[j, k]
        }
        # Steps of a thousandth of a standard error.
        for (k in seq_len(K)) {
          w <- B[k, k]
          if (!(w > 1e-6)) w <- 1e-6
          del[k] <- 1e-3 / sqrt(w)
          if (del[k] > 1e-2) del[k] <- 1e-2
        }
        off <- sums / n
        mode <- 4L
        comp <- 1L
        sg <- 1
        # The gradient of the smoothed EGARCH is another one.
        if (more == 4L && type == 3L) comp <- 0L
        for (k in seq_len(K)) g0[k, 1L] <- gn[k, 1L]
        next
      }
      done <- 0L
      if (mode == 0L) {
        fc[at] <- fy
        used[at] <- 0L
        at <- at + 1L
        if (at <= cand) next
        done <- 1L
      }
      if (mode == 2L) {
        if (!(fy <= fx + 1e-4 * step * slope)) {
          # Too far: a shorter step.
          w <- 0.1
          if (fy < Inf) w <- -slope * step / (2 * (fy - fx - slope * step))
          if (w > 0.5) w <- 0.5
          if (!(w > 0.1)) w <- 0.1
          step <- step * w
          if (step * step * slope * slope > 1e-32 * (1 + fx * fx)) next
          done <- 1L
        }
      }
      if (done == 0L) {
        # The gradient on the scale of the search.
        for (j in seq_len(K)) {
          w <- 0
          for (k in seq_len(K)) w <- w - gn[k, 1L] * J[k, j]
          go[j] <- gr[j]
          gr[j] <- w / n
          if (is.na(gr[j]) || abs(gr[j]) > 1e100) bad <- 1L
        }
        if (bad == 1L) done <- 1L
      }
      if (done == 0L) for (j in seq_len(K)) tx[j] <- th[j]
      if (done == 1L && mode == 1L) hit <- 2L
      if (done == 0L && mode == 1L) {
        fx <- fy
        if (nrow(metric) > 0L) for (j in seq_len(K)) for (k in seq_len(K)) H[k, j] <- metric[k, j]
      }
      if (done == 0L && mode == 1L && nrow(metric) == 0L) {
        # The first inverse Hessian: from the squared scores, with a small ridge.
        for (k in seq_len(K)) for (j in seq_len(k)) B[k, j] <- B[j, k]
        for (j in seq_len(K)) for (k in seq_len(K)) {
          w <- 0
          for (l in seq_len(K)) w <- w + B[k, l] * J[l, j]
          U[k, j] <- w
        }
        for (j in seq_len(K)) for (k in seq_len(K)) {
          w <- 0
          for (l in seq_len(K)) w <- w + J[l, k] * U[l, j]
          H[k, j] <- w / n
        }
        for (k in seq_len(K)) H[k, k] <- H[k, k] + 0.002
        # Gauss-Jordan elimination; the matrix is positive definite.
        for (l in seq_len(K)) {
          w <- 1 / H[l, l]
          H[l, l] <- 1
          for (j in seq_len(K)) H[l, j] <- H[l, j] * w
          for (k in seq_len(K)) if (k != l) {
            w <- H[k, l]
            H[k, l] <- 0
            for (j in seq_len(K)) H[k, j] <- H[k, j] - w * H[l, j]
          }
        }
      }
      if (done == 0L && mode == 2L) {
        f <- fx - fy
        w <- 0
        for (j in seq_len(K)) {
          sv[j] <- pt[j] - x[j]
          x[j] <- pt[j]
          w <- w + sv[j] * (gr[j] - go[j])
        }
        fx <- fy
        it <- it + 1L
        if (w > 1e-16) {
          z <- 0
          for (i in seq_len(K)) {
            hy[i] <- 0
            for (j in seq_len(K)) hy[i] <- hy[i] + H[i, j] * (gr[j] - go[j])
            z <- z + hy[i] * (gr[i] - go[i])
          }
          for (i in seq_len(K)) for (j in seq_len(K)) H[i, j] <- H[i, j] + (1 + z / w) * sv[i] * sv[j] / w - (hy[i] * sv[j] + sv[i] * hy[j]) / w
        }
        low <- low + 1L
        if (f > tol * (1 + abs(fx))) low <- 0L
        if (low >= 2L || it >= maxit) done <- 1L
        # On the way to an optimum that is known already.
        for (i in seq_len(known)) {
          w <- 0
          for (j in seq_len(K)) if (abs(x[j] - opt[i, j]) > w) w <- abs(x[j] - opt[i, j])
          if (w < 0.01) {
            done <- 1L
            same <- i
          }
        }
      }
      if (done == 0L) {
        # The next direction; a parameter at its edge does not leave it outwards.
        big <- 0
        slope <- 0
        f <- 0
        for (i in seq_len(K)) {
          w <- 0
          for (j in seq_len(K)) w <- w - H[i, j] * gr[j]
          if (x[i] >= hi[i] && w > 0) w <- 0
          if (x[i] <= lo[i] && w < 0) w <- 0
          dir[i] <- w
          slope <- slope + w * gr[i]
          if (abs(w) > f) f <- abs(w)
          if (abs(gr[i]) > big) big <- abs(gr[i])
        }
        if (!(slope < 0)) {
          slope <- 0
          f <- 0
          for (i in seq_len(K)) {
            for (j in seq_len(K)) H[i, j] <- 0
            H[i, i] <- 1
            if (nrow(metric) > 0L) for (j in seq_len(K)) H[i, j] <- metric[i, j]
            w <- 0
            for (j in seq_len(K)) w <- w - H[i, j] * gr[j]
            if (x[i] >= hi[i] && w > 0) w <- 0
            if (x[i] <= lo[i] && w < 0) w <- 0
            dir[i] <- w
            slope <- slope + w * gr[i]
            if (abs(w) > f) f <- abs(w)
          }
        }
        # Steps of at most 2 in any parameter.
        step <- 1
        if (f > 2) step <- 2 / f
        if (big < 1e-10 || !(slope < 0)) done <- 1L
        if (done == 0L) {
          mode <- 2L
          hit <- 0L
          next
        }
      }
      # ---- A search has ended, or all candidates are known: the next start ----
      if (run > 0L) {
        # Has it found a peak, also one that is known already?
        l <- 1L
        if (hit == 2L || hit == 1L && big > 1e-5) l <- 0L
        if (same > 0L) l <- kind[same]
        known <- known + 1L
        kind[known] <- l
        for (j in seq_len(K)) opt[known, j] <- x[j]
        good <- good + l
        if (l == 1L && same == 0L && fx < top) {
          top <- fx
          for (j in seq_len(K)) {
            rx[j] <- x[j]
            rt[j] <- tx[j]
          }
          bit <- it
          bgr <- big
        }
      }
      l <- 0L
      f <- Inf
      if (good < tries && maxit > 0L) for (j in seq_len(cand)) if (used[j] == 0L && fc[j] < f) {
        f <- fc[j]
        l <- j
      }
      if (l == 0L) {
        if (top < Inf) {
          best <- top
          for (j in seq_len(K)) {
            bx[j] <- rx[j]
            bt[j] <- rt[j]
          }
        }
        if (top == Inf && maxit > 0L) bit <- -1L
        if (more == 0L || !(best < Inf)) break
        mode <- 3L
        next
      }
      used[l] <- 1L
      if (l <= nc) for (j in seq_len(K)) x[j] <- start[l, j]
      if (l > nc) for (j in seq_len(K)) x[j] <- own[b, j]
      run <- run + 1L
      it <- 0L
      low <- 0L
      hit <- 0L
      same <- 0L
      mode <- 1L
    }
    if (more == 3L) break
    out[b, 1L] <- best
    out[b, 2L] <- evals
    out[b, 3L] <- bit
    out[b, 4L] <- bgr
    out[b, 5L] <- ahh
    out[b, 6L] <- ahm
    for (j in seq_len(K)) {
      out[b, 6L + j] <- bt[j]
      out[b, 6L + K + j] <- bx[j]
    }
  }
  out
}

# Building native code takes a while, once per computer.
aw_garch_unit <- function() {
  if (is.null(aw_state$garch)) aw_state$garch <- aw_compile(aw_garch_kernel, name = "aw_garch")
  aw_state$garch
}

# ---- The model in R's terms -------------------------------------------------------

# Type, orders of alpha and beta, of ar and ma, lambda, Student's t, values before the
# series: the kernel's spec.
aw_garch_spec <- function(model, order, mean, in.mean, dist, presample = TRUE) {
  whole <- function(v, what, least = 0) {
    if (!is.numeric(v) || length(v) != 2L || anyNA(v) || any(v < 0) || any(v != round(v)) || any(v > 5) || v[1L] < least) {
      stop("`", what, "` must have two whole numbers", if (least) ", the first at least 1", ", none above 5.", call. = FALSE)
    }
    as.integer(v)
  }
  o <- whole(order, "order", 1)
  a <- whole(mean, "mean")
  c(match(model, c("garch", "gjr", "egarch")), o, a, match(in.mean, c("no", "sd", "variance")) - 1L, as.integer(dist == "t"), as.integer(presample))
}

# Positions of the parameters, for r regressors of the mean and v of the variance; and the
# share of falls in the squared shocks.
aw_garch_at <- function(spec, r, v, falls = 0.5) {
  size <- c(mu = 1L, b = r, ar = spec[4L], ma = spec[5L], lambda = as.integer(spec[6L] > 0L), omega = 1L, zeta = v, alpha = spec[2L],
            gamma = if (spec[1L] > 1L) spec[2L] else 0L, beta = spec[3L], nu = spec[7L])
  end <- cumsum(size)
  at <- lapply(seq_along(size), function(i) end[[i]] - size[[i]] + seq_len(size[[i]]))
  names(at) <- names(size)
  c(at, falls = falls)
}

# The share of falls in the squares of the standardised shocks, one half when they are
# symmetric: from residuals of the mean (one series for each column), without their ARMA
# terms, standardised by a moving average of the squares. Shocks of more than five standard
# deviations count as five.
aw_garch_falls <- function(E, ar = numeric(), ma = numeric()) {
  E <- as.matrix(E)
  n <- nrow(E)
  e <- E
  for (j in seq_along(ar)) e[(j + 1L):n, ] <- e[(j + 1L):n, , drop = FALSE] - ar[j] * E[seq_len(n - j), , drop = FALSE]
  if (length(ma)) e <- matrix(stats::filter(e, -ma, "recursive"), n)
  s <- colMeans(e^2)
  w <- matrix(stats::filter(0.06 * e^2, 0.94, "recursive", init = matrix(s, 1L)), n) + rep(0.01 * s, each = n)
  z2 <- pmin(e[-1L, , drop = FALSE]^2 / w[-n, , drop = FALSE], 25)
  pmin(pmax((1 + colSums(z2 * (e[-1L, , drop = FALSE] < 0))) / (2 + colSums(z2)), 0.1), 0.9)
}

aw_garch_names <- function(at, x, v) {
  many <- function(what, i) if (length(i)) paste0(what, seq_along(i))
  c("mu", x, many("ar", at$ar), many("ma", at$ma), if (length(at$lambda)) "archm", "omega", if (length(v)) paste0("variance:", v),
    many("alpha", at$alpha), many("gamma", at$gamma), many("beta", at$beta), if (length(at$nu)) "shape")
}

# The series with mean 0 and variance 1, the regressors likewise (those of the
# variance only scaled), and one more row for the forecast.
aw_garch_data <- function(y, X, V) {
  s <- stats::sd(y)
  if (!(s > 1e-12 * max(abs(y)))) stop("The series does not vary.", call. = FALSE)
  cx <- colMeans(X)
  sx <- apply(X, 2L, stats::sd)
  sv <- apply(abs(V), 2L, max)
  flat <- c(colnames(X)[!(sx > 0)], colnames(V)[apply(V, 2L, function(v) all(v == v[1L]))])
  if (length(flat)) stop("Regressors without variation: ", paste(flat, collapse = ", "), ".", call. = FALSE)
  q <- qr(cbind(1, X))
  if (q$rank < ncol(X) + 1L || qr(cbind(1, V))$rank < ncol(V) + 1L) stop("The regressors are linearly dependent.", call. = FALSE)
  list(y = c((y - mean(y)) / s, 0), X = unname(rbind(sweep(sweep(X, 2L, cx), 2L, sx, "/"), numeric(ncol(X)))), V = unname(rbind(sweep(V, 2L, sv, "/"), numeric(ncol(V)))),
       n = length(y), center = mean(y), scale = s, cx = cx, sx = sx, sv = sv, falls = 0.5)
}

# theta = c0 + J t for the parameters t of the standardised series.
aw_garch_back <- function(d, spec, at) {
  K <- max(unlist(at))
  J <- diag(K)
  c0 <- numeric(K)
  s <- d$scale
  c0[1L] <- d$center
  J[1L, 1L] <- s
  for (i in seq_along(at$b)) {
    J[at$b[i], at$b[i]] <- s / d$sx[i]
    J[1L, at$b[i]] <- -s * d$cx[i] / d$sx[i]
  }
  if (spec[6L] == 2L) J[at$lambda, at$lambda] <- 1 / s
  if (spec[1L] < 3L) J[at$omega, at$omega] <- s^2
  if (spec[1L] == 3L) {
    c0[at$omega] <- 2 * log(s)
    J[at$omega, at$beta] <- -2 * log(s)
  }
  for (i in seq_along(at$zeta)) J[at$zeta[i], at$zeta[i]] <- 1 / d$sv[i]
  list(J = J, c0 = c0)
}

# The parameters of the standardised series on the scale of the search.
aw_garch_free <- function(t, spec, at) {
  inv <- function(cf) if (length(cf)) atanh(as.numeric(stats::ARMAacf(cf, lag.max = length(cf), pacf = TRUE)))
  out <- t
  out[at$ar] <- inv(t[at$ar])
  out[at$ma] <- inv(-t[at$ma])
  if (spec[1L] < 3L) {
    part <- if (spec[1L] == 1L) t[c(at$alpha, at$beta)] else c(t[at$alpha] * (1 - at$falls), (t[at$alpha] + t[at$gamma]) * at$falls, t[at$beta])
    rest <- 1 - sum(part)
    out[c(at$alpha, at$gamma, at$beta)] <- pmin(pmax(log(pmax(part, 0) / rest), -15), 15)
    out[at$omega] <- log(t[at$omega] / rest)
  } else {
    out[at$beta] <- inv(t[at$beta])
    out[at$omega] <- t[at$omega] / (1 - sum(t[at$beta]))
    out[at$gamma[1L]] <- sum(t[at$gamma])
  }
  if (spec[7L]) out[at$nu] <- log(t[at$nu] - 2)
  out
}

# The way back.
aw_garch_theta <- function(x, spec, at) {
  poly <- function(i) if (length(i)) aw_arima_coef(x[i], c(length(i), 0L, 0L, 0L, 1L))[1L, ] else numeric()
  out <- x
  out[at$ar] <- poly(at$ar)
  out[at$ma] <- -poly(at$ma)
  if (spec[1L] < 3L) {
    i <- c(at$alpha, at$gamma, at$beta)
    part <- exp(x[i])
    rest <- 1 / (1 + sum(part))
    out[i] <- part * rest
    if (spec[1L] == 2L) {
      out[at$alpha] <- out[at$alpha] / (1 - at$falls)
      out[at$gamma] <- out[at$gamma] / at$falls - out[at$alpha]
    }
    out[at$omega] <- exp(x[at$omega]) * rest
  } else {
    out[at$beta] <- poly(at$beta)
    out[at$omega] <- x[at$omega] * (1 - sum(out[at$beta]))
    out[at$gamma[1L]] <- 2 * x[at$gamma[1L]] - sum(x[at$gamma])
  }
  if (spec[7L]) out[at$nu] <- 2 + exp(x[at$nu])
  out
}

# A point on the scale of the search that is close to the parameters t of the standardised
# series, but at no edge: a search that starts at an edge could not leave it.
aw_garch_inside <- function(t, spec, at) {
  if (spec[1L] < 3L) {
    i <- c(at$alpha, at$gamma, at$beta)
    f <- if (spec[1L] == 2L) at$falls else 0
    part <- c(t[at$alpha] * (1 - f), if (f > 0) (t[at$alpha] + t[at$gamma]) * f, t[at$beta])
    part <- pmax(part, 0.005)
    most <- 0.995
    if (sum(part) > most) {
      part <- part * most / sum(part)
      t[at$omega] <- max(t[at$omega], 1 - most)
    }
    t[i] <- part
    t[at$alpha] <- t[at$alpha] / (1 - f)
    if (f > 0) t[at$gamma] <- t[at$gamma] / f - t[at$alpha]
  }
  if (spec[7L]) t[at$nu] <- min(t[at$nu], 100)
  x <- suppressWarnings(aw_garch_free(t, spec, at))
  i <- c(at$ar, at$ma, if (spec[1L] == 3L) at$beta)
  if (length(i)) x[i] <- pmin(pmax(ifelse(is.na(x[i]), 0, x[i]), -3), 3)
  if (spec[1L] == 3L) x[at$omega] <- min(max(x[at$omega], -5), 5)
  x
}

# Candidates for the search on standardised data. `mean` holds the parameters of the
# mean on the scale of the search, one row for each start.
aw_garch_start <- function(spec, mean, v, level = 0, falls = 0.5) {
  type <- spec[1L]
  p <- spec[2L]
  q <- spec[3L]
  if (type < 3L) {
    # The persistence, the share of alpha in it and, for GJR, that of negative shocks, at
    # first without asymmetry.
    g <- expand.grid(P = c(0.6, 0.9, 0.97, 0.995), share = c(0.05, 0.15, 0.35), down = if (type == 2L) c(falls, 0.95) else 1)
    if (q == 0L) g <- unique(transform(g, share = 1, P = pmin(g$P, 0.9)))
    part <- function(s, k) matrix(rep(log(pmax(s, 1e-6) / (1 - g$P) / max(k, 1L)), k), nrow(g), k)
    grid <- cbind(level, matrix(0, nrow(g), v), if (type == 2L) part(g$P * g$share * (1 - g$down), p), part(g$P * g$share * g$down, p), part(g$P * (1 - g$share), q))
  } else {
    g <- expand.grid(beta = if (q) c(0.7, 0.93, 0.985) else 0, gamma = c(0.1, 0.25), alpha = c(0, -0.08))
    grid <- cbind(level - 0.2, matrix(0, nrow(g), v), matrix(g$alpha / p, nrow(g), p), g$gamma, matrix(rep(g$gamma / p, p - 1L), nrow(g)),
                  if (q) cbind(atanh(g$beta), matrix(0, nrow(g), q - 1L)))
  }
  if (spec[7L]) grid <- rbind(cbind(grid, log(3)), cbind(grid, log(10)))
  k <- rep(seq_len(nrow(mean)), each = nrow(grid))
  unname(cbind(mean[k, , drop = FALSE], grid[rep(seq_len(nrow(grid)), nrow(mean)), , drop = FALSE]))
}

# Starts for the mean, least squares without and with ARMA terms, and what follows from
# them: the level of the variance, the ARMA coefficients and, for GJR, the share of falls.
aw_garch_mean <- function(d, spec) {
  n <- d$n
  X <- cbind(1, d$X[seq_len(n), , drop = FALSE])
  f <- stats::lm.fit(X, d$y[seq_len(n)])
  k <- sum(spec[4:5])
  lam <- if (spec[6L]) 0
  out <- matrix(c(f$coefficients, numeric(k), lam), 1L)
  ar <- ma <- numeric()
  if (k) {
    ord <- c(spec[4L], spec[5L], 0L, 0L, 1L)
    dat <- aw_arima_data(f$residuals, matrix(1, n, 1L, dimnames = list(NULL, "mean")), aw_arima_order(c(spec[4L], 0, spec[5L]), c(0, 0, 0), 1))
    b <- aw_arima_climb(dat, ord, points = 25L, searches = 2L)$best
    b <- pmin(pmax(b[1L, 5L + seq_len(k)], -3), 3)
    out <- rbind(out, c(f$coefficients, b, lam))
    poly <- function(x) if (length(x)) aw_arima_coef(x, c(length(x), 0L, 0L, 0L, 1L))[1L, ] else numeric()
    ar <- poly(b[seq_len(spec[4L])])
    ma <- -poly(b[spec[4L] + seq_len(spec[5L])])
  }
  list(start = out, level = log(max(mean(f$residuals^2), 1e-8)), ar = ar, ma = ma, falls = if (spec[1L] == 2L) aw_garch_falls(f$residuals, ar, ma) else 0.5)
}

# ---- The search and the covariance matrix -------------------------------------------

aw_garch_run <- function(d, spec, start, own = NULL, from = 1L, len = d$n, searches = 4L, steps = 500L, more = 0L, tol = 1e-12, metric = NULL) {
  if (is.null(own)) own <- matrix(0, 0L, ncol(start))
  if (is.null(metric)) metric <- matrix(0, 0L, ncol(start))
  aw_garch_unit()(d$y, d$X, d$V, as.integer(from), as.integer(len), as.integer(spec), unname(start), unname(own), unname(metric), as.integer(searches), as.integer(steps), tol,
                  rep_len(d$falls, length(from)), as.integer(more))
}

aw_garch_fit <- function(d, spec, own = NULL, searches = 4L, more = 2L) {
  start <- aw_garch_start(spec, d$mean$start, ncol(d$V), d$mean$level, d$falls)
  if (!is.null(own)) start <- rbind(own, start)
  r <- aw_garch_run(d, spec, start, searches = searches, more = more)
  if (!is.finite(r[1L])) stop("The likelihood could not be calculated for any starting value.", call. = FALSE)
  K <- ncol(start)
  t <- r[1L, 6L + seq_len(K)]
  out <- list(t = t, free = r[1L, 6L + K + seq_len(K)], loglik = -d$n * (r[1L] + log(d$scale)), evals = r[2L], steps = r[3L], gradient = r[4L], ahead = c(h = r[5L], mean = r[6L]))
  if (more == 2L) {
    out$H <- matrix(r[1L, 6L + 2L * K + seq_len(K^2)], K)
    out$B <- matrix(r[1L, 6L + 2L * K + K^2 + seq_len(K^2)], K)
  }
  out
}

# Residuals, variances, scores and derivatives of the standardised residuals for the
# solution x on the scale of the search, one row per period.
aw_garch_series <- function(d, spec, x) aw_garch_run(d, spec, matrix(x, 1L), searches = 0L, steps = 0L, more = 3L)

# Rows of the matrix C with C t = constant for each edge of the parameter space at
# which the estimates lie: a coefficient of zero, a persistence of one, a normal
# distribution. An estimate within a hundredth of a standard error counts as there. When
# the variance does not react to shocks, it is constant, whatever the betas are.
aw_garch_edges <- function(t, B, spec, at) {
  K <- length(t)
  near <- 0.01 / sqrt(pmax(diag(B), 1e-6))
  C <- matrix(0, 0L, K)
  what <- character()
  add <- function(row, name) {
    C <<- rbind(C, row)
    what <<- c(what, name)
  }
  unit <- function(i, v = 1) replace(numeric(K), i, v)
  if (spec[1L] < 3L) {
    for (i in seq_along(at$alpha)) {
      if (t[at$alpha[i]] < near[at$alpha[i]]) add(unit(at$alpha[i]), "alpha")
      if (length(at$gamma) && t[at$alpha[i]] + t[at$gamma[i]] < near[at$gamma[i]]) add(unit(c(at$alpha[i], at$gamma[i])), "gamma")
    }
    for (i in at$beta) if (t[i] < near[i]) add(unit(i), "beta")
    if (all(c(t[at$alpha] < near[at$alpha], t[at$alpha][seq_along(at$gamma)] + t[at$gamma] < near[at$gamma]))) {
      for (i in at$beta) add(unit(i), "constant")
      what <- c(what, "constant")
    }
    w <- unit(c(at$alpha, at$beta))
    w[at$gamma] <- at$falls
    if (1 - sum(w * t) < 1e-5) add(w, "persistence")
  } else {
    if (sum(t[at$gamma]) < near[at$gamma[1L]]) add(unit(at$gamma), "gamma")
    if (length(at$beta) && sum(t[at$beta]) > 1 - 1e-6) add(unit(at$beta), "persistence")
  }
  if (spec[7L] && t[at$nu] > 400) add(unit(at$nu), "normal")
  list(C = C, what = what)
}

# Covariance matrices of the estimates: from the second derivatives, from the squared
# scores, and the robust one, which stays right when the distribution is another one
# (White, 1982; Bollerslev and Wooldridge, 1992).
aw_garch_vcov <- function(H, B, C) {
  Z <- if (nrow(C)) {
    q <- qr(t(C))
    qr.Q(q, complete = TRUE)[, -seq_len(q$rank), drop = FALSE]
  } else diag(nrow(H))
  inv <- function(M) {
    M <- crossprod(Z, M %*% Z)
    s <- sqrt(pmax(diag(M), 1e-300))
    U <- tryCatch(chol(M / outer(s, s)), error = function(e) NULL)
    if (is.null(U) || min(diag(U)) < 1e-6) return(NULL)
    Z %*% (chol2inv(U) / outer(s, s)) %*% t(Z)
  }
  h <- inv(H)
  list(hessian = h, opg = inv(B), robust = if (!is.null(h)) h %*% B %*% h)
}

# The same for the solution at the given edges. Close to the normal distribution the
# likelihood may be flat in the degrees of freedom; then they are taken as known. Where
# it is not concave, as it happens next to an edge when the data say little, all are those
# from the squared scores.
aw_garch_spread <- function(H, B, edge, spec) {
  v <- aw_garch_vcov(H, B, edge$C)
  if (is.null(v$hessian) && spec[7L] && !"normal" %in% edge$what) {
    more <- list(C = rbind(edge$C, replace(numeric(nrow(H)), nrow(H), 1)), what = c(edge$what, "normal"))
    now <- aw_garch_vcov(H, B, more$C)
    if (!is.null(now$hessian)) return(list(vcov = now, edge = more))
  }
  if (is.null(v$hessian) && !is.null(v$opg)) {
    v <- list(hessian = v$opg, opg = v$opg, robust = v$opg)
    edge$what <- c(edge$what, "scores")
  }
  list(vcov = v, edge = edge)
}

# ---- Tests of the residuals -------------------------------------------------------

# Does volatility cluster at all? The sum of the squared autocorrelations of the
# squares (McLeod and Li, 1983) against the same series in random order, which is an
# exact test whatever the distribution is.
aw_garch_clusters <- function(e, lags = 10L, B = 499L) {
  n <- length(e)
  lags <- min(lags, n %/% 4L)
  w <- e^2 - mean(e^2)
  k <- seq_len(lags)
  stat <- function(W) {
    out <- 0
    for (j in k) out <- out + colSums(W[-seq_len(j), , drop = FALSE] * W[seq_len(n - j), , drop = FALSE])^2 / (n - j)
    out
  }
  s <- stat(matrix(w))
  size <- max(1L, 100000L %/% n)
  parts <- c(rep(size, B %/% size), if (B %% size) B %% size)
  draws <- unlist(lapply(parts, function(b) stat(vapply(seq_len(b), function(i) w[sample.int(n)], w))))
  (1 + sum(draws >= s * (1 - 1e-10))) / (B + 1)
}

# Is something left in the standardised residuals: autocorrelation (of z), clusters of
# volatility (of z^2)? The first autocorrelations against the covariance matrix that they
# have when the z are independent, in which the estimated parameters count (Li and Mak,
# 1994, here for any distribution). Combinations of them that the estimates make almost
# zero (after ARMA terms the first ones) say nothing and are left out; so there are more
# lags with more terms. `r` has the series of the kernel, `v` the covariance matrices of
# the estimates, `lags` the numbers of autocorrelations of z and of z^2.
aw_garch_left <- function(r, v, nu, lags = c(5L, 5L)) {
  if (is.null(v$robust)) return(c(NA_real_, NA_real_))
  n <- nrow(r)
  K <- (ncol(r) - 2L) %/% 2L
  z <- r[, 1L] / sqrt(r[, 2L])
  # The likelihood reacts to a shift of the mean by phi and to one of log h by psi. So
  # the derivatives of both follow from those of the likelihood and of z.
  phi <- if (length(nu)) (nu + 1) * z / (nu - 2 + z^2) else z
  psi <- (z * phi - 1) / 2
  dz <- r[, 2L + K + seq_len(K), drop = FALSE]
  dh <- -2 * (r[, 2L + seq_len(K), drop = FALSE] + phi * dz)
  dm <- -dz - z * dh / 2
  if (length(nu)) dh[, K] <- 0
  if (length(nu)) dm[, K] <- 0
  vapply(1:2, function(i) {
    w <- z^i - mean(z^i)
    m <- numeric(lags[i])
    slope <- both <- matrix(0, K, lags[i])
    for (k in seq_len(lags[i])) {
      now <- (k + 1L):n
      m[k] <- sum(w[now] * w[now - k]) / n
      a <- crossprod(dm[now, , drop = FALSE], w[now - k]) / n
      b <- crossprod(dh[now, , drop = FALSE], w[now - k]) / n
      slope[, k] <- if (i == 1L) -a else -b
      both[, k] <- mean(phi * w) * a + mean(psi * w) * b
    }
    x <- crossprod(slope, v$hessian %*% both)
    V <- diag(lags[i]) + n * (crossprod(slope, v$robust %*% slope) + x + t(x)) / mean(w^2)^2
    e <- eigen(V, symmetric = TRUE)
    use <- e$values > 0.1
    if (!any(use)) return(NA_real_)
    q <- n * sum(crossprod(e$vectors[, use, drop = FALSE], m / mean(w^2))^2 / e$values[use])
    stats::pchisq(q, sum(use), lower.tail = FALSE)
  }, 0)
}

# ---- Simulated series -----------------------------------------------------------------

# Series of the model from standardised innovations, one series for each column of Z.
# They start as the estimation does: h and e^2 are s0 before the series, and there are
# no ARMA terms yet.
aw_garch_paths <- function(theta, Z, X, V, spec, at, s0) {
  n <- nrow(Z)
  B <- ncol(Z)
  type <- spec[1L]
  mx <- max(spec[2:5])
  al <- theta[at$alpha]
  ga <- if (type > 1L) theta[at$gamma] else numeric(length(al))
  be <- theta[at$beta]
  ar <- theta[at$ar]
  ma <- theta[at$ma]
  lam <- if (length(at$lambda)) theta[at$lambda] else 0
  nu <- if (length(at$nu)) theta[at$nu] else Inf
  kap <- if (is.finite(nu)) 2 * sqrt(nu - 2) * exp(lgamma((nu + 1) / 2) - lgamma(nu / 2)) / ((nu - 1) * sqrt(pi)) else sqrt(2 / pi)
  m <- as.numeric(theta[1L] + X %*% theta[at$b])
  g <- as.numeric(V %*% theta[at$zeta]) + if (type == 3L) theta[at$omega] else 0
  if (type < 3L) g <- theta[at$omega] * exp(g)
  # What the recursions need of the last mx periods, the newest first: the news for alpha
  # and gamma, u and e; and the (logarithms of the) variances.
  H <- matrix(if (type < 3L) s0 else log(s0), max(length(be), 1L), B)
  P <- array(0, c(mx, B, 4L))
  P[, , 1L] <- if (type < 3L) s0 else 0
  P[, , 2L] <- if (type < 3L) s0 * at$falls else 0
  Y <- matrix(0, n, B)
  p <- seq_along(al)
  q <- seq_along(be)
  for (t in seq_len(n)) {
    h <- rep(g[t], B)
    for (j in p) h <- h + al[j] * P[j, , 1L] + ga[j] * P[j, , 2L]
    for (j in q) h <- h + be[j] * H[j, ]
    v <- if (type < 3L) h else exp(h)
    e <- sqrt(v) * Z[t, ]
    u <- e
    for (j in seq_along(ar)) u <- u + ar[j] * P[j, , 3L]
    for (j in seq_along(ma)) u <- u + ma[j] * P[j, , 4L]
    Y[t, ] <- m[t] + u + if (lam != 0) lam * v^(spec[6L] / 2) else 0
    if (mx > 1L) P[2:mx, , ] <- P[1:(mx - 1L), , ]
    if (type < 3L) {
      P[1L, , 1L] <- e^2
      P[1L, , 2L] <- e^2 * (e < 0)
    } else {
      P[1L, , 1L] <- Z[t, ]
      P[1L, , 2L] <- abs(Z[t, ]) - kap
    }
    P[1L, , 3L] <- u
    P[1L, , 4L] <- e
    if (length(be) > 1L) H[2:length(be), ] <- H[1:(length(be) - 1L), ]
    H[1L, ] <- h
  }
  Y
}

# ---- The distribution of the t statistics --------------------------------------------

# The inverse second derivatives of the mean log-likelihood on the scale of the search,
# or something like it where an estimate lies at its edge: from the squared scores.
aw_garch_metric <- function(m) {
  K <- length(m$t)
  x <- aw_garch_inside(m$t, m$spec, m$at)
  J <- vapply(seq_len(K), function(j) {
    h <- replace(numeric(K), j, 1e-5)
    (aw_garch_theta(x + h, m$spec, m$at) - aw_garch_theta(x - h, m$spec, m$at)) / 2e-5
  }, numeric(K))
  inv <- function(M, ridge = 0) {
    s <- sqrt(pmax(diag(M), 1e-300))
    U <- tryCatch(chol(M / outer(s, s) + diag(ridge, K)), error = function(e) NULL)
    if (!is.null(U)) chol2inv(U) / outer(s, s)
  }
  M <- if (!nrow(m$C)) inv(t(J) %*% m$H %*% J / m$data$n)
  if (is.null(M)) inv(t(J) %*% m$B %*% J / m$data$n + diag(0.002, K), 1e-8) else M
}

# The model without effect k (its column in aw_garch_focus()): the estimates when it is
# zero. On the scale of the search this is a linear restriction A x = c.
aw_garch_without <- function(m, k, metric) {
  at <- m$at
  spec <- m$spec
  K <- length(m$t)
  what <- c(if (spec[1L] > 1L) "asymmetry", if (spec[6L]) "risk", rep("variance", length(at$zeta)), rep("mean", length(at$b)))
  i <- switch(what[k], asymmetry = if (spec[1L] == 2L) at$gamma else at$alpha, risk = at$lambda, variance = at$zeta[k - sum(what[seq_len(k)] != "variance")],
              mean = at$b[k - sum(what[seq_len(k)] != "mean")])
  A <- diag(K)[i, , drop = FALSE]
  gjr <- what[k] == "asymmetry" && spec[1L] == 2L
  if (gjr) A[cbind(seq_along(i), at$alpha)] <- -1
  c <- if (gjr) log(at$falls / (1 - at$falls)) else 0
  # Close by: the other parameters take over what the effect did on average.
  t <- m$t
  if (gjr) t[at$alpha] <- t[at$alpha] + t[at$gamma] * at$falls
  if (what[k] == "variance") t[at$omega] <- if (spec[1L] == 3L) t[at$omega] + t[i] * mean(m$data$V[seq_len(m$n), i - at$zeta[1L] + 1L]) else t[at$omega] * exp(t[i] * mean(m$data$V[seq_len(m$n), i - at$zeta[1L] + 1L]))
  t[i] <- 0
  s <- m$data$mean
  start <- aw_garch_start(spec, s$start, ncol(m$data$V), s$level, at$falls)
  start <- rbind(aw_garch_free(t, spec, at), start[rowSums(abs(start %*% t(A) - c)) < 1e-9, , drop = FALSE])
  M <- metric - metric %*% t(A) %*% solve(A %*% metric %*% t(A), A %*% metric)
  r <- aw_garch_run(m$data, spec, start, searches = 2L, metric = (M + t(M)) / 2)
  list(t = r[1L, 6L + seq_len(K)], free = r[1L, 6L + K + seq_len(K)], loglik = -m$n * (r[1L] + log(m$data$scale)))
}

# `B` series from the model with the parameters `from`, with its own standardised
# residuals drawn with replacement; on each the whole model is estimated in the same way.
# How many standard errors do the estimates lie away from the parameters that made the
# series? One row for each series; one column for each parameter, each effect and the
# persistence. An estimate at an edge, where its own standard error is zero, is measured
# by that of the original; when the original lies at an edge, the results are the
# differences themselves. The first 200 periods of a series only bring its variance to a
# random level.
aw_garch_boot <- function(m, type, B, metric, from = m, burn = 200L) {
  d <- m$data
  n <- d$n
  spec <- m$spec
  K <- length(m$coef)
  names <- names(m$coef)
  r <- aw_garch_series(d, spec, from$free)
  z <- r[, 1L] / sqrt(r[, 2L])
  z <- (z - mean(z)) / stats::sd(z)
  true <- aw_garch_focus(from$t, spec, m$at, names)$value
  own <- aw_garch_size(m, type)
  se <- own$se
  start <- matrix(aw_garch_inside(from$t, spec, m$at), 1L)
  rows <- c(rep(1L, burn), seq_len(n))
  s0 <- mean(r[, 1L]^2)
  size <- max(1L, 200000L %/% n)
  parts <- c(rep(size, B %/% size), if (B %% size) B %% size)
  q <- qr(cbind(1, d$X[seq_len(n), , drop = FALSE]))
  draws <- lapply(parts, function(b) {
    Z <- matrix(z[sample.int(n, length(rows) * b, TRUE)], length(rows))
    Y <- aw_garch_paths(from$t, Z, d$X[rows, , drop = FALSE], d$V[rows, , drop = FALSE], spec, m$at, s0)[-seq_len(burn), , drop = FALSE]
    again <- rep(seq_len(n + 1L), b)
    falls <- if (spec[1L] == 2L) aw_garch_falls(qr.resid(q, Y), from$t[m$at$ar], from$t[m$at$ma]) else rep(0.5, b)
    w <- aw_garch_run(list(y = as.numeric(rbind(Y, 0)), X = d$X[again, , drop = FALSE], V = d$V[again, , drop = FALSE], n = n, falls = falls), spec, start,
                      from = 1L + (n + 1L) * (seq_len(b) - 1L), len = rep(n, b), searches = 1L, steps = 200L, more = 4L, tol = 1e-9, metric = metric)
    vapply(seq_len(b), function(i) {
      t <- w[i, 6L + seq_len(K)]
      at <- replace(m$at, "falls", falls[i])
      H <- matrix(w[i, 6L + 2L * K + seq_len(K^2)], K)
      S <- matrix(w[i, 6L + 2L * K + K^2 + seq_len(K^2)], K)
      r <- if (is.finite(w[i, 1L]) && w[i, 3L] >= 0 && all(is.finite(H))) aw_garch_spread(H, S, aw_garch_edges(t, S, spec, at), spec)
      v <- r$vcov[[type]]
      if (is.null(v)) return(rep(NA_real_, length(true)))
      f <- aw_garch_focus(t, spec, at, names)
      now <- aw_garch_se(f$G, v)
      # Without a reaction to shocks nothing persists.
      if ("constant" %in% r$edge$what) f$value[["persistence"]] <- 0
      (f$value - true) / ifelse(own$edge, 1, ifelse(aw_garch_fixed(now, f$G), se, now))
    }, true)
  })
  matrix(unlist(draws), ncol = length(true), byrow = TRUE)
}

# Which combinations of the parameters (the columns of G) are fixed at an edge? Their
# standard errors are zero, up to rounding.
aw_garch_fixed <- function(se, G) !(se > 1e-7 * sqrt(colSums(G^2)))

# The standard errors for the standardised series, and what is fixed.
aw_garch_size <- function(m, type) {
  G <- aw_garch_focus(m$t, m$spec, m$at, names(m$coef))$G
  v <- m$spread[[type]]
  if (is.null(v)) return(list(se = rep(NA_real_, ncol(G)), edge = logical(ncol(G))))
  se <- aw_garch_se(G, v)
  list(se = se, edge = aw_garch_fixed(se, G))
}

# Estimates, effects and persistence with limits and p-values from `B` such series; with
# B = 0 from the normal distribution. The p-value of an effect comes from series of the
# model without it, the other p-values and the limits from series of the model itself.
# So that the limits of an effect exclude zero exactly when its p-value is small enough,
# their critical value moves from one to the other on the way from the estimate to zero.
aw_garch_test <- function(m, type, level, B, limits = TRUE) {
  f <- aw_garch_focus(m$coef, m$spec, m$at, names(m$coef))
  se <- aw_garch_se(f$G, m$vcov[[type]])
  # Those at an edge have no standard error, only limits. They are numbers without a unit.
  edge <- aw_garch_size(m, type)$edge
  e <- aw_garch_table(f$value, replace(se, edge, NA), level)
  K <- length(m$coef)
  E <- nrow(e) - K - 1L
  if (B > 0L && !anyNA(se)) {
    clean <- function(d) abs(d[!is.na(d)])
    metric <- aw_garch_metric(m)
    e[-(K + seq_len(E)), if (limits) c("lower", "upper", "p.value") else "p.value"] <- NA_real_
    crit <- rep(NA_real_, nrow(e))
    if (limits) {
      own <- aw_garch_boot(m, type, B, metric)
      size <- ifelse(edge, 1, se)
      for (i in seq_len(nrow(e))) {
        d <- clean(own[, i])
        if (length(d) < B / 2) next
        crit[i] <- aw_its_limit(d, level)
        if (!edge[i]) e$p.value[i] <- aw_its_p(d, abs(e$estimate[i] / se[i]))
      }
      e$lower <- e$estimate - crit * size
      e$upper <- e$estimate + crit * size
    }
    for (k in seq_len(E)) {
      i <- K + k
      # An asymmetry at the edge is one of zero.
      e$p.value[i] <- if (edge[i] && !is.na(e$estimate[i])) 1 else NA_real_
      if (edge[i]) next
      d <- clean(aw_garch_boot(m, type, B, metric, aw_garch_without(m, k, metric))[, i])
      if (length(d) < B / 2) next
      t <- abs(e$estimate[i] / e$se[i])
      e$p.value[i] <- aw_its_p(d, t)
      zero <- aw_its_limit(d, level)
      near <- if (t > zero) crit[i] * t / (t - zero + crit[i]) else zero
      if (e$estimate[i] > 0) e$lower[i] <- e$estimate[i] - near * e$se[i] else e$upper[i] <- e$estimate[i] + near * e$se[i]
    }
    # A coefficient that is an effect has the same p-value and limits.
    for (k in seq_len(E)) {
      j <- which(f$G[, K + k] != 0)
      if (length(j) == 1L) e[j, c("lower", "upper", "p.value")] <- if (f$G[j, K + k] > 0) e[K + k, c("lower", "upper", "p.value")] else list(-e$upper[K + k], -e$lower[K + k], e$p.value[K + k])
      if (length(j) > 1L && any(j %in% m$at$zeta)) e$p.value[j[j %in% m$at$zeta]] <- e$p.value[K + k]
    }
  }
  # A persistence of zero is not the question.
  e["persistence", "p.value"] <- NA_real_
  effects <- e[K + seq_len(E), ]
  row.names(effects) <- sub("^effect:", "", row.names(effects))
  list(estimates = e[seq_len(K), ], effects = effects, persistence = e[nrow(e), ])
}

# ---- One model --------------------------------------------------------------------

# A model of a series on its own scale: estimates, covariance matrices, persistence.
aw_garch_model <- function(y, X, V, spec, own = NULL, searches = 4L) {
  d <- aw_garch_data(y, X, V)
  d$mean <- aw_garch_mean(d, spec)
  d$falls <- d$mean$falls
  at <- aw_garch_at(spec, ncol(X), ncol(V), d$falls)
  names <- aw_garch_names(at, colnames(X), colnames(V))
  if (d$n < length(names) + 20L) stop("The model has ", length(names), " parameters for ", d$n, " values.", call. = FALSE)
  r <- aw_garch_fit(d, spec, own, searches)
  edge <- aw_garch_edges(r$t, r$B, spec, at)
  # Without a peak there are no standard errors.
  if (r$steps < 0) {
    edge$what <- c(edge$what, "no peak")
    r$H[] <- NaN
    spread <- list()
  } else {
    s <- aw_garch_spread(r$H, r$B, edge, spec)
    spread <- s$vcov
    edge <- s$edge
  }
  b <- aw_garch_back(d, spec, at)
  theta <- stats::setNames(b$c0 + drop(b$J %*% r$t), names)
  vcov <- lapply(c(hessian = "hessian", opg = "opg", robust = "robust"), function(k) {
    v <- if (is.null(spread[[k]])) matrix(NA_real_, length(theta), length(theta)) else b$J %*% spread[[k]] %*% t(b$J)
    dimnames(v) <- list(names, names)
    v
  })
  p <- if (!"constant" %in% edge$what) sum(aw_garch_weight(length(theta), spec, at) * theta) else NA_real_
  list(coef = theta, vcov = vcov, loglik = r$loglik, n = d$n, spec = spec, at = at, edge = unique(edge$what), persistence = p, t = r$t, free = r$free, data = d, spread = spread,
       H = r$H, B = r$B, C = edge$C, gradient = r$gradient, evals = r$evals)
}

# Student's t is symmetric. When the shocks are not, the centre that its likelihood finds is
# not their mean, and the other estimates move with it (Newey and Steigerwald, 1997). Under
# symmetry both are the same; here they count as different when they lie more than 7% of a
# standard deviation and 2.6 standard errors apart.
aw_garch_skewed <- function(m) {
  if (!m$spec[7L] || "normal" %in% m$edge) return(FALSE)
  more <- m$t[[m$at$nu]] - 2
  r <- aw_garch_series(m$data, m$spec, m$free)
  z <- r[, 1L] / sqrt(r[, 2L])
  w <- 1 + z^2 / more
  own <- z / w / mean((1 - z^2 / more) / w^2)
  abs(mean(z)) > max(0.07, 2.6 * stats::sd(z - own) / sqrt(length(z)))
}

# The persistence as a sum of parameters.
aw_garch_weight <- function(K, spec, at) {
  w <- numeric(K)
  w[c(if (spec[1L] < 3L) at$alpha, at$beta)] <- 1
  if (spec[1L] == 2L) w[at$gamma] <- at$falls
  w
}

# The parameters, the effects that a study may be about, and the persistence: values and
# gradients, one column for each. The effects are whether bad news counts more, whether
# risk is rewarded, and the regressors, those of the variance on the logarithm of the
# long-run variance.
aw_garch_focus <- function(t, spec, at, names) {
  K <- length(t)
  unit <- function(i, v = 1) replace(numeric(K), i, v)
  one <- 1 - sum(t[at$beta])
  G <- c(if (spec[1L] == 2L) list(asymmetry = unit(at$gamma)), if (spec[1L] == 3L) list(asymmetry = unit(at$alpha, -1)), if (spec[6L]) list(risk = unit(at$lambda)),
         stats::setNames(lapply(at$zeta, function(i) if (spec[1L] == 3L) unit(i, 1 / one) + unit(at$beta, t[i] / one^2) else unit(i)), names[at$zeta]),
         stats::setNames(lapply(at$b, unit), names[at$b]))
  value <- vapply(G, function(g) sum(g * t), 0)
  # With a persistence of one there is no long run.
  if (spec[1L] == 3L) value[names[at$zeta]] <- if (one > 1e-6) t[at$zeta] / one else NA_real_
  if (spec[1L] == 3L && one <= 1e-6) G[names[at$zeta]] <- list(numeric(K))
  if (length(G)) names(value) <- paste0("effect:", names(G))
  w <- aw_garch_weight(K, spec, at)
  list(value = c(stats::setNames(t, names), value, persistence = sum(w * t)), G = matrix(c(diag(K), unlist(G), w), K))
}

# Estimates with standard errors, limits and p-values from the normal distribution.
aw_garch_table <- function(value, se, level) {
  q <- stats::qnorm((1 + level) / 2)
  p <- ifelse(is.na(se) | se == 0, NA_real_, 2 * stats::pnorm(-abs(value / se)))
  data.frame(estimate = value, se = se, lower = value - q * se, upper = value + q * se, p.value = p)
}

# Standard errors of the combinations in the columns of G.
aw_garch_se <- function(G, v) sqrt(pmax(0, colSums(G * (v %*% G))))

# ---- aw_garch() ---------------------------------------------------------------------

# `v` as a series like `x`, with its time.
aw_garch_like <- function(v, x) {
  if (stats::is.ts(x)) return(stats::ts(v, start = stats::tsp(x)[1L], frequency = stats::frequency(x)))
  if (!inherits(x, "zoo")) return(if (is.null(names(x))) v else stats::setNames(v, names(x)))
  z <- unclass(x)
  z[] <- v
  class(z) <- class(x)
  z
}

# The time of each value, for figures.
aw_garch_time <- function(x) {
  if (stats::is.ts(x)) return(as.numeric(stats::time(x)))
  if (!inherits(x, "zoo")) return(seq_along(x))
  t <- attr(x, "index")
  if (!inherits(x, "xts")) return(as.numeric(t))
  t <- as.POSIXct(as.numeric(t), origin = "1970-01-01", tz = "UTC")
  if (all(as.numeric(t) %% 86400 == 0)) as.Date(t) else t
}

# The series as plain numbers; a GARCH model needs all of them.
aw_garch_input <- function(x) {
  y <- aw_arima_series(x)
  if (anyNA(y)) {
    stop("`x` has missing values (at ", aw_arima_list(which(is.na(y))), "). Leave these periods out, for example days without trading: x[!is.na(x)].", call. = FALSE)
  }
  y
}

#' Calm and restless times: GARCH models of volatility
#'
#' Estimates how the variance of a series moves over time, for example that of the
#' returns of a share, an exchange rate or a raw material, or of the changes of a
#' demand. In a **GARCH** model large shocks raise the variance of the next periods.
#' In a **GJR-GARCH** model falls can count more than rises. **EGARCH** describes the
#' logarithm of the variance and allows the same. The mean can have ARMA terms,
#' regressors (`xreg`) and the volatility itself (`in.mean`, GARCH-M: is risk
#' rewarded?), and the variance can have regressors (`vreg`: did a new rule change
#' the volatility?).
#'
#' **Why simulated series?** The usual tests of these models need very long series.
#' In 500 values without such effects, the usual test with robust standard errors
#' finds a change of the variance in 18% to 21% of the cases, an asymmetry in 8% to
#' 17% and a reward for risk in 7% to 10%, instead of 5%. `aw_garch()` takes the
#' p-value of each effect from `B` series of the model without this effect, made with
#' the standardised residuals of the series itself and each estimated in the same way.
#' That test is wrong in 2% to 7% of the cases. The
#' [design record](https://github.com/bashar-al-agha/arwad/blob/main/docs/adr/0022-garch.md)
#' has the numbers.
#'
#' **Does the conclusion hold?** With `checks`, the analysis is repeated with the
#' other distribution, with one more and one less term, with another mean and with
#' the other form of the effect, as far as these models fit about as well (an AIC at
#' most 4 above the best), and without the three largest shocks. It also compares the
#' two halves of the series. The verdict says whether a conclusion is the same,
#' whether only the evidence is weaker, or whether it depends on the choice. Student's t
#' is symmetric; with clearly skewed shocks its estimates are off (Newey and Steigerwald,
#' 1997), and the verdict then recommends the normal distribution, whose estimates stay
#' right.
#'
#' **The maximum.** The search has exact first derivatives and starts from many points.
#' The estimates and standard errors are those of the published benchmark for GARCH
#' software (Fiorentini et al., 1996). The likelihood of EGARCH, and of models with the
#' volatility in the mean, has false peaks where a small change of one variance grows
#' without end in the later ones (Wintenberger, 2013). The search keeps away from such
#' parameters.
#'
#' @param x The series, for prices their changes in percent, `100 * diff(log(price))`:
#'   a vector, a time series ([ts()]) or an `xts` object, without missing values.
#' @param model `"garch"`, `"gjr"` or `"egarch"`.
#' @param order How many past shocks and how many past variances count, each at most 5.
#' @param mean The numbers of autoregressive and moving-average terms of the mean.
#' @param in.mean The volatility as a part of the mean: `"sd"` its standard deviation,
#'   `"variance"` its square.
#' @param dist The distribution of the standardised shocks: normal, or Student's t with
#'   estimated degrees of freedom for series with more extreme values.
#' @param xreg,vreg Regressors of the mean and of the variance, with one row for each
#'   value of `x`. The variance is multiplied by the exponential of its regressors, so
#'   their coefficients are changes of the logarithm of the long-run variance.
#' @param B The number of simulated series for p-values and limits; with 0 they come
#'   from the normal distribution. The checks use at most 199.
#' @param vcov The standard errors: `"robust"` ones stay right when the shocks have
#'   another distribution (Bollerslev and Wooldridge, 1992); `"hessian"` from the second
#'   derivatives; `"opg"` from the squared scores.
#' @param presample What stands for the time before the series: `TRUE`, shocks and
#'   variances of average size, as in the published benchmark; `FALSE`, the average
#'   variance for the first periods too, as in the package rugarch.
#' @param level The probability of the confidence intervals.
#' @param checks Repeat the analysis with other choices.
#' @param searches How many of the starting points are followed to a peak of the
#'   likelihood.
#' @param main,xlab,ylab,... Arguments for [plot()].
#' @return A list of class `"aw_garch"`: `estimates` has all parameters with standard
#'   errors, limits and p-values; `effects` those that a study may be about: `asymmetry`
#'   (positive when falls count more), `risk` (the volatility in the mean) and the
#'   regressors, those of the variance as changes of its logarithm in the long run;
#'   `persistence` says how slowly a shock fades (1: never), with limits and the time
#'   after which half of its effect is gone. It is the sum of the alphas and betas; for GJR
#'   the gammas count with `falls`, the share that falls have in the squared standardised
#'   shocks (one half when they are symmetric), and for EGARCH it is the sum of the betas.
#'   `sd` is the volatility of each period,
#'   `standardised` the residuals divided by it; `tests` has the p-values for clusters
#'   of volatility in the residuals and for what is left in the standardised ones;
#'   `checks`, `repeated` and `halves` have the results with other choices; `verdict`
#'   is the conclusion in words and `conclusion$holds` says for each effect whether it
#'   holds (`"yes"`, `"weaker"`, `"no"`). [coef()], [confint()], [vcov()], [logLik()],
#'   [AIC()], [residuals()], [fitted()], [sigma()] and [predict()] work.
#' @references
#' Bollerslev, T. (1986). Generalized autoregressive conditional heteroskedasticity.
#' *Journal of Econometrics*, 31(3), 307-327.
#'
#' Bollerslev, T., & Wooldridge, J. M. (1992). Quasi-maximum likelihood estimation and
#' inference in dynamic models with time-varying covariances. *Econometric Reviews*,
#' 11(2), 143-172.
#'
#' Fiorentini, G., Calzolari, G., & Panattoni, L. (1996). Analytic derivatives and the
#' computation of GARCH estimates. *Journal of Applied Econometrics*, 11(4), 399-417.
#'
#' Glosten, L. R., Jagannathan, R., & Runkle, D. E. (1993). On the relation between the
#' expected value and the volatility of the nominal excess return on stocks. *Journal
#' of Finance*, 48(5), 1779-1801.
#'
#' Nelson, D. B. (1991). Conditional heteroskedasticity in asset returns: A new
#' approach. *Econometrica*, 59(2), 347-370.
#'
#' Newey, W. K., & Steigerwald, D. G. (1997). Asymptotic bias for quasi-maximum-likelihood
#' estimators in conditional heteroskedasticity models. *Econometrica*, 65(3), 587-599.
#'
#' Wintenberger, O. (2013). Continuous invertibility and stable QML estimation of the
#' EGARCH(1,1) model. *Scandinavian Journal of Statistics*, 40(4), 846-867.
#' @seealso [aw_garch_check()], [predict.aw_garch()], [aw_arima()]
#' @examples
#' # Daily returns of the Swiss stock index in percent, 1991 to 1998: do falls
#' # raise the volatility more than rises?
#' returns <- 100 * diff(log(EuStockMarkets[, "SMI"]))
#' set.seed(1)
#' smi <- aw_garch(returns, "gjr", dist = "t", B = 99, checks = FALSE)
#' smi
#' plot(smi)
#' predict(smi, 5)
#' @export
aw_garch <- function(x, model = c("garch", "gjr", "egarch"), order = c(1L, 1L), mean = c(0L, 0L), in.mean = c("no", "sd", "variance"), dist = c("normal", "t"),
                     xreg = NULL, vreg = NULL, B = 999L, vcov = c("robust", "hessian", "opg"), presample = TRUE, level = 0.95, checks = TRUE, searches = 4L) {
  call <- match.call()
  series <- deparse1(substitute(x))
  name <- c(deparse1(substitute(xreg)), deparse1(substitute(vreg)))
  model <- match.arg(model)
  in.mean <- match.arg(in.mean)
  dist <- match.arg(dist)
  type <- match.arg(vcov)
  spec <- aw_garch_spec(model, order, mean, in.mean, dist, isTRUE(presample))
  y <- aw_garch_input(x)
  n <- length(y)
  X <- aw_arima_xreg(xreg, n, name[1L])
  V <- aw_arima_xreg(vreg, n, name[2L], "`vreg`")
  taken <- intersect(colnames(X), c("asymmetry", "risk", "persistence", "mu", "archm", "omega", "shape", outer(c("ar", "ma", "alpha", "gamma", "beta"), 1:5, paste0)))
  if (length(taken)) stop("`xreg`: `", taken[1L], "` is the name of a result of this function; give the regressor another one.", call. = FALSE)
  if (n > 20L && all(y > 0) && isTRUE(suppressWarnings(stats::cor(y[-1L], y[-n])) > 0.95)) {
    warning("`x` looks like prices. GARCH models describe their changes: use 100 * diff(log(", series, ")).", call. = FALSE)
  }
  whole <- function(v, what, least) if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < least) stop("`", what, "` must be one whole number of at least ", least, ".", call. = FALSE)
  whole(searches, "searches", 1)
  whole(B, "B", 0)
  if (B > 0) aw_its_enough(B, level) else aw_its_level(level)
  m <- aw_garch_model(y, X, V, spec, searches = as.integer(searches))
  r <- aw_garch_series(m$data, spec, m$free)
  left <- aw_garch_left(r, m$spread, m$t[m$at$nu], 5L + c(sum(spec[4:5]), max(0L, sum(spec[2:3]) - 2L)))
  e <- r[, 1L] * m$data$scale
  h <- r[, 2L] * m$data$scale^2
  as_x <- function(v) aw_garch_like(v, x)
  out <- list(coefficients = m$coef, vcov = m$vcov[[type]], loglik = m$loglik, nobs = n, model = m, type = type, level = level, call = call, series = series, x = x, xreg = X, vreg = V,
              sd = as_x(sqrt(h)), residuals = as_x(e), standardised = as_x(e / sqrt(h)))
  test <- aw_garch_test(m, type, level, as.integer(B))
  tab <- test$estimates
  # These cannot be negative, so there is no test of zero; and no limit lies outside of the
  # values that they can have.
  a <- m$at
  limited <- c(if (spec[1L] < 3L) c(a$omega, a$alpha, a$beta), a$nu)
  tab$p.value[limited] <- NA
  tab$lower[limited] <- pmax(tab$lower[limited], replace(numeric(length(limited)), limited %in% a$nu, 2))
  most <- c(if (spec[1L] == 1L) a$alpha, if (spec[1L] < 3L) a$beta)
  tab$upper[most] <- pmin(tab$upper[most], 1)
  if ("normal" %in% m$edge) tab$upper[a$nu] <- Inf
  out$estimates <- tab
  p <- test$persistence
  out$persistence <- if (is.na(m$persistence)) c(estimate = NA_real_, lower = NA_real_, upper = NA_real_, half.life = NA_real_) else {
    c(estimate = p$estimate, lower = max(0, p$lower), upper = min(1, p$upper), half.life = if (p$estimate > 0.9999) Inf else if (p$estimate > 0) log(0.5) / log(p$estimate) else 0)
  }
  if (spec[1L] == 2L) out$falls <- a$falls
  out$skewed <- aw_garch_skewed(m)
  out$effects <- test$effects
  out$B <- as.integer(B)
  out$tests <- c(clusters = aw_garch_clusters(as.numeric(out$residuals)), autocorrelation = left[1L], volatility = left[2L])
  if (isTRUE(checks)) out <- aw_garch_checks(out, y, X, V)
  aw_garch_verdict(structure(out, class = "aw_garch"))
}

# ---- Does the conclusion hold? ------------------------------------------------------

# The same effects with the other distribution, other orders, another mean and another
# form of the effect, as far as these models fit about as well (an AIC at most 4 above
# the best), without the three largest shocks, and in each half of the series.
aw_garch_checks <- function(out, y, X, V) {
  spec <- out$model$spec
  n <- length(y)
  B <- min(out$B, 199L)
  # A model without a peak of its likelihood says nothing, and neither does Student's t for
  # skewed shocks.
  fit <- function(s = spec, use = seq_len(n), more = NULL) {
    m <- tryCatch(aw_garch_model(y[use], cbind(X, more)[use, , drop = FALSE], V[use, , drop = FALSE], s, searches = 2L), error = function(e) NULL)
    if (!is.null(m) && !"no peak" %in% m$edge) m
  }
  test <- function(m) aw_garch_test(m, out$type, out$level, B, limits = FALSE)
  models <- list()
  add <- function(what, i, v) models[[what]] <<- replace(spec, i, as.integer(v))
  add(if (spec[7L]) "normal distribution" else "Student's t", 7L, 1L - spec[7L])
  for (i in 2:3) for (v in spec[i] + c(1L, -1L)) if (v >= 1L && v <= 5L) add(paste0("order (", if (i == 2L) v else spec[2L], ", ", if (i == 3L) v else spec[3L], ")"), i, v)
  add(if (sum(spec[4:5])) "mean without ARMA" else "mean AR(1)", 4:5, if (sum(spec[4:5])) c(0L, 0L) else c(1L, 0L))
  if (spec[1L] > 1L) add(if (spec[1L] == 2L) "EGARCH" else "GJR", 1L, 5L - spec[1L])
  if (spec[6L]) add(if (spec[6L] == 1L) "risk as variance" else "risk as std. deviation", 6L, 3L - spec[6L])
  fits <- lapply(models, fit)
  fits <- fits[!vapply(fits, is.null, NA)]
  if (!spec[7L]) fits <- fits[!vapply(fits, aw_garch_skewed, NA)]
  aic <- c(this = 2 * length(out$coefficients) - 2 * out$loglik, vapply(fits, function(m) 2 * length(m$coef) - 2 * m$loglik, 0))
  aic <- aic - min(aic)
  big <- order(-abs(as.numeric(out$standardised)))[1:3]
  D <- vapply(big, function(i) as.numeric(seq_len(n) == i), numeric(n))
  colnames(D) <- paste("shock", big)
  fits[["without the 3 largest shocks"]] <- fit(more = D)
  counts <- c(aic[-1L] <= 4 | out$skewed & names(aic)[-1L] == "normal distribution", TRUE)[seq_along(fits)]
  tests <- lapply(seq_along(fits), function(i) if (nrow(out$effects) && counts[i]) test(fits[[i]])$effects)
  none <- data.frame(estimate = NA_real_, se = NA_real_, lower = NA_real_, upper = NA_real_, p.value = NA_real_)
  effects <- lapply(stats::setNames(nm = row.names(out$effects)), function(k) {
    do.call(rbind, c(list(none[0L, ]), lapply(seq_along(fits), function(i) {
      m <- fits[[i]]
      f <- aw_garch_focus(m$coef, m$spec, m$at, names(m$coef))$value
      e <- if (is.null(tests[[i]])) none else tests[[i]][k, ]
      e$estimate <- f[paste0("effect:", k)]
      data.frame(e, row.names = names(fits)[i])
    })))
  })
  out$checks <- data.frame(aic = c(aic[-1L], NA)[seq_along(fits)], persistence = vapply(fits, `[[`, 0, "persistence"), counts = counts, row.names = names(fits))
  out$aic <- aic[[1L]]
  out$repeated <- effects

  # The two halves. Do their effects differ by more than chance?
  half <- n %/% 2L
  use <- list(seq_len(half), (half + 1L):n)
  flat <- function(use) any(apply(cbind(X, V)[use, , drop = FALSE], 2L, function(v) all(v == v[1L])))
  h <- if (!flat(use[[1L]]) && !flat(use[[2L]])) lapply(use, function(u) fit(use = u))
  if (length(h) && !any(vapply(h, is.null, NA))) {
    out$halves <- data.frame(first = h[[1L]]$persistence, second = h[[2L]]$persistence, p.value = NA_real_, row.names = "persistence")
    if (nrow(out$effects)) {
      e <- lapply(h, function(m) aw_garch_test(m, out$type, out$level, 0L)$effects)
      se <- sqrt(e[[1L]]$se^2 + e[[2L]]$se^2)
      d <- (e[[1L]]$estimate - e[[2L]]$estimate) / se
      p <- if (B) {
        t <- lapply(h, function(m) aw_garch_boot(m, out$type, B, aw_garch_metric(m))[, length(m$coef) + seq_along(d), drop = FALSE])
        vapply(seq_along(d), function(i) {
          s <- abs(t[[1L]][, i] * e[[1L]]$se[i] - t[[2L]][, i] * e[[2L]]$se[i]) / se[i]
          if (is.finite(d[i]) && sum(!is.na(s)) >= B / 2) aw_its_p(s[!is.na(s)], abs(d[i])) else NA_real_
        }, 0)
      } else 2 * stats::pnorm(-abs(d))
      out$halves <- rbind(out$halves, data.frame(first = e[[1L]]$estimate, second = e[[2L]]$estimate, p.value = p, row.names = row.names(e[[1L]])))
    }
  }
  out
}

# ---- The conclusion in words ----------------------------------------------------------

aw_garch_label <- function(spec) {
  paste0(c("GARCH", "GJR-GARCH", "EGARCH")[spec[1L]], "(", spec[2L], ",", spec[3L], ")")
}

aw_garch_verdict <- function(x) {
  m <- x$model
  p <- x$persistence
  alpha <- aw_its_alpha(x$level)
  num <- function(v, digits = 3L) format(signif(v, digits), trim = TRUE, scientific = FALSE)
  sure <- paste0(format(100 * x$level), "% confidence interval ")
  if ("no peak" %in% m$edge) {
    x$verdict <- paste0("The likelihood has no clear peak for this model and this series, so the estimates are not reliable. ",
                        "Take a simpler model, for example model = \"", if (m$spec[1L] == 3L) "gjr" else "garch", "\"", if (m$spec[6L]) " or in.mean = \"no\"", ", or a longer series.")
    x$conclusion <- list(clusters = x$tests[["clusters"]] < 0.05, holds = character())
    return(x)
  }
  clusters <- x$tests[["clusters"]] < 0.05
  say <- c(clusters = if (clusters) paste0("Volatility clusters: calm and restless times alternate (", aw_its_pvalue(x$tests[["clusters"]]), ").")
                      else paste0("It is not shown that volatility clusters (", aw_its_pvalue(x$tests[["clusters"]]), "): a constant variance may be enough."))
  # Without clusters the persistence says nothing.
  if (clusters && is.na(p[["estimate"]])) say["persistence"] <- "In this model the variance does not react to past shocks."
  if (clusters && !is.na(p[["estimate"]])) {
    h <- p[["half.life"]]
    span <- if (!is.na(p[["lower"]])) paste0(" (", sure, num(p[["lower"]]), " to ", num(p[["upper"]]), ")")
    say["persistence"] <- if (h == Inf) {
      paste0("The persistence is at its limit of 1", span, ": the effect of a shock on the variance hardly fades. Often this means that the long-run variance changed within the series.")
    } else {
      paste0("The persistence is ", num(p[["estimate"]]), span, ": ",
             if (h < 1) "the effect of a shock on the variance is mostly gone after one period." else paste0("half of the effect of a shock on the variance is gone after ", num(round(h)), if (round(h) == 1) " period." else " periods."))
    }
  }
  e <- x$effects
  holds <- character()
  for (k in row.names(e)) {
    v <- e[k, ]
    pv <- if (is.na(v$p.value)) "no standard error" else aw_its_pvalue(v$p.value)
    shown <- !is.na(v$p.value) && v$p.value < alpha
    limits <- function(f) if (is.na(v$lower) || is.na(v$upper)) "" else paste0(sure, f(v$lower), " to ", f(v$upper), ", ")
    now <- if (k == "asymmetry") {
      if (shown && v$estimate > 0) paste0("A fall raises the variance more than a rise of the same size (", pv, ").")
      else if (shown) paste0("A rise increases the variance more than a fall of the same size (", pv, ").")
      else paste0("It is not shown that falls and rises of the same size have different effects on the variance (", pv, ").")
    } else if (k == "risk") {
      if (shown) paste0("The mean is ", if (v$estimate > 0) "higher" else "lower", " when the volatility is high (", pv, ").") else paste0("It is not shown that the mean depends on the volatility (", pv, ").")
    } else if (startsWith(k, "variance:") && is.na(v$estimate)) {
      paste0("The effect of `", sub("^variance:", "", k), "` on the long-run variance cannot be given, because the persistence is at its limit of 1.")
    } else if (startsWith(k, "variance:")) {
      paste0(if (shown) "" else "It is not shown that ", "`", sub("^variance:", "", k), "` changes the volatility: one unit more goes with ",
             aw_garch_percent(v$estimate), " in the long-run variance (", limits(aw_garch_percent), pv, ").")
    } else {
      paste0(if (shown) "" else "It is not shown that ", "`", k, "` changes the mean: one unit more goes with ", num(v$estimate), " (", limits(num), pv, ").")
    }
    if (!is.null(x$checks)) {
      h <- aw_garch_holds(x, k, alpha)
      holds[k] <- names(h)
      now <- c(now, h[nzchar(h)], aw_garch_halves(x, k, alpha))
    }
    say <- c(say, paste(now, collapse = " "))
  }
  t <- x$tests
  left <- c(if (!is.na(t[["autocorrelation"]]) && t[["autocorrelation"]] < 0.05) paste0("autocorrelation (", aw_its_pvalue(t[["autocorrelation"]]), "): try mean = c(", m$spec[4L] + 1L, ", ", m$spec[5L], ")"),
            if (!is.na(t[["volatility"]]) && t[["volatility"]] < 0.05) paste0("clusters of volatility (", aw_its_pvalue(t[["volatility"]]), "): try order = c(", m$spec[2L], ", ", m$spec[3L] + 1L, ")"))
  none <- c("autocorrelation", "clusters of volatility")[!is.na(t[c("autocorrelation", "volatility")])]
  say["left"] <- if (length(left)) paste0("In the standardised residuals there is still ", paste(left, collapse = "; and "), ".")
                 else if (length(none)) paste0("The standardised residuals have no ", paste(none, collapse = " and no "), " left.")
                 else "What is left in the standardised residuals could not be tested."
  if (isTRUE(x$skewed)) say["skewed"] <- "The shocks are skewed, but Student's t is symmetric, so these estimates can be off: with dist = \"normal\" they stay right."
  if (!is.null(x$checks)) {
    half <- unlist(x$halves["persistence", c("first", "second")])
    if (clusters && length(half) && isTRUE(p[["estimate"]] > 0.9 && all(1 - half > 2 * (1 - p[["estimate"]])))) {
      say["halves"] <- paste0("In each half of the series the persistence is lower (", num(half[1L]), " and ", num(half[2L]), "): part of it comes from a change of the long-run variance in between.")
    }
    if (x$aic > 4) {
      best <- row.names(x$checks)[which.min(x$checks$aic)]
      say["better"] <- paste0("Another model fits clearly better (", best, ").")
    }
  }
  x$conclusion <- list(clusters = clusters, holds = holds)
  x$verdict <- unname(say)
  x
}

# A change of the logarithm in percent.
aw_garch_percent <- function(v) {
  if (!is.finite(v)) return("unknown")
  if (v > log(101)) return("more than +10000%")
  paste0(if (v > 0) "+", format(signif(100 * (exp(v) - 1), 2), trim = TRUE, scientific = FALSE), "%")
}

# Does an effect hold with the other models that fit, and without the largest shocks?
# Another form of an effect has another scale: there only the sign and the p-value count.
aw_garch_holds <- function(x, k, alpha) {
  v <- x$effects[k, ]
  z <- x$repeated[[k]]
  z <- z[!is.na(z$p.value), ]
  if (is.na(v$p.value)) return(c(unknown = ""))
  if (!nrow(z)) return(c(unknown = "No other choice could be checked."))
  what <- row.names(z)
  scale <- !(k == "asymmetry" & what %in% c("EGARCH", "GJR")) & !(k == "risk" & startsWith(what, "risk as"))
  turned <- sign(z$estimate) != sign(v$estimate)
  far <- scale & (z$estimate < v$lower | z$estimate > v$upper)
  shown <- v$p.value < alpha
  bad <- if (shown) z$p.value >= alpha | turned else z$p.value < alpha
  if (!any(bad)) {
    three <- "without the 3 largest shocks"
    normal <- isTRUE(x$skewed) & what == "normal distribution"
    m <- sum(what != three & !normal)
    same <- c(if (any(normal)) "with the normal distribution", if (m) paste0("with the ", if (m > 1L) paste(m, "other models that fit") else "other model that fits", " about as well"), if (three %in% what) three)
    return(c(yes = paste0("This is the same ", sub(", ([^,]*)$", " and \\1", paste(same, collapse = ", ")), ".")))
  }
  cases <- function(i) {
    i <- i[order(if (shown) -z$p.value[i] else z$p.value[i])]
    aw_arima_list(paste0(ifelse(startsWith(what[i], "without"), "", "with "), what[i], " (", vapply(z$p.value[i], aw_its_pvalue, ""), ")"), 4L)
  }
  if (!shown) return(c(weaker = paste0("But there would be an effect ", cases(which(bad)), ".")))
  no <- bad & (far | turned & z$p.value < alpha)
  if (any(no)) return(c(no = paste0("But the conclusion depends on the choices: it is another one ", cases(which(no)), ".")))
  c(weaker = paste0("The evidence is not strong: chance can explain it ", cases(which(bad)), "."))
}

aw_garch_halves <- function(x, k, alpha) {
  h <- x$halves[k, ]
  if (is.null(h) || is.na(h$p.value) || h$p.value >= alpha) return(NULL)
  paste0("The two halves of the series differ: ", paste(format(signif(c(h$first, h$second), 2), trim = TRUE), collapse = " in the first, "), " in the second (", aw_its_pvalue(h$p.value), ").")
}

# ---- Methods ------------------------------------------------------------------------

#' @export
vcov.aw_garch <- function(object, type = object$type, ...) object$model$vcov[[match.arg(type, c("robust", "hessian", "opg"))]]

#' @export
logLik.aw_garch <- function(object, ...) structure(object$loglik, df = length(object$coefficients), nobs = object$nobs, class = "logLik")

#' @export
nobs.aw_garch <- function(object, ...) object$nobs

#' @export
residuals.aw_garch <- function(object, standardized = FALSE, ...) if (standardized) object$standardised else object$residuals

#' @export
fitted.aw_garch <- function(object, ...) aw_garch_like(as.numeric(object$x) - as.numeric(object$residuals), object$x)

#' @export
sigma.aw_garch <- function(object, ...) object$sd

#' @export
confint.aw_garch <- function(object, parm = NULL, level = object$level, ...) {
  if (!isTRUE(all.equal(level, object$level))) stop("The limits of this model are for the level ", object$level, "; estimate it again with `level = ", format(level), "`.", call. = FALSE)
  out <- as.matrix(object$estimates[c("lower", "upper")])
  colnames(out) <- paste(format(100 * c(1 - level, 1 + level) / 2, trim = TRUE), "%")
  if (is.null(parm)) out else out[parm, , drop = FALSE]
}

#' @rdname aw_garch
#' @export
plot.aw_garch <- function(x, main = "", xlab = "", ylab = x$series, ...) {
  t <- aw_garch_time(x$x)
  y <- as.numeric(x$x)
  mean <- as.numeric(stats::fitted(x))
  half <- aw_garch_quantile((1 + x$level) / 2, x$model$coef[x$model$at$nu]) * as.numeric(x$sd)
  at <- as.numeric(t)
  graphics::plot(range(at), range(y, mean - half, mean + half), type = "n", xaxt = if (is.numeric(t)) "s" else "n", xlab = xlab, ylab = ylab, main = main, las = 1, bty = "l", ...)
  if (inherits(t, "Date")) graphics::axis.Date(1, t)
  if (inherits(t, "POSIXct")) graphics::axis.POSIXct(1, t)
  graphics::segments(at, mean, at, y, col = "grey65")
  graphics::lines(at, mean - half)
  graphics::lines(at, mean + half)
  invisible(x)
}

#' @export
print.aw_garch <- function(x, digits = 3, ...) {
  s <- x$model$spec
  mean <- if (sum(s[4:5])) paste0(", mean ", aw_its_label(s[4L], s[5L])) else ""
  cat(aw_garch_label(s), " of ", x$series, ", ", format(x$nobs, big.mark = ","), " values", mean, ", ", if (s[7L]) "Student's t" else "normal distribution", "\n",
      "Maximum likelihood, ", c(robust = "robust standard errors", hessian = "standard errors from the second derivatives", opg = "standard errors from the scores")[[if ("scores" %in% x$model$edge) "opg" else x$type]], ";\n",
      "limits and p-values from ", if (x$B) paste(format(x$B, big.mark = ","), "simulated series") else "the normal distribution", "\n\n", sep = "")
  e <- x$estimates
  lim <- paste0(format(100 * c(1 - x$level, 1 + x$level) / 2, trim = TRUE), "%")
  pv <- ifelse(is.na(e$p.value), "", ifelse(e$p.value < 0.001, "<0.001", format(signif(e$p.value, 2), scientific = FALSE, drop0trailing = TRUE)))
  tab <- vapply(seq_len(nrow(e)), function(i) {
    v <- unlist(e[i, 1:4])
    ifelse(is.na(v), "", formatC(v, format = "f", digits = aw_arima_decimals(e$se[i], digits)))
  }, character(4))
  tab <- data.frame(t(tab), pv)
  dimnames(tab) <- list(row.names(e), c("Estimate", "Std. Error", lim, "p"))
  print(tab, right = TRUE)
  k <- length(x$coefficients)
  cat("\nLog-likelihood ", format(round(x$loglik, 2), nsmall = 2), ", AIC ", format(round(-2 * x$loglik + 2 * k, 1), nsmall = 1), ", BIC ", format(round(-2 * x$loglik + k * log(x$nobs), 1), nsmall = 1), "\n", sep = "")
  if (!is.null(x$checks)) {
    t <- x$checks
    pv <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", vapply(signif(p, 2), format, "", scientific = FALSE)))
    aic <- c(x$aic, t$aic)
    three <- function(v) ifelse(is.na(v), "", sprintf("%.3f", v))
    h <- x$halves
    tab <- cbind("AIC above best" = c(ifelse(is.na(aic), "", paste0(sprintf("%.1f", aic), ifelse(c(TRUE, t$counts), "  ", " *"))), if (!is.null(h)) c("", "")),
                 persistence = three(c(x$persistence[["estimate"]], t$persistence, unlist(h["persistence", 1:2]))))
    keys <- row.names(x$effects)
    short <- sub("^variance:", "", keys)
    same <- short %in% short[duplicated(short)]
    short[same] <- keys[same]
    for (i in seq_along(keys)) {
      k <- keys[i]
      show <- function(v) ifelse(is.na(v), "", formatC(v, format = "f", digits = aw_arima_decimals(x$effects[k, "se"], 2)))
      now <- cbind(show(c(x$effects[k, "estimate"], x$repeated[[k]]$estimate, unlist(h[k, 1:2]))), c(pv(c(x$effects[k, "p.value"], x$repeated[[k]]$p.value)), if (!is.null(h)) c("", "")))
      colnames(now) <- c(short[i], "p")
      tab <- cbind(tab, now)
    }
    row.names(tab) <- c("this model", row.names(t), if (!is.null(h)) c("first half", "second half"))
    cat("\nThe same with other choices\n")
    print(tab, quote = FALSE, right = TRUE)
    if (!all(t$counts)) cat("* fits worse and does not count for the conclusion\n")
  }
  cat("\n", paste(strwrap(x$verdict, 90L), collapse = "\n"), "\n", sep = "")
  invisible(x)
}

# ---- Forecasts ----------------------------------------------------------------------

# The quantile of the standardised residuals.
aw_garch_quantile <- function(p, nu) if (length(nu)) stats::qt(p, nu) * sqrt((nu - 2) / nu) else stats::qnorm(p)

# Expected variances and values for the next periods. The variance of EGARCH has no
# finite expectation with Student's t; its forecast is the exponential of the expected
# logarithm.
aw_garch_ahead <- function(object, h, X, V) {
  m <- object$model
  s <- m$spec
  at <- m$at
  th <- m$coef
  n <- object$nobs
  type <- s[1L]
  e <- as.numeric(object$residuals)
  sd <- as.numeric(object$sd)
  z <- e / sd
  lam <- if (length(at$lambda)) th[at$lambda] else 0
  nu <- if (length(at$nu)) th[at$nu] else Inf
  kap <- if (is.finite(nu)) 2 * sqrt(nu - 2) * exp(lgamma((nu + 1) / 2) - lgamma(nu / 2)) / ((nu - 1) * sqrt(pi)) else sqrt(2 / pi)
  ga <- if (type > 1L) th[at$gamma] else numeric(length(at$alpha))
  v <- if (type == 3L) log(sd^2) else sd^2
  up <- if (type == 3L) z else e^2
  down <- if (type == 3L) abs(z) - kap else e^2 * (e < 0)
  g <- as.numeric(V %*% th[at$zeta])
  known <- th[1L] + as.numeric(rbind(object$xreg, X) %*% th[at$b])
  u <- as.numeric(object$x) - known[seq_len(n)] - lam * sd^s[6L]
  level <- numeric(h)
  for (k in seq_len(h)) {
    i <- n + k
    p <- i - seq_along(at$alpha)
    q <- i - seq_along(at$beta)
    v[i] <- (if (type == 3L) th[at$omega] + g[k] else th[at$omega] * exp(g[k])) + sum(th[at$alpha] * up[p]) + sum(ga * down[p]) + sum(th[at$beta] * v[q])
    up[i] <- if (type == 3L) 0 else v[i]
    down[i] <- if (type == 3L) 0 else v[i] * at$falls
    e[i] <- 0
    u[i] <- sum(th[at$ar] * u[i - seq_along(at$ar)]) + sum(th[at$ma] * e[i - seq_along(at$ma)])
    level[k] <- known[i] + u[i]
  }
  v <- v[n + seq_len(h)]
  if (type == 3L) v <- exp(v)
  psi <- c(1, stats::ARMAtoMA(th[at$ar], th[at$ma], h))[seq_len(h)]
  total <- vapply(seq_len(h), function(k) sum(psi[k:1L]^2 * v[seq_len(k)]), 0)
  list(mean = level + lam * v^(s[6L] / 2), sd = sqrt(v), se = sqrt(total))
}

#' Forecasts of a series and its volatility
#'
#' The expected value and the volatility of the next periods. After some time the
#' volatility returns to its long-run level; how fast depends on the persistence.
#'
#' For EGARCH models `sd` belongs to the expected logarithm of the variance. The limits
#' hold for the values of single periods. They take the parameters as known, and
#' the distribution of the model for each period, which is exact one period ahead.
#'
#' @param object A model of [aw_garch()].
#' @param n.ahead The number of periods.
#' @param newxreg,newvreg The later values of the regressors, one row for each period.
#' @param level The probability of the intervals.
#' @param ... Not used.
#' @return A list of class `"aw_garch_forecast"`; `forecasts` has the expected value
#'   `mean`, the standard deviation `sd` and the limits `lower` and `upper` of each
#'   period.
#' @seealso [aw_garch()], [aw_garch_check()]
#' @examples
#' returns <- 100 * diff(log(EuStockMarkets[, "DAX"]))
#' predict(aw_garch(returns, dist = "t", B = 0, checks = FALSE), 10)
#' @export
predict.aw_garch <- function(object, n.ahead = 10L, newxreg = NULL, newvreg = NULL, level = 0.95, ...) {
  if (!is.numeric(n.ahead) || length(n.ahead) != 1L || is.na(n.ahead) || n.ahead < 1) stop("`n.ahead` must be one whole number of at least 1.", call. = FALSE)
  aw_its_level(level)
  h <- as.integer(n.ahead)
  new <- function(old, now, what) {
    if (!ncol(old)) return(matrix(0, h, 0L))
    if (is.null(now)) stop("The model has regressors: give their values for the ", h, " periods in `", what, "`.", call. = FALSE)
    now <- aw_arima_xreg(now, h, colnames(old)[1L], paste0("`", what, "`"))
    if (ncol(now) != ncol(old)) stop("`", what, "` needs ", ncol(old), " columns: ", paste(colnames(old), collapse = ", "), ".", call. = FALSE)
    if (all(colnames(old) %in% colnames(now))) now[, colnames(old), drop = FALSE] else now
  }
  X <- new(object$xreg, newxreg, "newxreg")
  f <- aw_garch_ahead(object, h, X, new(object$vreg, newvreg, "newvreg"))
  q <- aw_garch_quantile((1 + level) / 2, object$model$coef[object$model$at$nu])
  tab <- data.frame(mean = f$mean, sd = f$sd, lower = f$mean - q * f$se, upper = f$mean + q * f$se)
  structure(list(forecasts = tab, level = level, series = object$series, model = aw_garch_label(object$model$spec)), class = "aw_garch_forecast")
}

#' @export
print.aw_garch_forecast <- function(x, digits = 4, ...) {
  cat("Forecasts of ", x$series, ", ", x$model, "\n\n", sep = "")
  tab <- x$forecasts
  names(tab) <- c("Mean", "Std. deviation", paste0(format(100 * c(1 - x$level, 1 + x$level) / 2, trim = TRUE), "%"))
  print(tab, digits = digits)
  invisible(x)
}

# ---- Is the forecast any good? --------------------------------------------------------

#' Is a volatility forecast any good?
#'
#' A model can describe the past volatility well and forecast it badly. This function
#' replays the past: it stands at each period of the second part of the series,
#' estimates the model from the values up to then (anew every `every` periods),
#' forecasts the next volatility, and compares with what came.
#'
#' The yardsticks are two rules that need no model: the average variance so far, and the
#' moving average that gives each older square 6% less weight, which banks have used
#' since RiskMetrics (1996). The volatility itself cannot be observed. The loss
#' `log(h) + e^2 / h`, with the forecast variance h and the error e, still puts the
#' better forecast first on average (Patton, 2011). The p-values are those of the test of
#' Diebold and Mariano (1995) with the variance of Coroneo and Iacone (2020).
#'
#' The second question is that of risk management (Kupiec, 1995): do the values fall
#' below the 1% and 5% limits of the forecast (the value at risk) as often as they
#' should? The p-values are those of the exact binomial test.
#'
#' @param model A model of [aw_garch()].
#' @param first The number of values before the first forecast; by default half of the
#'   series, but at least 500 values when there are enough.
#' @param every After how many periods the model is estimated again.
#' @return A list of class `"aw_garch_check"`: `loss`, the mean loss of the model and of
#'   the two rules; `p.value`, the tests of the differences; `risk`, how often the
#'   values fell below the limits; `sd` and `error`, the forecast volatility and the
#'   error of each period; and `verdict`, the answer in words.
#' @references
#' Coroneo, L., & Iacone, F. (2020). Comparing predictive accuracy in small samples
#' using fixed-smoothing asymptotics. *Journal of Applied Econometrics*, 35(4),
#' 391-409.
#'
#' Diebold, F. X., & Mariano, R. S. (1995). Comparing predictive accuracy.
#' *Journal of Business & Economic Statistics*, 13(3), 253-263.
#'
#' Kupiec, P. H. (1995). Techniques for verifying the accuracy of risk measurement
#' models. *Journal of Derivatives*, 3(2), 73-84.
#'
#' Patton, A. J. (2011). Volatility forecast comparison using imperfect volatility
#' proxies. *Journal of Econometrics*, 160(1), 246-256.
#' @seealso [aw_garch()], [predict.aw_garch()]
#' @examples
#' returns <- 100 * diff(log(EuStockMarkets[, "DAX"]))
#' aw_garch_check(aw_garch(returns, dist = "t", B = 0, checks = FALSE), every = 20)
#' @export
aw_garch_check <- function(model, first = NULL, every = 5L) {
  if (!inherits(model, "aw_garch")) stop("`model` must be a model of aw_garch().", call. = FALSE)
  m <- model$model
  n <- model$nobs
  K <- length(m$coef)
  whole <- function(v, what, least) {
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < least) stop("`", what, "` must be one whole number of at least ", least, ".", call. = FALSE)
    as.integer(v)
  }
  first <- if (is.null(first)) max(n %/% 2L, min(500L, n - 100L)) else whole(first, "first", K + 20L)
  every <- whole(every, "every", 1L)
  if (first < K + 20L || n - first < 50L) stop("The series is too short for this check: with ", n, " values and ", first, " before the first forecast there are ", max(0L, n - first), " forecasts; it needs 50.", call. = FALSE)
  at <- first:(n - 1L)
  fit <- at[(seq_along(at) - 1L) %% every == 0L]
  # The whole series sets only the unit of the calculation. Everything else, the starting
  # values too, comes from the values before the forecast.
  d <- m$data
  flat <- apply(cbind(d$X, d$V)[seq_len(first), , drop = FALSE], 2L, function(v) all(v == v[1L]))
  if (any(flat)) stop("A regressor does not vary before the first forecast; take a larger `first`.", call. = FALSE)
  spec <- m$spec
  early <- replace(d, "n", first)
  s <- aw_garch_mean(early, spec)
  early$falls <- s$falls
  start <- aw_garch_start(spec, s$start, ncol(d$V), s$level, s$falls)
  own <- aw_garch_run(early, spec, start, tol = 1e-10)
  own <- if (is.finite(own[1L])) matrix(own[1L, 6L + K + seq_len(K)], length(fit), K, byrow = TRUE)
  d$falls <- vapply(fit, function(k) {
    if (spec[1L] != 2L) return(0.5)
    now <- seq_len(k)
    aw_garch_falls(qr.resid(qr(cbind(1, d$X[now, , drop = FALSE])), d$y[now]), s$ar, s$ma)
  }, 0)
  r <- aw_garch_run(d, spec, start, own, rep(1L, length(fit)), fit, searches = 2L, steps = 200L, more = 0L, tol = 1e-10)
  free <- r[, 6L + K + seq_len(K), drop = FALSE]
  now <- (seq_along(at) - 1L) %/% every + 1L
  d$falls <- d$falls[now]
  f <- aw_garch_run(d, spec, start[0L, , drop = FALSE], free[now, , drop = FALSE], rep(1L, length(at)), at, searches = 0L, steps = 0L, more = 1L)
  y <- d$y[seq_len(n)]
  e <- y[at + 1L] - f[, 6L]
  h <- f[, 5L]
  # Two simple rules: the average square so far, and squares that count less and less.
  before <- function(v) cumsum(v) / seq_along(v)
  c2 <- before(y^2) - before(y)^2
  dev <- y - before(y)
  w <- as.numeric(stats::filter(0.06 * dev^2, 0.94, "recursive", init = c2[min(20L, n)]))
  loss <- function(h) log(h) + (y[at + 1L] - before(y)[at])^2 / h
  L <- cbind(model = log(h) + e^2 / h, constant = loss(c2[at]), recent = loss(w[at]))
  p <- vapply(2:3, function(j) aw_dm_test(L[, 1L] - L[, j], 1L)$p, 0)
  nu <- if (spec[7L]) r[now, 6L + K] else NULL
  below <- vapply(c(0.01, 0.05), function(q) mean(e / sqrt(h) < if (spec[7L]) stats::qt(q, nu) * sqrt((nu - 2) / nu) else stats::qnorm(q)), 0)
  k <- length(at)
  risk <- data.frame(level = c(0.01, 0.05), below = below, p.value = vapply(1:2, function(i) stats::binom.test(round(below[i] * k), k, c(0.01, 0.05)[i])$p.value, 0))
  out <- list(loss = colMeans(L), p.value = stats::setNames(p, c("constant", "recent")), risk = risk, first = first, every = every, forecasts = k, n = n, series = model$series, model = aw_garch_label(spec),
              dist = if (spec[7L]) "t" else "normal", sd = sqrt(h) * d$scale, error = e * d$scale)
  out$verdict <- aw_garch_check_verdict(out)
  structure(out, class = "aw_garch_check")
}

aw_garch_check_verdict <- function(x) {
  one <- function(rule, what) {
    d <- x$loss[["model"]] - x$loss[[rule]]
    p <- x$p.value[[rule]]
    if (p < 0.05) paste0(if (d < 0) "better than " else "worse than ", what, " (", aw_its_pvalue(p), ")") else paste0("not shown to be ", if (d < 0) "better" else "worse", " than ", what, " (", aw_its_pvalue(p), ")")
  }
  a <- paste0("The forecasts of the volatility are ", one("constant", "a constant variance"), ", and ", one("recent", "a simple moving average with weight 0.94"), ".")
  r <- x$risk
  pct <- function(v) paste0(format(round(100 * v, 1), trim = TRUE), "%")
  b <- vapply(1:2, function(i) paste0(pct(r$below[i]), " of the values fell below the ", pct(r$level[i]), " limit", if (r$p.value[i] < 0.05) paste0(if (r$below[i] > r$level[i]) ", too many (" else ", too few (", aw_its_pvalue(r$p.value[i]), ")")), "")
  out <- c(a, paste0(paste(b, collapse = "; "), "."))
  if (x$dist == "normal" && r$p.value[1L] < 0.05 && r$below[1L] > r$level[1L]) out <- c(out, "The tails of the normal distribution are too thin for this series: use dist = \"t\".")
  out
}

#' @export
print.aw_garch_check <- function(x, digits = 4, ...) {
  cat("Volatility forecasts of ", x$series, " by ", x$model, ", ", if (x$dist == "t") "Student's t" else "normal distribution", "\n", format(x$forecasts, big.mark = ","), " times one period ahead, the first after ",
      format(x$first, big.mark = ","), " of ", format(x$n, big.mark = ","), " values; estimated anew every ", if (x$every > 1L) paste0(x$every, " periods") else "period", "\n\n", sep = "")
  tab <- data.frame(loss = x$loss, p = c(NA, x$p.value), row.names = c("this model", "constant variance", "moving average, 0.94"))
  tab$p <- ifelse(is.na(tab$p), "", ifelse(tab$p < 0.001, "<0.001", format(signif(tab$p, 2), scientific = FALSE, drop0trailing = TRUE)))
  names(tab) <- c("Mean loss", "p, against the model")
  print(tab, digits = digits)
  cat("\n", paste(strwrap(x$verdict, 90L), collapse = "\n"), "\n", sep = "")
  invisible(x)
}
