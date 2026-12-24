# Panel models: aw_panel() (fixed effects, random effects, between, pooled),
# aw_panel_vcov() (clustered and Driscoll-Kraay standard errors),
# aw_hausman(), aw_panel_tests() and aw_boot_panel(), the compiled bootstrap
# over units. The estimators come from the literature (Baltagi, 2021; Baltagi
# and Chang, 1994; Swamy and Arora, 1972); plm's help pages and outputs serve
# as the reference (ADR-0017), its source was not read.

# ---- Kernels ---------------------------------------------------------------

# The bootstrap refits nothing from rows. A resample of units with their whole
# histories is a set of counts cnt[g], how often unit g was drawn, and every
# estimator here depends on the data only through sums over units, so that a
# replicate costs a pass over the units instead of one over all rows and a QR.
# The columns that enter are the regressors times the inverse of a QR's R (so
# that the full sample's crossproduct is the identity, and the sums lose no
# digits) and, last, the full sample's residual in place of the response; the
# callers turn the results back. A replicate whose pivots are too small for
# full accuracy gets status 1, and the caller fits it by QR from its rows.

# Least squares on sums over units: pooled, between and fixed-effects models.
# C[g, ] holds unit g's crossproducts of the q columns (the upper triangle by
# column). With time effects (na > 0) the kernel also removes, in every
# replicate, the weighted means of the groups a (rows sa[h] to sa[h + 1] - 1 of
# the data, whose q columns are the columns of Z) and, with nb > 0, the effects
# of the groups b[i]: units and periods, the smaller number in b, or periods
# alone in a. The effects of b solve a system in as many unknowns as b has
# groups; in a balanced panel (bal = 1) its solution is a mean. u[i] is row i's
# unit. One row per replicate: q - 1 coefficients and the status.
aw_panel_sum_kernel <- function(C, q, Z, na, sa, nb, b, u, bal, B) {
  G <- nrow(C)
  K <- q - 1L
  out <- matrix(0, B, q)
  S <- matrix(0, q, q)
  cnt <- numeric(G)
  cf <- numeric(K)
  s <- numeric(q)
  m1 <- max(nb, 1L)
  Nb <- numeric(m1)
  Sb <- matrix(0, q, m1)
  Sbb <- matrix(0, m1, m1)
  for (r in seq_len(B)) {
    idx <- sample.int(G, replace = TRUE)
    for (g in seq_len(G)) cnt[g] <- 0
    for (g in seq_len(G)) cnt[idx[g]] <- cnt[idx[g]] + 1
    sc <- drop(cnt %*% C)
    l <- 0L
    for (j in seq_len(q)) for (i in seq_len(j)) {
      l <- l + 1L
      S[i, j] <- sc[l]
    }
    if (na > 0L) {
      for (j in seq_len(nb)) {
        Nb[j] <- 0
        for (l in seq_len(q)) Sb[l, j] <- 0
        if (bal == 0L) for (l in seq_len(nb)) Sbb[l, j] <- 0
      }
      for (h in seq_len(na)) {
        i1 <- sa[h]
        i2 <- sa[h + 1L] - 1L
        v <- 0
        for (l in seq_len(q)) s[l] <- 0
        for (i in i1:i2) {
          w <- cnt[u[i]]
          if (w > 0) {
            v <- v + w
            for (l in seq_len(q)) s[l] <- s[l] + w * Z[l, i]
          }
        }
        if (v == 0) next
        for (j in seq_len(q)) {
          f <- s[j] / v
          for (i in seq_len(j)) S[i, j] <- S[i, j] - s[i] * f
        }
        if (nb > 0L) {
          for (l in seq_len(q)) s[l] <- s[l] / v
          for (i in i1:i2) {
            w <- cnt[u[i]]
            if (w > 0) {
              j <- b[i]
              Nb[j] <- Nb[j] + w
              for (l in seq_len(q)) Sb[l, j] <- Sb[l, j] + w * (Z[l, i] - s[l])
              # Rows of a group are in the order of b, so this is the lower
              # triangle.
              if (bal == 0L) for (k in i1:i) Sbb[j, b[k]] <- Sbb[j, b[k]] - w * cnt[u[k]] / v
            }
          }
        }
      }
      if (nb > 0L && bal == 1L) {
        for (h in seq_len(nb)) if (Nb[h] > 0) for (j in seq_len(q)) {
          f <- Sb[j, h] / Nb[h]
          for (i in seq_len(j)) S[i, j] <- S[i, j] - Sb[i, h] * f
        }
      }
      if (nb > 0L && bal == 0L) {
        for (h in seq_len(nb)) Sbb[h, h] <- Sbb[h, h] + Nb[h]
        for (h in seq_len(nb)) {
          # A pivot of zero: a group that was not drawn, or the one group in
          # each connected part of the panel that the others determine.
          v <- Sbb[h, h]
          if (v <= 1e-10 * Nb[h]) next
          for (j in seq_len(q)) {
            f <- Sb[j, h] / v
            for (i in seq_len(j)) S[i, j] <- S[i, j] - Sb[i, h] * f
          }
          if (h < nb) for (k in (h + 1L):nb) {
            f <- Sbb[k, h] / v
            if (f != 0) {
              for (l in seq_len(q)) Sb[l, k] <- Sb[l, k] - f * Sb[l, h]
              for (l in (h + 1L):k) Sbb[k, l] <- Sbb[k, l] - f * Sbb[l, h]
            }
          }
        }
      }
    }
    # Gaussian elimination; the full sample's pivots are 1.
    st <- 0
    for (h in seq_len(K)) {
      v <- S[h, h]
      if (!(v > 1e-6)) {
        st <- 1
        break
      }
      for (j in (h + 1L):q) {
        f <- S[h, j] / v
        for (i in (h + 1L):j) S[i, j] <- S[i, j] - S[h, i] * f
      }
    }
    if (st == 0) for (t in seq_len(K)) {
      h <- K + 1L - t
      v <- S[h, q]
      if (h < K) for (j in (h + 1L):K) v <- v - S[h, j] * cf[j]
      cf[h] <- v / S[h, h]
      out[r, h] <- cf[h]
    }
    out[r, q] <- st
  }
  out
}

# Random effects (Swamy and Arora, 1972; unbalanced panels: Baltagi and Chang,
# 1994) and, from the same resamples, fixed effects. Three regressions per
# replicate, each an elimination on its own sums over units. Each has its own
# basis, in which the full sample's crossproduct is the identity, and its own
# residual as the response, all residuals on one scale:
#   1. the within regression, W1[g, ] for its k1 columns and the residual, gives
#      the error variance s2e;
#   2. the between regression on the units' means, weighted by the numbers of
#      rows Tg, W2[g, ] with k2 columns, gives the variance of the unit effects
#        s2u = (RSS - (G - k2) s2e) / (N - tr(A^-1 sum_g Tg A_g)),
#      A_g unit g's crossproduct and A their sum; zero when negative;
#   3. least squares on the quasi-demeaned data, k3 columns, whose crossproducts
#      are sum_g W3_g + s2e / (Tg s2u + s2e) P3_g: W3[g, ] those of the
#      deviations from the unit's means, P3[g, ] those of the means times Tg.
# One row per replicate: the k1 within coefficients, the k3 random-effects ones,
# s2e, s2u and the status.
aw_panel_re_kernel <- function(W1, W2, W3, P3, Tg, k1, k2, k3, B) {
  G <- nrow(W1)
  m <- max(max(k1, k2), k3) + 1L
  out <- matrix(0, B, k1 + k3 + 3L)
  S <- matrix(0, m, m)
  Q <- matrix(0, m, m)
  cnt <- numeric(G)
  wg <- numeric(G)
  sp <- numeric(ncol(W3))
  sq <- numeric(ncol(W2))
  d0 <- numeric(m)
  cf <- numeric(m)
  for (r in seq_len(B)) {
    idx <- sample.int(G, replace = TRUE)
    for (g in seq_len(G)) cnt[g] <- 0
    for (g in seq_len(G)) cnt[idx[g]] <- cnt[idx[g]] + 1
    N <- 0
    for (g in seq_len(G)) N <- N + cnt[g] * Tg[g]
    s2e <- 0
    s2u <- 0
    st <- 0
    for (step in 1:3) {
      k <- k1
      if (step == 1L) sp <- drop(cnt %*% W1)
      if (step == 2L) {
        k <- k2
        sp <- drop(cnt %*% W2)
        for (g in seq_len(G)) wg[g] <- cnt[g] * Tg[g]
        sq <- drop(wg %*% W2)
      }
      if (step == 3L) {
        k <- k3
        for (g in seq_len(G)) wg[g] <- cnt[g] * (s2e / (Tg[g] * s2u + s2e))
        sp <- drop(cnt %*% W3)
        sp <- sp + drop(wg %*% P3)
      }
      q <- k + 1L
      l <- 0L
      for (j in seq_len(q)) for (i in seq_len(j)) {
        l <- l + 1L
        S[i, j] <- sp[l]
        if (step == 2L) {
          Q[i, j] <- sq[l]
          Q[j, i] <- sq[l]
        }
      }
      for (j in seq_len(q)) d0[j] <- S[j, j]
      tr <- 0
      for (h in seq_len(k)) {
        v <- S[h, h]
        f <- d0[h]
        if (f < 1) f <- 1
        if (!(v > 1e-6 * f)) {
          st <- 1
          break
        }
        if (step == 2L) tr <- tr + Q[h, h] / v
        for (j in (h + 1L):q) {
          f <- S[h, j] / v
          for (i in (h + 1L):j) S[i, j] <- S[i, j] - S[h, i] * f
          if (step == 2L) {
            for (i in seq_len(q)) Q[j, i] <- Q[j, i] - f * Q[h, i]
            for (i in seq_len(q)) Q[i, j] <- Q[i, j] - f * Q[i, h]
          }
        }
      }
      if (st != 0) break
      if (step == 1L) {
        v <- N - G - k
        if (v < 1) {
          st <- 1
          break
        }
        s2e <- S[q, q] / v
        if (!(s2e > 1e-10)) {
          st <- 1
          break
        }
      }
      if (step == 2L) {
        if (!(N - tr > 1e-8 * N)) {
          st <- 1
          break
        }
        s2u <- (S[q, q] - (G - k) * s2e) / (N - tr)
        if (s2u < 0) s2u <- 0
      }
      if (step != 2L) for (t in seq_len(k)) {
        h <- q - t
        v <- S[h, q]
        if (h < k) for (j in (h + 1L):k) v <- v - S[h, j] * cf[j]
        cf[h] <- v / S[h, h]
        if (step == 1L) out[r, h] <- cf[h]
        if (step == 3L) out[r, k1 + h] <- cf[h]
      }
    }
    out[r, k1 + k3 + 1L] <- s2e
    out[r, k1 + k3 + 2L] <- s2u
    out[r, k1 + k3 + 3L] <- st
  }
  out
}

# The kernel for a job that takes GNU R about `secs` seconds. Building native
# code takes 10 to 15 seconds, once per computer, so small jobs run in GNU R,
# with identical results, unless the native code came with the package or was built
# before.
aw_panel_unit <- function(which, secs) {
  kernel <- if (which == "sum") aw_panel_sum_kernel else aw_panel_re_kernel
  slot <- paste0("panel_", which)
  if (is.null(aw_state[[slot]])) {
    name <- paste0("aw_panel_", which)
    if (secs < 5 && is.null(aw_ready_unit(name))) return(kernel)
    aw_state[[slot]] <- aw_compile(kernel, name = name)
  }
  aw_state[[slot]]
}

# ---- Data ------------------------------------------------------------------

# lag(), lead() and diff() for a formula: within each unit and by the value of
# the time index, so that a gap gives NA instead of the previous row. An index
# that is not a number (a date, a quarter's name) counts in steps of the periods
# found in the data.
aw_panel_shift_env <- function(parent, u, tv) {
  key <- paste(u, tv)
  shift <- function(x, k) {
    if (NROW(x) != length(u) || NCOL(x) != 1L) {
      stop("lag(), lead() and diff() in the formula need a variable with one value per row of the data.", call. = FALSE)
    }
    if (!is.numeric(k) || !length(k) || anyNA(k)) stop("the number of periods in lag(), lead() or diff() must be a number.", call. = FALSE)
    one <- function(i) x[match(paste(u, tv - i), key)]
    if (length(k) == 1L) return(one(k))
    number(x)
    out <- vapply(k, function(i) as.numeric(one(i)), numeric(length(u)))
    colnames(out) <- as.character(k)
    out
  }
  number <- function(x) if (!is.numeric(x) && !is.logical(x)) stop("diff(), and lag() or lead() over several periods, need a numeric variable.", call. = FALSE)
  env <- new.env(parent = parent)
  env$lag <- function(x, k = 1L) shift(x, k)
  env$lead <- function(x, k = 1L) shift(x, -k)
  env$diff <- function(x, lag = 1L) {
    number(x)
    as.numeric(x) - shift(x, lag)
  }
  env
}

# Stops for what a formula may hold but these models cannot use, where going on
# would give wrong numbers without a word.
aw_panel_check_formula <- function(formula) {
  if (!inherits(formula, "formula") || length(formula) != 3L) stop("formula must be a formula with a response, such as y ~ x.", call. = FALSE)
  # A bar between terms; within a function, as in I(a | b), it is a logical or.
  bar <- function(e) {
    if (!is.call(e) || !is.name(e[[1L]])) return(FALSE)
    op <- as.character(e[[1L]])
    op == "|" || (op %in% c("+", "-", "*", "/", ":", "^", "%in%", "(") && any(vapply(as.list(e)[-1L], bar, NA)))
  }
  if (bar(formula[[3L]])) {
    stop("a bar in the formula is not covered, neither for instrumental variables (y ~ x | z) nor for the random effects of lme4 (1 | firm): ",
         "the units are named in index.", call. = FALSE)
  }
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (is.call(e[[1L]]) && identical(e[[1L]][[1L]], as.name("::")) && as.character(e[[1L]][[3L]]) %in% c("lag", "lead", "diff")) {
      stop("write ", as.character(e[[1L]][[3L]]), "() without the package's name: another package's version does not know the units.", call. = FALSE)
    }
    for (a in as.list(e)) if (!missing(a)) walk(a)
  }
  walk(formula[[3L]])
  walk(formula[[2L]])
}

# The panel's data: response y and design matrix X (complete rows only), the
# units' and periods' codes u and t (1, 2, ...; units in the order of their
# first row, periods sorted), their labels, and which rows of the data were
# used.
aw_panel_data <- function(formula, data, index = NULL) {
  aw_panel_check_formula(formula)
  if (!is.data.frame(data)) stop("data must be a data frame.", call. = FALSE)
  if (inherits(data, "pdata.frame")) {
    # A plm::pdata.frame() carries its index as an attribute.
    ix <- attr(data, "index")
    if (is.null(index)) index <- names(ix)[1:2]
    rn <- attr(data, "row.names")
    cols <- lapply(unclass(data), function(v) {
      attr(v, "index") <- NULL
      class(v) <- setdiff(class(v), "pseries")
      if (is.object(v) || !identical(class(unclass(v)), class(v))) v else unclass(v)
    })
    for (k in setdiff(names(ix), names(cols))) cols[[k]] <- ix[[k]]
    data <- structure(cols, row.names = rn, class = "data.frame")
  }
  if (!identical(class(data), "data.frame")) data <- as.data.frame(data)
  if (is.null(index)) index <- names(data)[1:2]
  if (!is.character(index) || !length(index) %in% 1:2 || anyNA(index) || !all(index %in% names(data))) {
    stop("index must name the columns of the data with the units and the periods, such as c(\"firm\", \"year\").", call. = FALSE)
  }
  id <- data[[index[1L]]]
  if (anyNA(id)) stop("the units' column ", index[1L], " has missing values.", call. = FALSE)
  id <- as.character(id)
  ids <- unique(id)
  u <- match(id, ids)
  if (length(index) == 1L) {
    tm <- stats::ave(seq_along(u), u, FUN = seq_along)
    index <- c(index, "row within unit")
  } else {
    tm <- data[[index[2L]]]
  }
  if (anyNA(tm)) stop("the periods' column ", index[2L], " has missing values.", call. = FALSE)
  # A factor or text whose labels are numbers counts as numbers.
  if (is.factor(tm) || is.character(tm)) {
    num <- suppressWarnings(as.numeric(as.character(tm)))
    if (!anyNA(num)) tm <- num
  }
  if (is.numeric(tm) && !all(is.finite(tm))) stop("the periods' column ", index[2L], " has infinite values.", call. = FALSE)
  times <- if (is.factor(tm)) factor(levels(tm)[levels(tm) %in% tm], levels(tm)) else sort(unique(tm), method = "radix")
  t <- match(tm, times)
  twice <- anyDuplicated(cbind(u, t))
  if (twice) {
    stop("unit ", id[twice], " has more than one row for period ", format(tm[twice]),
         ": each pair of ", index[1L], " and ", index[2L], " may occur once.", call. = FALSE)
  }
  # zoo's months and quarters are fractions of a year: 1 is their next one.
  tv <- if (inherits(tm, "yearmon")) round(12 * as.numeric(tm)) else if (inherits(tm, "yearqtr")) round(4 * as.numeric(tm)) else
    if (is.numeric(tm)) as.numeric(tm) else as.numeric(t)
  # A dot in the formula stands for the columns other than the index.
  tt <- stats::terms(formula, data = data[setdiff(names(data), index)])
  if (!is.null(attr(tt, "offset"))) stop("offset() is not covered.", call. = FALSE)
  environment(tt) <- aw_panel_shift_env(environment(formula), u, tv)
  mf <- stats::model.frame(tt, data, na.action = stats::na.omit, drop.unused.levels = TRUE)
  used <- seq_len(nrow(data))
  if (!is.null(attr(mf, "na.action"))) used <- used[-as.integer(attr(mf, "na.action"))]
  y <- stats::model.response(mf)
  if (!(is.numeric(y) || is.logical(y)) || NCOL(y) != 1L) stop("the response must be one numeric variable.", call. = FALSE)
  if (!length(used)) stop("no row of the data is complete.", call. = FALSE)
  y <- as.double(y)
  X <- stats::model.matrix(tt, mf)
  # The term of the formula that each column belongs to.
  part <- c("(Intercept)", attr(tt, "term.labels"))[attr(X, "assign") + 1L]
  X <- matrix(as.double(X), nrow(X), ncol(X), dimnames = list(NULL, colnames(X)))
  bad <- !is.finite(y) | rowSums(!is.finite(X)) > 0
  if (any(bad)) stop("infinite values in row ", rownames(data)[used[which(bad)[1L]]], " of the data (a logarithm of zero?).", call. = FALSE)
  if (!any(colnames(X) != "(Intercept)")) stop("the formula has no regressor.", call. = FALSE)
  uk <- unique(u[used])
  tk <- sort(unique(t[used]))
  list(y = y, X = X, part = part, u = match(u[used], uk), t = match(t[used], tk), units = ids[uk], times = as.character(times[tk]),
       index = index, rows = rownames(data)[used], at = used, omitted = nrow(data) - length(used))
}

# ---- Estimators ------------------------------------------------------------

# Deviations of the columns of Z from the means of the groups g (coded 1 to
# max(g)); the second pass removes the first one's rounding.
aw_panel_dev <- function(Z, g) {
  n <- tabulate(g, max(g))
  for (pass in 1:2) Z <- Z - (rowsum(Z, g, reorder = TRUE) / n)[g, , drop = FALSE]
  dimnames(Z) <- NULL
  Z
}

# Deviations from the effects of `effect`, and the number of these effects
# (their rank: in a panel that falls into parts without a common period, one
# less for each part). Two-way effects: the larger set of groups is removed by
# its means, the smaller one by solving for its effects.
aw_panel_within <- function(Z, u, t, effect) {
  if (effect != "twoways") {
    g <- if (effect == "time") t else u
    return(list(Z = aw_panel_dev(Z, g), rank = max(g)))
  }
  a <- u
  b <- t
  if (max(t) > max(u)) {
    a <- t
    b <- u
  }
  na <- max(a)
  nb <- max(b)
  if (length(u) == na * nb) {
    # Balanced: the two sets of means can be removed one after the other.
    return(list(Z = aw_panel_dev(aw_panel_dev(Z, a), b), rank = na + nb - 1L))
  }
  n <- tabulate(a, na)
  S <- diag(tabulate(b, nb), nb)
  for (block in split(seq_along(a), (a - 1L) %/% max(1L, 4000000L %/% nb))) {
    lo <- min(a[block]) - 1L
    I <- matrix(0, max(a[block]) - lo, nb)
    I[cbind(a[block] - lo, b[block])] <- 1 / sqrt(n[a[block]])
    S <- S - crossprod(I)
  }
  f <- qr(S, tol = 1e-9)
  Z <- aw_panel_dev(Z, a)
  for (pass in 1:2) {
    e <- qr.coef(f, rowsum(Z, b, reorder = TRUE))
    e[is.na(e)] <- 0
    Z <- aw_panel_dev(Z - matrix(e, nb)[b, , drop = FALSE], a)
  }
  list(Z = Z, rank = na + f$rank)
}

# Least squares by R's own QR: coefficients (NA for a column that the ones
# before it determine), the columns kept, their orthonormal basis Q and the
# inverse Ri of the triangle (X[, keep] = Q Ri^-1, so that the inverse
# crossproduct is Ri Ri'), residuals and their sum of squares.
aw_panel_ls <- function(X, y) {
  k <- ncol(X)
  n <- length(y)
  f <- if (k && n) stats::.lm.fit(X, y) else list(rank = 0L, pivot = integer(), coefficients = numeric(), residuals = y)
  r <- f$rank
  # R's QR moves only the columns it leaves out, so the others keep their order.
  at <- f$pivot[seq_len(r)]
  b <- rep(NA_real_, k)
  b[at] <- f$coefficients[seq_len(r)]
  if (r) {
    Ri <- backsolve(f$qr, diag(r), k = r)
    Q <- qr.qy(structure(f[c("qr", "rank", "qraux", "pivot")], class = "qr"), diag(1, n, r))
  } else {
    Ri <- matrix(0, 0L, 0L)
    Q <- matrix(0, n, 0L)
  }
  list(b = b, keep = at, Ri = Ri, Q = Q, e = f$residuals, rss = sum(f$residuals^2), rank = r)
}

# Whether it is clear which columns least squares leaves out: the same ones with
# a much looser and a much stricter tolerance than the 1e-7 of .lm.fit().
aw_panel_clear <- function(Z) {
  kept <- function(tol) {
    f <- qr(Z, tol = tol)
    sort(f$pivot[seq_len(f$rank)])
  }
  identical(kept(1e-4), kept(1e-10))
}

# What is left of a column of X (deviations from the means) once effects or
# units are taken out counts as rounding up to a share of the column's largest
# deviation and of the last digits of its largest value `top`.
aw_panel_cut <- function(X, top, share) share * apply(abs(X), 2L, max) + 1e-14 * top

# One estimate. `Z` and `z` are the transformed regressors kept and the
# transformed response, whose least squares fit it is. With check = TRUE the
# result also has what the bootstrap needs: `clear`, whether every decision to
# leave out a column is far from its limit, and `centred`, the fit in deviations
# from the overall means.
aw_panel_core <- function(y, X, u, t, effect, model, check = FALSE) {
  N <- length(y)
  int <- which(colnames(X) == "(Intercept)")
  g <- if (effect == "time") t else u
  n <- max(g)
  size <- tabulate(g, n)
  # With an intercept or fixed effects, the regressors and the response enter as
  # deviations from their means (shift), so that large values cost no digits;
  # the intercept is moved back at the end.
  top <- apply(abs(X), 2L, max)
  shift <- numeric(ncol(X))
  level <- 0
  if (length(int) || model == "within") {
    at <- setdiff(seq_len(ncol(X)), int)
    shift[at] <- colMeans(X[, at, drop = FALSE])
    level <- mean(y)
    X <- X - rep(shift, each = N)
    y <- y - level
  }
  clear <- TRUE
  rounding <- function(left, share) {
    cut <- aw_panel_cut(X, top, share)
    if (check && any(left > 0.01 * cut & left < 1000 * cut)) clear <<- FALSE
    left <= cut
  }
  ls <- function(Z, z) {
    if (check) clear <<- clear && aw_panel_clear(Z)
    aw_panel_ls(Z, z)
  }
  within <- function() {
    x <- X
    x[, int] <- 0
    w <- aw_panel_within(cbind(x, y), u, t, effect)
    Z <- w$Z[, seq_len(ncol(X)), drop = FALSE]
    # A regressor that does not change over time leaves nothing but rounding.
    Z[, rounding(apply(abs(Z), 2L, max), if (effect == "twoways") 1e-10 else 1e-11)] <- 0
    z <- w$Z[, ncol(X) + 1L]
    f <- ls(Z, z)
    c(f, list(Z = Z, z = z, df = N - w$rank - f$rank, rank0 = w$rank))
  }
  # The groups' means; a column that is constant between them but for rounding
  # becomes a constant.
  means <- function() {
    M <- rowsum(cbind(X, y), g, reorder = TRUE) / size
    dimnames(M) <- NULL
    for (j in which(rounding(apply(M[, k, drop = FALSE], 2L, function(v) diff(range(v))), 1e-11))) M[, j] <- mean(X[, j])
    M
  }
  k <- seq_len(ncol(X))
  extra <- NULL
  if (model == "within") {
    f <- within()
  } else if (model == "pooling") {
    f <- c(ls(X, y), list(Z = X, z = y))
    f$df <- N - f$rank
  } else if (model == "between") {
    M <- means()
    f <- c(ls(M[, k, drop = FALSE], M[, length(k) + 1L]), list(Z = M[, k, drop = FALSE], z = M[, length(k) + 1L]))
    f$df <- n - f$rank
  } else {
    w <- within()
    if (w$df < 1) stop("too few rows per unit for the error variance.", call. = FALSE)
    s2e <- w$rss / w$df
    M <- means()
    b <- ls(M[, k, drop = FALSE] * sqrt(size), M[, length(k) + 1L] * sqrt(size))
    if (n <= b$rank) {
      stop("random effects need more ", if (effect == "time") "periods" else "units", " (", n, ") than coefficients of the between regression (",
           b$rank, ").", call. = FALSE)
    }
    # The trace of the between regression's inverse crossproduct times
    # sum_g size_g^2 m_g m_g': the leverages, weighted by the sizes.
    tr <- sum(size * rowSums(b$Q^2))
    raw <- (b$rss - (n - b$rank) * s2e) / (N - tr)
    s2u <- max(raw, 0)
    theta <- 1 - sqrt(s2e / (size * s2u + s2e))
    if (!(s2e > 0)) theta[] <- if (s2u > 0) 1 else 0
    Z <- cbind(X, y) - theta[g] * M[g, , drop = FALSE]
    f <- c(ls(Z[, k, drop = FALSE], Z[, length(k) + 1L]), list(Z = Z[, k, drop = FALSE], z = Z[, length(k) + 1L]))
    f$df <- N - f$rank
    extra <- list(s2e = s2e, s2u = s2u, raw = raw, theta = theta, within = w, between = b)
  }
  if (check) {
    extra$clear <- clear
    extra$centred <- list(X = X[, f$keep, drop = FALSE], y = y, b = f$b[f$keep], Ri = f$Ri, shift = shift[f$keep], level = level)
  }
  if (model != "within" && length(int)) {
    h <- match(int, f$keep)
    if (!is.na(h)) {
      f$b[int] <- f$b[int] + level - sum(shift[f$keep] * f$b[f$keep])
      f$Ri[h, ] <- f$Ri[h, ] - colSums(shift[f$keep] * f$Ri)
    }
  }
  f$Z <- f$Z[, f$keep, drop = FALSE]
  names(f$b) <- colnames(X)
  c(f, extra)
}

# ---- aw_panel() ------------------------------------------------------------

#' Panel models: fixed effects, random effects, between and pooled
#'
#' Linear models for data that follow the same units (firms, hospitals,
#' countries) over several periods. The arguments are named as in
#' `plm::plm()`, and the estimates, standard errors, variance components and
#' test statistics agree with `plm` 2.6-7 within 1e-9 (ADR-0017). Balanced and
#' unbalanced panels are covered. The bootstrap over units ([aw_boot_panel()])
#' is compiled.
#'
#' * `"within"`: fixed effects. Every unit has its own intercept, so only
#'   changes over time within a unit count, and anything about the unit that
#'   does not change cannot bias the estimate. Regressors that do not change
#'   over time have no estimate and are listed in `dropped`.
#' * `"random"`: random effects, for unit effects that are unrelated to the
#'   regressors. The variance components follow Swamy and Arora (1972), for
#'   unbalanced panels in the form of Baltagi and Chang (1994). A negative
#'   variance of the unit effects is set to zero, which gives the pooled
#'   estimate; the printed result says so.
#' * `"between"`: least squares on the units' means.
#' * `"pooling"`: least squares on all rows.
#'
#' `effect = "time"` gives the periods the role of the units, and `"twoways"`
#' has effects for both (fixed effects only). For random effects of the units
#' together with period effects, the usual choice, add `factor(year)` to the
#' formula.
#'
#' In the formula, `lag(x)`, `lag(x, 2)`, `lag(x, 1:3)`, `lead(x)` and
#' `diff(x)` work within each unit and by the value of the time index: a
#' missing year gives a missing value, never the value of the year before it.
#' Dates and names of periods (`"2020Q1"`) count in steps of the periods found in
#' the data: a month that is missing for every unit is no gap there. The months
#' and quarters of `zoo` (`yearmon`, `yearqtr`) count in months and quarters.
#'
#' Differences from `plm`:
#' * The index columns keep their own type in a formula: `y ~ x + year` is a
#'   linear trend, and period effects are `factor(year)`. `plm` turns the index
#'   into factors.
#' * Two rows for the same unit and period stop with a message.
#' * R-squared of random effects in unbalanced panels is the share of variation
#'   explained by the regressors. `plm`'s also counts the intercept there and
#'   changes when a constant is added to the response.
#' * Random effects leave out regressors that others determine, where `plm`
#'   stops with an error, and two-way effects leave out regressors that do not
#'   change over time, for which `plm` can report an estimate made of rounding.
#' * When a panel falls into groups of units without a common period, two-way
#'   effects count their degrees of freedom as `lm()` with dummy variables does.
#' * The Hausman tests do not compare the estimates for year dummies and other
#'   regressors that are the same for all units in a period: see [aw_hausman()].
#'
#' @param formula A formula such as `y ~ x1 + x2`.
#' @param data A data frame with one row per unit and period, in any order, or
#'   a `pdata.frame` of `plm`.
#' @param effect `"individual"` (the units), `"time"` or `"twoways"`.
#' @param model `"within"`, `"random"`, `"between"` or `"pooling"`.
#' @param index The names of the columns with the units and the periods; by
#'   default the first two columns. With one name, a unit's rows count as
#'   consecutive periods.
#' @return An object of class `aw_panel`, a list with `coefficients`, `vcov`,
#'   `residuals` (of the transformed data, in the order of the rows used),
#'   `df.residual`, `r.squared` and `adj.r.squared`, `sigma2` (the error
#'   variance of the fit), for random effects `ercomp` (the variances of the
#'   errors and of the unit effects) and `theta` (the share of the unit's mean
#'   that is subtracted, for each unit), for one-way fixed effects `fixef`
#'   (each unit's intercept), and `dropped`. `summary()` gives the table with
#'   confidence intervals; `summary(fit, vcov = aw_panel_vcov(fit))` the one
#'   with clustered standard errors.
#' @references
#' Baltagi, B. H. (2021). *Econometric analysis of panel data* (6th ed.).
#' Springer.
#'
#' Baltagi, B. H., & Chang, Y.-J. (1994). Incomplete panels: A comparative
#' study of alternative estimators for the unbalanced one-way error component
#' regression model. *Journal of Econometrics*, 62(2), 67-89.
#'
#' Swamy, P. A. V. B., & Arora, S. S. (1972). The exact finite sample
#' properties of the estimators of coefficients in the error components
#' regression models. *Econometrica*, 40(2), 261-275.
#' @seealso [aw_panel_vcov()] for clustered standard errors, [aw_panel_wild()]
#'   for few units, [aw_hausman()] and
#'   [aw_panel_tests()] to choose between the models, [aw_boot_panel()] for the
#'   bootstrap.
#' @export
#' @examples
#' # Thirty clinics over six years: do more nurses shorten the waiting time?
#' set.seed(1)
#' d <- expand.grid(year = 2015:2020, clinic = 1:30)
#' quality <- rnorm(30)[d$clinic]
#' d$nurses <- 10 + 2 * quality + rnorm(180)
#' d$wait <- 60 - 1.5 * d$nurses - 4 * quality + rnorm(180, sd = 3)
#' fe <- aw_panel(wait ~ nurses, d, index = c("clinic", "year"))
#' summary(fe, vcov = aw_panel_vcov(fe))
#' # Without the clinics' own intercepts, their quality biases the estimate
#' coef(aw_panel(wait ~ nurses, d, model = "pooling", index = c("clinic", "year")))
aw_panel <- function(formula, data, effect = c("individual", "time", "twoways"),
                     model = c("within", "random", "between", "pooling"), index = NULL) {
  effect <- match.arg(effect)
  model <- match.arg(model)
  d <- aw_panel_data(formula, data, index)
  aw_panel_fit(d, effect, model, formula, match.call())
}

# An aw_panel object from prepared data.
aw_panel_fit <- function(d, effect, model, formula, call = NULL) {
  if (effect == "twoways" && model == "random") {
    stop("random effects are covered for one set of effects. For period effects beside random unit effects, add factor(",
         d$index[2L], ") to the formula.", call. = FALSE)
  }
  if (effect == "twoways" && model == "between") stop("the between model has one set of effects: \"individual\" or \"time\".", call. = FALSE)
  if (model == "random" && !"(Intercept)" %in% colnames(d$X)) stop("random effects need the intercept: leave out \"- 1\" or \"+ 0\".", call. = FALSE)
  f <- aw_panel_core(d$y, d$X, d$u, d$t, effect, model)
  names <- colnames(d$X)[f$keep]
  slopes <- names != "(Intercept)"
  if (!any(slopes)) stop("no regressor ", if (model == "between") "differs between the units" else if (model != "within") "varies" else
    switch(effect, individual = "changes within the units over time", time = "differs between the units of a period", "is left once both sets of effects are removed"), ".", call. = FALSE)
  if (f$df < 1) stop("no degrees of freedom are left: ", length(f$z), " observations for ", length(f$z) - f$df, " parameters.", call. = FALSE)
  b <- f$b[f$keep]
  s2 <- f$rss / f$df
  V <- s2 * tcrossprod(f$Ri)
  dimnames(V) <- list(names, names)
  # R-squared: the share of the transformed response's variation around its
  # intercept that the regressors explain. In an unbalanced panel the
  # quasi-demeaned intercept differs between units; plm's squared correlation
  # of response and fit counts that as explained (ADR-0017).
  nz <- length(f$z)
  one <- if (names[1L] == "(Intercept)") f$Z[, 1L] else if (model == "within") rep(1, nz)
  tss <- sum(f$z^2) - if (length(one)) sum(one * f$z)^2 / sum(one^2) else 0
  if (tss <= nz * (1e-11 * max(abs(d$y - mean(d$y))) + 1e-14 * max(abs(d$y)))^2) {
    stop("the response ", if (model == "between") "does not differ between the units" else if (model != "within") "is constant" else
      switch(effect, individual = "does not change within the units over time", time = "does not differ between the units of a period",
             "has no variation left once both sets of effects are removed"), ".", call. = FALSE)
  }
  r2 <- if (length(one)) 1 - f$rss / tss else if (diff(range(f$z)) > 0) stats::cor(f$z, f$z - f$e)^2 else NA_real_
  wald <- sum(b[slopes] * solve(V[slopes, slopes, drop = FALSE], b[slopes], tol = 0))
  stat <- if (model == "random") {
    list(name = "Chisq", value = wald, df1 = sum(slopes), df2 = NA_real_, p = stats::pchisq(wald, sum(slopes), lower.tail = FALSE))
  } else {
    list(name = "F", value = wald / sum(slopes), df1 = sum(slopes), df2 = f$df,
         p = stats::pf(wald / sum(slopes), sum(slopes), f$df, lower.tail = FALSE))
  }
  dropped <- setdiff(colnames(d$X), names)
  if (model == "within") dropped <- setdiff(dropped, "(Intercept)")
  groups <- if (effect == "time") d$times else d$units
  e <- f$e
  names(e) <- if (model == "between") groups else d$rows
  out <- list(call = call, formula = formula, model = model, effect = effect, coefficients = b, vcov = V, residuals = e,
              df.residual = f$df, nobs = nz, deviance = f$rss, sigma2 = s2, r.squared = r2,
              adj.r.squared = 1 - (1 - r2) * (nz - 1) / f$df, statistic = stat, dropped = dropped,
              units = length(d$units), periods = length(d$times), balanced = length(d$y) == length(d$units) * length(d$times))
  if (model == "random") {
    out$ercomp <- c(idios = f$s2e, effect = f$s2u)
    out$theta <- stats::setNames(f$theta, groups)
    out$negative <- f$raw < 0
  }
  if (model == "within" && effect != "twoways") {
    g <- if (effect == "time") d$t else d$u
    y0 <- d$y - drop(d$X[, f$keep, drop = FALSE] %*% b)
    out$fixef <- stats::setNames(drop(rowsum(y0, g, reorder = TRUE)) / tabulate(g), groups)
  }
  out$data <- d
  out$design <- list(Q = f$Q, Ri = f$Ri)
  class(out) <- "aw_panel"
  out
}

aw_panel_title <- function(x) {
  what <- c(within = "Fixed effects (within)", random = "Random effects (Swamy-Arora)", between = "Between", pooling = "Pooled least squares")[[x$model]]
  eff <- c(individual = paste("effects of", x$data$index[1L]), time = paste("effects of", x$data$index[2L]),
           twoways = paste("effects of", x$data$index[1L], "and", x$data$index[2L]))[[x$effect]]
  paste0(what, if (x$model != "pooling") paste0(", ", eff))
}

aw_panel_header <- function(x) {
  cat(aw_panel_title(x), "\n", sep = "")
  cat(paste(deparse(x$formula, width.cutoff = 200L), collapse = " "), "\n", sep = "")
  cat(x$units, " units (", x$data$index[1L], "), ", x$periods, " periods (", x$data$index[2L], "), ", length(x$data$y), " rows, ",
      if (x$balanced) "balanced" else "unbalanced", if (x$data$omitted) paste0("; ", x$data$omitted, " rows with missing values left out"),
      "\n", sep = "")
  if (length(x$dropped)) {
    cat("Without an estimate (", if (x$model == "within") "absorbed by the fixed effects or ", "determined by the other regressors): ",
        paste(x$dropped, collapse = ", "), "\n", sep = "")
  }
}

#' @export
print.aw_panel <- function(x, digits = 4, ...) {
  aw_panel_header(x)
  cat("\n")
  print(x$coefficients, digits = digits)
  invisible(x)
}

#' @importFrom stats vcov
#' @export
vcov.aw_panel <- function(object, ...) object$vcov

#' @importFrom stats nobs
#' @export
nobs.aw_panel <- function(object, ...) object$nobs

#' @export
summary.aw_panel <- function(object, vcov = NULL, level = 0.95, ...) {
  V <- vcov
  if (is.function(V)) V <- V(object)
  if (inherits(V, "aw_boot_panel")) V <- vcov.aw_boot_panel(V)
  if (is.null(V)) V <- object$vcov
  b <- object$coefficients
  if (!is.matrix(V) || !identical(dim(V), rep(length(b), 2L))) stop("vcov must be a covariance matrix of the ", length(b), " coefficients, or a function that returns one.", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) stop("level must be a number between 0 and 1.", call. = FALSE)
  # Clustered standard errors rest on the number of clusters.
  g <- attr(V, "clusters")
  df <- if (!is.null(g)) g - 1 else if (object$model == "random") Inf else object$df.residual
  v <- diag(V)
  se <- sqrt(ifelse(v > 0, v, NA_real_))
  z <- b / se
  half <- stats::qt((1 + level) / 2, df) * se
  tab <- cbind(b, se, z, 2 * stats::pt(abs(z), df, lower.tail = FALSE), b - half, b + half)
  lab <- if (is.finite(df)) "t" else "z"
  pc <- paste0(format(100 * c((1 - level) / 2, (1 + level) / 2), trim = TRUE), "%")
  dimnames(tab) <- list(names(b), c("Estimate", "Std. Error", paste(lab, "value"), paste0("Pr(>|", lab, "|)"), pc))
  structure(list(fit = object, coefficients = tab, df = df, se = attr(V, "label"), level = level), class = "summary.aw_panel")
}

#' @export
print.summary.aw_panel <- function(x, digits = 4, ...) {
  f <- x$fit
  aw_panel_header(f)
  cat("Standard errors: ", if (is.null(x$se)) "classical (equal variances, independent errors)" else x$se,
      if (is.finite(x$df)) paste0("; t distribution with ", x$df, " degrees of freedom"), "\n\n", sep = "")
  tab <- x$coefficients
  p <- format.pval(tab[, 4L], digits = max(1L, digits - 1L), eps = 1e-4)
  out <- cbind(format(tab[, 1:2, drop = FALSE], digits = digits), format(round(tab[, 3L], 2L), nsmall = 2L), p,
               format(tab[, 5:6, drop = FALSE], digits = digits))
  dimnames(out) <- dimnames(tab)
  print(out, quote = FALSE, right = TRUE)
  cat("\nR-squared ", format(f$r.squared, digits = digits), " (adjusted ", format(f$adj.r.squared, digits = digits), "), ",
      if (f$model == "within") switch(f$effect, individual = "of the changes within units; ", time = "of the differences within periods; ", "without both sets of effects; ") else
        if (f$model == "random") "of the quasi-demeaned data; ",
      "error variance ", format(f$sigma2, digits = digits), "\n", sep = "")
  if (f$model == "random") {
    v <- f$ercomp
    cat("Variances: errors ", format(v[[1L]], digits = digits), ", ", if (f$effect == "time") "period" else "unit", " effects ",
        format(v[[2L]], digits = digits), " (share ", format(v[[2L]] / sum(v), digits = 2), "); theta ",
        paste(unique(format(range(f$theta), digits = 3)), collapse = " to "), "\n", sep = "")
    if (f$negative) cat("The estimated variance of the effects was negative and set to 0: this is the pooled estimate.\n")
  }
  invisible(x)
}

#' @importFrom stats confint
#' @export
confint.aw_panel <- function(object, parm, level = 0.95, vcov = NULL, ...) {
  out <- summary.aw_panel(object, vcov = vcov, level = level)$coefficients[, 5:6, drop = FALSE]
  if (missing(parm)) out else out[parm, , drop = FALSE]
}

# ---- Robust covariance -----------------------------------------------------

#' Clustered standard errors for panel models
#'
#' The covariance matrix of the coefficients when the errors of a unit are
#' related over time, have unequal variances, or both; the classical standard
#' errors are then usually too small. Agrees with `plm`'s `vcovHC()`, `vcovDC()` and
#' `vcovSCC()` within 1e-9.
#'
#' * `cluster = "group"`: errors may be related within a unit in any way
#'   (Arellano, 1987). The usual choice for panels with many units.
#' * `cluster = "time"`: errors may be related between units in the same
#'   period. With `maxlag` above 0 also over that many periods, with declining
#'   weights: the covariance of Driscoll and Kraay (1998), for long panels
#'   (`floor(periods^(1/4))` is a common choice of `maxlag`).
#' * `cluster = "both"`: both at once (Cameron, Gelbach and Miller, 2011). With
#'   few clusters this estimate can be negative; the function then warns and
#'   the summary shows no standard error.
#'
#' These covariances rest on a large number of clusters. With fewer than about
#' 30 units they are too small, whatever the correction: use [aw_panel_wild()].
#'
#' @param x A model of [aw_panel()].
#' @param cluster `"group"`, `"time"` or `"both"`. A between model has one row
#'   per unit, each its own cluster: its default gives standard errors that
#'   allow unequal variances.
#' @param type The correction for small samples, named as in `plm`. `"sss"`, the
#'   default, is `G / (G - 1) * (N - 1) / (N - K)` for `G` clusters, `N` rows and
#'   `K` coefficients, as in Stata's `regress`; `"HC0"` has none and is `plm`'s
#'   default; `"HC1"` is `N / (N - K)`; `"HC2"`, `"HC3"` and `"HC4"` scale each
#'   residual by its leverage.
#' @param maxlag For `cluster = "time"`, the number of periods over which
#'   errors may be related.
#' @return A covariance matrix, for `summary(x, vcov = )`, which then uses the t
#'   distribution with one degree of freedom less than the number of clusters
#'   (the smaller number for `"both"`).
#' @references
#' Arellano, M. (1987). Computing robust standard errors for within-groups
#' estimators. *Oxford Bulletin of Economics and Statistics*, 49(4), 431-434.
#'
#' Cameron, A. C., Gelbach, J. B., & Miller, D. L. (2011). Robust inference with
#' multiway clustering. *Journal of Business & Economic Statistics*, 29(2),
#' 238-249.
#'
#' Driscoll, J. C., & Kraay, A. C. (1998). Consistent covariance matrix
#' estimation with spatially dependent panel data. *Review of Economics and
#' Statistics*, 80(4), 549-560.
#' @export
#' @examples
#' set.seed(1)
#' d <- expand.grid(year = 1:8, firm = 1:40)
#' d$x <- rnorm(320) + rnorm(40)[d$firm]
#' d$y <- d$x + rnorm(40)[d$firm] + as.vector(replicate(40, arima.sim(list(ar = 0.7), 8)))
#' fe <- aw_panel(y ~ x, d, index = c("firm", "year"))
#' summary(fe, vcov = aw_panel_vcov(fe))
#' summary(fe, vcov = aw_panel_vcov(fe, cluster = "both"))
aw_panel_vcov <- function(x, cluster = c("group", "time", "both"), type = c("sss", "HC0", "HC1", "HC2", "HC3", "HC4"), maxlag = 0L) {
  if (!inherits(x, "aw_panel")) stop("x must be a model of aw_panel().", call. = FALSE)
  # The between model has one row per unit (or period), each its own cluster.
  own <- if (x$model == "between") if (x$effect == "time") "time" else "group"
  cluster <- if (missing(cluster) && !is.null(own)) own else match.arg(cluster)
  type <- match.arg(type)
  if (!is.numeric(maxlag) || length(maxlag) != 1L || is.na(maxlag) || maxlag < 0 || maxlag != round(maxlag)) stop("maxlag must be a whole number of periods.", call. = FALSE)
  if (maxlag > 0 && cluster != "time") stop("maxlag needs cluster = \"time\".", call. = FALSE)
  if (!is.null(own)) {
    if (cluster != own || maxlag > 0) {
      stop("the between model has one row per ", if (own == "time") "period" else "unit", ": use cluster = \"", own, "\" without lags.", call. = FALSE)
    }
    gu <- gt <- seq_len(x$nobs)
  } else {
    gu <- x$data$u
    gt <- x$data$t
  }
  if (min(if (cluster != "time") max(gu), if (cluster != "group") max(gt)) < 2) stop("clustered standard errors need at least two clusters.", call. = FALSE)
  V <- aw_panel_meat(x$design$Q, x$design$Ri, x$residuals, gu, gt, cluster, type, as.integer(maxlag))
  dimnames(V) <- dimnames(x$vcov)
  if (any(low <- diag(V) <= 0)) {
    # Two-way clustering subtracts one matrix from the sum of two others.
    warning("no standard error for ", paste(rownames(V)[low], collapse = ", "), ": the estimated variance is not positive",
            if (cluster == "both") ", which happens with few clusters. Use cluster = \"group\" or \"time\"" else " (a fit without error?)", ".", call. = FALSE)
  }
  G <- c(group = max(gu), time = max(gt), both = min(max(gu), max(gt)))[[cluster]]
  attr(V, "clusters") <- G
  attr(V, "label") <- paste0(if (maxlag > 0) paste0("Driscoll-Kraay, ", maxlag, " lags") else
    paste("clustered by", switch(cluster, group = x$data$index[1L], time = x$data$index[2L], both = paste(x$data$index, collapse = " and "))),
    " (", type, ", ", if (cluster == "both") paste(max(gu), "and", max(gt)) else G, " clusters)")
  V
}

aw_panel_meat <- function(Q, Ri, e, gu, gt, cluster, type, maxlag = 0L) {
  N <- nrow(Q)
  K <- ncol(Q)
  if (type %in% c("HC2", "HC3", "HC4")) {
    h <- rowSums(Q^2)
    if (any(h > 1 - 1e-10)) stop("a row determines a coefficient alone, so type \"", type, "\" is not defined: use \"sss\".", call. = FALSE)
    e <- e / (1 - h)^(switch(type, HC2 = 1, HC3 = 2, HC4 = pmin(4, h / mean(h))) / 2)
  }
  # The scores' sums by cluster, with the correction for that many clusters.
  part <- function(g) {
    G <- max(g)
    S <- rowsum(Q * e, g, reorder = TRUE)
    switch(type, sss = sqrt(G / (G - 1) * (N - 1) / (N - K)), HC1 = sqrt(N / (N - K)), 1) * S
  }
  M <- if (cluster == "time") matrix(0, K, K) else crossprod(part(gu))
  if (cluster != "group") {
    S <- part(gt)
    M <- M + crossprod(S)
    n <- nrow(S)
    for (l in seq_len(min(maxlag, n - 1L))) {
      L <- crossprod(S[-seq_len(l), , drop = FALSE], S[seq_len(n - l), , drop = FALSE])
      M <- M + (1 - l / (maxlag + 1)) * (L + t(L))
    }
  }
  if (cluster == "both") M <- M - crossprod(part(seq_len(N)))
  V <- Ri %*% M %*% t(Ri)
  (V + t(V)) / 2
}

# ---- Tests -----------------------------------------------------------------

#' The Hausman test: fixed or random effects?
#'
#' Tests whether the random-effects estimates differ from the fixed-effects
#' ones by more than chance. A small p-value speaks against random effects: the
#' unit effects are related to the regressors, and the fixed-effects estimates
#' are the ones to report.
#'
#' * `method = "chisq"`: Hausman's (1978) statistic, as in `plm::phtest()`. It
#'   assumes independent errors of equal variance. In small samples the
#'   difference of the two covariance matrices may not be positive definite;
#'   the statistic then has no chi-squared distribution and can be negative.
#'   The function warns and gives no p-value (`plm` 2.6-7 reports the absolute
#'   value and its p-value).
#' * `method = "aux"`: the regression form (Wooldridge, 2010, section 10.7.3)
#'   with the clustered covariance of [aw_panel_vcov()], valid when the errors
#'   of a unit are related or have unequal variances. The one to report.
#' * `method = "boot"`: Hausman's statistic with the covariance of the
#'   difference taken from `B` resamples of the units, compiled.
#'
#' All three compare only the regressors that differ between units. The others
#' stay in both models but say nothing about the units' effects:
#' * Regressors that are the same for all units in a period, such as year dummies
#'   or a trend. Counting them gives the test the wrong degrees of freedom
#'   (Wooldridge, 2010, section 10.7.3). `plm::phtest()` counts them; with year
#'   dummies its classical statistic is often undefined, and in unbalanced
#'   panels its regression form rejects random effects far too often when they
#'   are right (ADR-0017). When there are fewer than two rows per period on
#'   average, as with dates of visits, the data cannot show which regressors
#'   these are, and they are compared.
#' * Regressors with the same mean in every unit, such as deviations from the
#'   unit's mean: both models give them the same estimate.
#'
#' For a model with effects of the periods (`effect = "time"`) units and periods
#' change places.
#'
#' @param x A model of [aw_panel()] (any of them): both models are estimated on
#'   its formula and rows.
#' @param method `"chisq"`, `"aux"` or `"boot"`.
#' @param type For `"aux"`, the correction in [aw_panel_vcov()], or
#'   `"classical"` for the usual covariance.
#' @param B For `"boot"`, the number of resamples.
#' @return An object of class `htest`, with the two sets of `estimates` compared
#'   and in `left.out` the names of the regressors that were not.
#' @references
#' Hausman, J. A. (1978). Specification tests in econometrics. *Econometrica*,
#' 46(6), 1251-1271.
#'
#' Wooldridge, J. M. (2010). *Econometric analysis of cross section and panel
#' data* (2nd ed.). MIT Press.
#' @export
#' @examples
#' set.seed(1)
#' d <- expand.grid(year = 1:6, firm = 1:50)
#' a <- rnorm(50)[d$firm]
#' d$x <- a + rnorm(300)
#' d$y <- d$x + a + rnorm(300)
#' fe <- aw_panel(y ~ x + factor(year), d, index = c("firm", "year"))
#' aw_hausman(fe)
#' aw_hausman(fe, method = "aux")
aw_hausman <- function(x, method = c("chisq", "aux", "boot"), type = c("sss", "HC0", "HC1", "HC2", "HC3", "HC4", "classical"), B = 1000L) {
  if (!inherits(x, "aw_panel")) stop("x must be a model of aw_panel().", call. = FALSE)
  method <- match.arg(method)
  type <- match.arg(type)
  if (x$effect == "twoways") {
    stop("the test compares models with one set of effects: add factor(", x$data$index[2L], ") to the formula instead of effect = \"twoways\".", call. = FALSE)
  }
  d <- x$data
  if (!"(Intercept)" %in% colnames(d$X)) stop("random effects need the intercept: leave out \"- 1\" or \"+ 0\".", call. = FALSE)
  re <- aw_panel_core(d$y, d$X, d$u, d$t, x$effect, "random")
  fe <- re$within
  if (fe$rank < 1L) stop("no regressor has a fixed-effects estimate, so there is nothing to compare.", call. = FALSE)
  lost <- setdiff(fe$keep, re$keep)
  if (length(lost)) {
    stop("random effects leave out ", paste(colnames(d$X)[lost], collapse = ", "),
         ", which fixed effects keep, so the two models are not the same. Leave a regressor out of the formula.", call. = FALSE)
  }
  # What the test can compare: regressors that differ within the periods, and
  # whose deviations from the units' means add something to the quasi-demeaned
  # regression. When the means of a regressor do not differ, both models have
  # the same estimate.
  g <- if (x$effect == "time") d$t else d$u
  k <- fe$keep[aw_panel_differs(d$X[, fe$keep, drop = FALSE], if (x$effect == "time") d$u else d$t)]
  f <- aw_panel_ls(cbind(re$Z, fe$Z[, k, drop = FALSE]), re$z)
  add <- which(f$keep > ncol(re$Z))
  k <- k[f$keep[add] - ncol(re$Z)]
  K <- length(k)
  if (!K) {
    stop("no regressor differs between the ", if (x$effect == "time") "periods" else "units", " in a way that the test can compare.", call. = FALSE)
  }
  at <- match(k, fe$keep)
  D <- fe$b[k] - re$b[k]
  est <- cbind(fixed = fe$b[k], random = re$b[k], difference = D)
  rownames(est) <- colnames(d$X)[k]
  title <- "Hausman test: fixed against random effects"
  if (method == "chisq") {
    V <- fe$rss / fe$df * tcrossprod(fe$Ri[at, , drop = FALSE]) - re$rss / re$df * tcrossprod(re$Ri[match(k, re$keep), , drop = FALSE])
    s <- sqrt(fe$rss / fe$df * rowSums(fe$Ri[at, , drop = FALSE]^2))
    ev <- eigen(V / outer(s, s), symmetric = TRUE, only.values = TRUE)$values
    stat <- tryCatch(sum(D * solve(V, D, tol = 0)), error = function(e) NA_real_)
    ok <- min(ev) > 1e-12
    p <- if (ok) stats::pchisq(stat, K, lower.tail = FALSE) else NA_real_
    if (!ok) {
      warning("the difference of the two covariance matrices is not positive definite, so Hausman's statistic is not defined here. ",
              "Use method = \"aux\".", call. = FALSE)
    }
  } else if (method == "aux") {
    # A Wald test of the coefficients of these deviations.
    V <- if (type == "classical") f$rss / (length(re$z) - f$rank) * tcrossprod(f$Ri) else aw_panel_meat(f$Q, f$Ri, f$e, g, g, "group", type)
    stat <- aw_panel_wald(f$b[f$keep][add], V[add, add, drop = FALSE])
    if (is.na(stat)) stop("too few units carry these regressors for a clustered test. Use fewer regressors or type = \"classical\".", call. = FALSE)
    p <- stats::pchisq(stat, K, lower.tail = FALSE)
    title <- paste0(title, ", regression form (", if (type == "classical") "classical covariance" else paste0("clustered, ", type), ")")
  } else {
    if (x$effect == "time") stop("method = \"boot\" resamples units and needs effect = \"individual\".", call. = FALSE)
    if (x$model != "random") x <- aw_panel_fit(d, x$effect, "random", x$formula)
    r <- aw_panel_resample(x, aw_panel_count(B, 2L, "B"), both = TRUE)
    G <- r$within[, at, drop = FALSE] - r$coef[, match(k, re$keep), drop = FALSE]
    G <- G[stats::complete.cases(G), , drop = FALSE]
    if (nrow(G) <= K) stop("too few usable resamples (", nrow(G), ").", call. = FALSE)
    stat <- aw_panel_wald(D, stats::cov(G))
    if (is.na(stat)) stop("too few units carry these regressors for a bootstrap test. Use fewer regressors or method = \"chisq\".", call. = FALSE)
    p <- stats::pchisq(stat, K, lower.tail = FALSE)
    title <- paste0(title, ", bootstrap over units (", nrow(G), " resamples)")
  }
  structure(list(statistic = c(chisq = stat), parameter = c(df = K), p.value = p, method = title,
                 alternative = "the random-effects estimates are inconsistent",
                 data.name = paste(deparse(x$formula, width.cutoff = 200L), collapse = " "), estimates = est,
                 left.out = colnames(d$X)[setdiff(fe$keep, k)]), class = "htest")
}

# The statistic b' V^-1 b, NA when V is not positive definite.
aw_panel_wald <- function(b, V) {
  s <- sqrt(pmax(diag(V), 0))
  if (!all(s > 0) || min(eigen(V / outer(s, s), symmetric = TRUE, only.values = TRUE)$values) <= 1e-12) return(NA_real_)
  sum(b * solve(V, b, tol = 0))
}

# Whether each column of X differs within the groups g. With fewer than two rows
# per group on average the data cannot show it, and every column counts.
aw_panel_differs <- function(X, g) {
  if (length(g) < 2L * max(g)) return(rep(TRUE, ncol(X)))
  top <- apply(abs(X), 2L, max)
  X <- X - rep(colMeans(X), each = nrow(X))
  apply(abs(aw_panel_dev(X, g)), 2L, max) > aw_panel_cut(X, top, 1e-11)
}

#' Which panel model? The usual tests in one table
#'
#' The tests that studies report to choose between pooled least squares, random
#' and fixed effects, all on the same rows: the F test and the Breusch-Pagan
#' test of whether units differ at all, and the Hausman test in its classical
#' and its clustered form.
#'
#' Read the table from the top. When the first two p-values are small, units
#' differ, and pooled least squares is not enough. The Hausman test then speaks
#' for fixed effects (small p) or gives no reason against random effects (large
#' p). A large p-value is no proof that the unit effects are unrelated to the
#' regressors, so the choice also rests on what the study knows about them.
#' The Breusch-Pagan test also gives a small p-value when the errors of a unit
#' are *negatively* related, which is no sign of random effects; the printed
#' table says so when it happens.
#' Prefer the clustered form: the classical one assumes independent errors of
#' equal variance.
#'
#' @param x A model of [aw_panel()] (any of them, with `effect` `"individual"`
#'   or `"time"`).
#' @return A data frame of class `aw_panel_tests` with one row per test:
#'   `statistic`, `df1`, `df2` and `p.value`.
#' @references
#' Baltagi, B. H., & Li, Q. (1990). A Lagrange multiplier test for the error
#' components model with incomplete panels. *Econometric Reviews*, 9(1),
#' 103-107.
#'
#' Breusch, T. S., & Pagan, A. R. (1980). The Lagrange multiplier test and its
#' applications to model specification in econometrics. *Review of Economic
#' Studies*, 47(1), 239-253.
#' @seealso [aw_hausman()]
#' @export
#' @examples
#' set.seed(1)
#' d <- expand.grid(year = 1:6, firm = 1:50)
#' a <- rnorm(50)[d$firm]
#' d$x <- a + rnorm(300)
#' d$y <- d$x + a + rnorm(300)
#' aw_panel_tests(aw_panel(y ~ x, d, index = c("firm", "year")))
aw_panel_tests <- function(x) {
  if (!inherits(x, "aw_panel")) stop("x must be a model of aw_panel().", call. = FALSE)
  if (x$effect == "twoways") {
    stop("the tests compare models with one set of effects: add factor(", x$data$index[2L], ") to the formula instead of effect = \"twoways\".", call. = FALSE)
  }
  d <- x$data
  g <- if (x$effect == "time") d$t else d$u
  size <- tabulate(g)
  if (length(size) < 2L) stop("the tests compare ", if (x$effect == "time") "periods" else "units", ", and the data have only one.", call. = FALSE)
  N <- length(d$y)
  po <- aw_panel_core(d$y, d$X, d$u, d$t, x$effect, "pooling")
  fe <- aw_panel_core(d$y, d$X, d$u, d$t, x$effect, "within")
  if (fe$df < 1) stop("no degrees of freedom are left for fixed effects.", call. = FALSE)
  # A test that these data do not allow leaves its row empty and says why.
  note <- NULL
  df1 <- po$df - fe$df
  Fs <- if (df1 > 0) (po$rss - fe$rss) / df1 / (fe$rss / fe$df) else NA_real_
  # The Lagrange multiplier test for unbalanced panels (Baltagi and Li, 1990),
  # for balanced ones that of Breusch and Pagan.
  a1 <- 1 - sum(rowsum(po$e, g)^2) / po$rss
  lm <- if (df1 > 0) N^2 / 2 * a1^2 / (sum(size^2) - N) else NA_real_
  if (df1 < 1) {
    note <- "No F and no Breusch-Pagan test: the regressors already contain the effects."
  } else if (a1 > 0 && stats::pchisq(lm, 1, lower.tail = FALSE) < 0.1) {
    # The test squares its statistic, so it also rejects for the wrong sign.
    note <- paste0("The Breusch-Pagan test is two-sided. Here the errors of one ", if (x$effect == "time") "period" else "unit",
                   " are negatively related, which does not speak for random effects.")
  }
  why <- character()
  hausman <- function(method, name) {
    tryCatch(withCallingHandlers(aw_hausman(x, method), warning = function(w) {
      note <<- c(note, "The classical Hausman statistic is not defined for these data: the difference of the two covariance matrices is not positive definite.")
      invokeRestart("muffleWarning")
    }), error = function(e) {
      why[name] <<- conditionMessage(e)
      list(statistic = NA_real_, parameter = NA_real_, p.value = NA_real_)
    })
  }
  h <- hausman("chisq", "classical")
  hc <- hausman("aux", "clustered")
  note <- c(note, if (length(unique(why)) == 1L && length(why) == 2L) paste("No Hausman test:", why[[1L]]) else
    if (length(why)) paste0("No ", names(why), " Hausman test: ", why))
  done <- if ("clustered" %in% names(why)) h else hc
  n <- length(done$left.out)
  if (n) {
    note <- c(note, paste0("The Hausman tests compare only the regressors that differ between ", if (x$effect == "time") "periods" else "units", ": ",
                           done$parameter, " of ", done$parameter + n, "."))
  }
  out <- data.frame(statistic = c(Fs, lm, h$statistic, hc$statistic), df1 = c(df1, 1, h$parameter, hc$parameter),
                    df2 = c(fe$df, NA, NA, NA),
                    p.value = c(if (df1 > 0) stats::pf(Fs, df1, fe$df, lower.tail = FALSE) else NA_real_, stats::pchisq(lm, 1, lower.tail = FALSE), h$p.value, hc$p.value),
                    row.names = c("F test", "Breusch-Pagan", "Hausman, classical", "Hausman, clustered"))
  structure(out, class = c("aw_panel_tests", "data.frame"), note = note, formula = x$formula, effect = d$index[if (x$effect == "time") 2L else 1L])
}

#' @export
print.aw_panel_tests <- function(x, digits = 4, ...) {
  cat("Panel tests, effects of ", attr(x, "effect"), ": ", paste(deparse(attr(x, "formula"), width.cutoff = 200L), collapse = " "), "\n\n", sep = "")
  none <- is.na(x$statistic)
  tab <- data.frame(statistic = ifelse(none, "", format(x$statistic, digits = digits)),
                    df = ifelse(none, "", ifelse(is.na(x$df2), x$df1, paste0(x$df1, ", ", x$df2))),
                    p = ifelse(none, "", ifelse(is.na(x$p.value), "undefined", format.pval(x$p.value, digits = 3, eps = 1e-4))),
                    "a small p speaks for" = c("fixed effects over pooled", "random effects over pooled", "fixed over random effects", "fixed over random effects"),
                    row.names = row.names(x), check.names = FALSE)
  print(tab)
  if (!is.null(attr(x, "note"))) cat("", attr(x, "note"), sep = "\n")
  invisible(x)
}

# ---- Bootstrap -------------------------------------------------------------

aw_panel_count <- function(v, least, what) {
  if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < least) stop(what, " must be a number of at least ", least, ".", call. = FALSE)
  as.integer(v)
}

# The upper triangle, by column, of each group's crossproducts of the columns
# of Z: one row per group.
aw_panel_cross <- function(Z, g) {
  out <- do.call(cbind, lapply(seq_len(ncol(Z)), function(j) rowsum(Z[, seq_len(j), drop = FALSE] * Z[, j], g, reorder = TRUE)))
  dimnames(out) <- NULL
  out
}

# The residuals' root mean square; stops when they are only rounding, because
# then there is nothing to resample.
aw_panel_errors <- function(x) {
  s <- sqrt(x$deviance / x$nobs)
  y <- x$data$y
  if (!(s > 1e-9 * max(abs(y - mean(y))) && s > 1e-14 * max(abs(y)))) stop("the model fits the data without error, so there is nothing to resample.", call. = FALSE)
  s
}

# B resamples of the units: the coefficients of x's model in `coef` and, for
# random effects with both = TRUE, the fixed-effects ones in `within`. Rows of a
# resample without a unique solution are NA.
aw_panel_resample <- function(x, B, both = FALSE) {
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) set.seed(NULL)
  seed0 <- get(".Random.seed", envir = globalenv())
  d <- x$data
  G <- length(d$units)
  keep <- match(names(x$coefficients), colnames(d$X))
  b0 <- unname(x$coefficients)
  s <- aw_panel_errors(x)
  f <- aw_panel_core(d$y, d$X, d$u, d$t, x$effect, x$model, check = TRUE)
  w <- NULL
  if (x$model == "random") {
    ce <- f$centred
    w1 <- f$within
    p <- length(keep)
    size <- tabulate(d$u, G)
    # The columns that quasi-demeaning turns into the basis, and the residual.
    Z <- cbind(ce$X %*% ce$Ri, (ce$y - drop(ce$X %*% ce$b)) / s)
    dimnames(Z) <- NULL
    M <- rowsum(Z, d$u, reorder = TRUE) / size
    unit <- aw_panel_unit("re", B * (2e-4 + 3e-7 * G + 5e-6 * p^3))
    res <- unit(aw_panel_cross(cbind(w1$Q, w1$e / s), d$u), aw_panel_cross(cbind(f$between$Q, f$between$e / s), seq_len(G)),
                aw_panel_cross(aw_panel_dev(Z, d$u), d$u), aw_panel_cross(M * sqrt(size), seq_len(G)),
                as.double(size), w1$rank, f$between$rank, p, B)
    st <- res[, ncol(res)]
    cf <- t(ce$b + s * ce$Ri %*% t(res[, w1$rank + seq_len(p), drop = FALSE]))
    cf[, 1L] <- cf[, 1L] + ce$level - drop(cf %*% ce$shift)
    if (both) w <- t(w1$b[w1$keep] + s * w1$Ri %*% t(res[, seq_len(w1$rank), drop = FALSE]))
  } else {
    Ri <- f$Ri
    K <- ncol(Ri)
    q <- K + 1L
    Z <- cbind(f$Q, f$e / s)
    dimnames(Z) <- NULL
    u <- if (x$model == "between") seq_len(G) else d$u
    C <- aw_panel_cross(Z, u)
    timed <- x$model == "within" && x$effect != "individual"
    # Which effects to remove in every resample: the periods, or units and
    # periods, the more numerous ones by their means.
    a <- d$t
    b <- d$u
    if (x$effect == "twoways" && G >= max(d$t)) {
      a <- d$u
      b <- d$t
    }
    if (timed) {
      r <- order(a, b)
      na <- max(a)
      nb <- if (x$effect == "twoways") max(b) else 0L
      secs <- B * 4e-7 * (length(a) * q * (if (nb) 2 else 1) + if (nb && !x$balanced) sum(as.numeric(tabulate(a))^2) + nb^3 / 3 else 0)
      unit <- aw_panel_unit("sum", secs)
      res <- unit(C, q, t(Z[r, , drop = FALSE]), na, as.integer(c(1L, 1L + cumsum(tabulate(a)))), nb, b[r], d$u[r], as.integer(x$balanced), B)
    } else {
      unit <- aw_panel_unit("sum", B * (1e-4 + 3e-7 * G + 5e-7 * K^3))
      res <- unit(C, q, matrix(0, q, 2L), 0L, c(1L, 1L), 0L, c(1L, 1L), c(1L, 1L), 1L, B)
    }
    st <- res[, q]
    cf <- t(b0 + s * Ri %*% t(res[, seq_len(K), drop = FALSE]))
  }
  # From their rows, by QR: resamples whose sums are too close to singular, and
  # all of them when the full sample leaves open which regressors have an
  # estimate.
  if (!f$clear) st[] <- 1
  if (any(st != 0)) {
    seed1 <- get(".Random.seed", envir = globalenv())
    assign(".Random.seed", seed0, envir = globalenv())
    on.exit(assign(".Random.seed", seed1, envir = globalenv()))
    rows <- split(seq_along(d$u), d$u)
    for (r in seq_len(max(which(st != 0)))) {
      idx <- sample.int(G, replace = TRUE)
      if (st[r] == 0) next
      at <- unlist(rows[idx], use.names = FALSE)
      tt <- d$t[at]
      h <- tryCatch(aw_panel_core(d$y[at], d$X[at, , drop = FALSE], rep(seq_len(G), lengths(rows[idx])), match(tt, sort(unique(tt))), x$effect, x$model),
                    error = function(e) NULL)
      ok <- !is.null(h) && identical(h$keep, keep) && h$df > 0
      cf[r, ] <- if (ok) h$b[keep] else NA_real_
      if (!is.null(w)) w[r, ] <- if (ok && identical(h$within$keep, w1$keep)) h$within$b[w1$keep] else NA_real_
    }
  }
  colnames(cf) <- names(x$coefficients)
  list(coef = cf, within = w)
}

#' Bootstrap a panel model over its units, compiled
#'
#' Draws whole units with replacement, each with all its periods, and estimates
#' the model of [aw_panel()] on every resample: random effects with their
#' variance components, two-way fixed effects with their period effects. The
#' standard errors allow any relation between the errors of a unit, like those
#' of [aw_panel_vcov()], and also carry the uncertainty of the variance
#' components, which the usual random-effects standard errors leave out.
#'
#' A resample is `sample.int(G, replace = TRUE)`, for the units in the order of
#' their first row in the data, so [set.seed()] before the call reproduces the
#' result. A unit drawn twice counts as two units. For the same resamples the
#' coefficients are those of `plm::plm()` within 1e-9. The kernel works on sums
#' over each unit instead of its rows (only period effects need the rows), which
#' is why thousands of resamples take a moment. A resample in which a coefficient has no estimate
#' (a dummy variable whose units were not drawn) is left out, and the result
#' says how many.
#'
#' The bootstrap resamples units, so it needs enough of them: with fewer than
#' about 30, its standard errors are too small, as clustered ones are. For few
#' units there is [aw_panel_wild()].
#'
#' @param x A model of [aw_panel()] with `effect = "individual"`, or a
#'   fixed-effects model with `"twoways"` or `"time"`.
#' @param B The number of resamples.
#' @param level The confidence level of the percentile intervals.
#' @return An object of class `aw_boot_panel`, a list with `estimate`, `se`,
#'   `conf.int`, `replicates` (one row per resample) and `failed` (the number of
#'   resamples left out). `summary(x, vcov = )` accepts it.
#' @references
#' Cameron, A. C., Gelbach, J. B., & Miller, D. L. (2008). Bootstrap-based
#' improvements for inference with clustered errors. *Review of Economics and
#' Statistics*, 90(3), 414-427.
#' @export
#' @examples
#' set.seed(1)
#' d <- expand.grid(year = 1:6, firm = 1:50)
#' d$x <- rnorm(300) + rnorm(50)[d$firm]
#' d$y <- d$x + rnorm(50)[d$firm] + rnorm(300)
#' re <- aw_panel(y ~ x, d, model = "random", index = c("firm", "year"))
#' set.seed(2)
#' aw_boot_panel(re, B = 500)
aw_boot_panel <- function(x, B = 1000L, level = 0.95) {
  if (!inherits(x, "aw_panel")) stop("x must be a model of aw_panel().", call. = FALSE)
  if (x$effect == "time" && x$model %in% c("random", "between")) {
    stop("the bootstrap resamples units, which changes the periods' own means: use effect = \"individual\", with factor(", x$data$index[2L],
         ") in the formula for period effects.", call. = FALSE)
  }
  B <- aw_panel_count(B, 2L, "B")
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) stop("level must be a number between 0 and 1.", call. = FALSE)
  r <- aw_panel_resample(x, B)$coef
  ok <- stats::complete.cases(r)
  if (sum(ok) < 2L) stop("no coefficient estimate in ", sum(!ok), " of ", B, " resamples: too few units carry a regressor.", call. = FALSE)
  q <- c((1 - level) / 2, (1 + level) / 2)
  ci <- t(apply(r[ok, , drop = FALSE], 2L, stats::quantile, probs = q, names = FALSE, type = 7))
  dimnames(ci) <- list(colnames(r), paste0(format(100 * q, trim = TRUE), "%"))
  structure(list(estimate = x$coefficients, se = apply(r[ok, , drop = FALSE], 2L, stats::sd), conf.int = ci, replicates = r,
                 failed = sum(!ok), units = length(x$data$units), title = aw_panel_title(x), formula = x$formula), class = "aw_boot_panel")
}

#' @export
vcov.aw_boot_panel <- function(object, ...) {
  r <- object$replicates[stats::complete.cases(object$replicates), , drop = FALSE]
  structure(stats::cov(r), clusters = object$units, label = paste0("bootstrap over ", object$units, " units (", nrow(r), " resamples)"))
}

#' @export
print.aw_boot_panel <- function(x, digits = 4, ...) {
  cat(x$title, "\n", paste(deparse(x$formula, width.cutoff = 200L), collapse = " "), "\n", sep = "")
  cat("Bootstrap over ", x$units, " units, ", nrow(x$replicates), " resamples",
      if (x$failed) paste0(" (", x$failed, " left out: a coefficient had no estimate)"), "\n\n", sep = "")
  print(cbind(Estimate = x$estimate, "Std. Error" = x$se, x$conf.int), digits = digits)
  invisible(x)
}
