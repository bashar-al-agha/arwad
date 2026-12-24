# Data envelopment analysis (DEA): aw_dea() and aw_boot_dea(), with the
# arguments and results of Benchmarking::dea() and dea.boot() 0.33. The
# programs come from the literature; the conventions and the bootstrap's
# order of random numbers from Benchmarking's help pages and outputs
# (ADR-0016); its source was not read.

# The compiled kernel of aw_dea() and aw_boot_dea(): one linear program for
# each unit (row of X and Y) against the reference units (rows of Xr and Yr),
# for every column of mult. The envelopment programs of Charnes, Cooper and
# Rhodes (1978) and Banker, Charnes and Cooper (1984) are solved in one form,
#   min th  subject to  sum_j l_j x_j <= th x_o,  sum_j l_j y_j >= y_o,  l >= 0,
# with sum_j l_j free (rts 1, crs), = c (2, vrs), <= c (3, drs) or >= c (4,
# irs), where c = 1 for input orientation (ori 1). For output orientation
# (ori 2) c = th: dividing "max phi: sum l x <= x_o, sum l y >= phi y_o" by phi
# gives this form with th = 1 / phi and l / phi in place of l.
# mult[j, b] multiplies the reference unit j's inputs (ori 1) or outputs
# (ori 2) in replicate b: 1 for a plain analysis, the smoothed bootstrap's
# factors otherwise.
#
# Method: a dual simplex method with an explicit inverse of the k x k basis
# (k = m + s rows, one more unless crs). A unit enters its program only
# through th's column and the right-hand side, so the multipliers of a basis
# that is optimal for one unit satisfy, up to a positive factor, the dual
# constraints of every other unit of the replicate and bound its th from
# below. Each unit starts from the known basis with the largest bound, often
# its optimum already; the first one starts from the slacks, with th basic in
# the row of an input that no reference unit has below zero, where every
# reduced cost is >= 0. Every step prices all reference units with one matrix
# product. At the end the basis is inverted again from the data, its solution
# refined once and all reduced costs computed anew; should one be negative,
# primal steps follow. For each unit, rows are divided by its own amounts and
# columns by the sum of their absolute entries.
#
# No answer is returned without a proof, computed from the data: for an
# optimum, weights that satisfy every row and multipliers that no reference
# unit undercuts and that give the same th; for an infeasible program, a
# combination of its rows that no weights can satisfy, and no reference unit
# that serves the unit alone. Rounding is allowed for as a change of the
# amounts: the answer is exact for amounts within 1.1e-9 of those given (mostly
# 1e-11), which therefore count as equal.
#
# Returns, for full = 0, an nrow(X) x ncol(mult) matrix of th; for full = 1
# (first column of mult only) th, then the reference units' weights l_j, then
# the k rows' slacks in the data's units, with the sum of the input and output
# slacks maximised at the optimal th (second stage), then the k rows'
# multipliers. An infeasible program gives th = -1, one without a proof -2.
aw_dea_kernel <- function(X, Y, Xr, Yr, mult, rts, ori, full) {
  K <- nrow(X)
  N <- nrow(Xr)
  m <- ncol(X)
  s <- ncol(Y)
  ms <- m + s
  k <- ms
  if (rts != 1L) k <- k + 1L
  # The variables: the weights 1, ..., N, then th, then the k rows' slacks.
  # fix is the slack of the equation sum_j l_j = c, which must be zero.
  th <- N + 1L
  fix <- 0L
  if (rts == 2L) fix <- th + k
  sg <- 1
  if (rts == 4L) sg <- -1
  R <- ncol(mult)
  if (full == 1L) R <- 1L
  width <- R
  if (full == 1L) width <- 1L + N + k + k
  out <- matrix(0, K, width)
  # P: the reference units, by row. B, cb: the basis, by column, scaled, and
  # the columns' scales; Bi its inverse. fb, fd: the known optimal bases (by
  # column) and their multipliers (by row).
  P <- matrix(0, N, k)
  B <- matrix(0, k, k)
  M <- matrix(0, k, k)
  Bi <- matrix(0, k, k)
  cb <- numeric(k)
  fb <- matrix(0L, k, K)
  fd <- matrix(0, K, k)
  gr <- numeric(k)
  rr <- numeric(k)
  g <- numeric(k)
  rhs <- numeric(k)
  sc <- numeric(k)
  top <- numeric(k)
  own <- numeric(k)
  xB <- numeric(k)
  w <- numeric(k)
  e <- numeric(k)
  a1 <- numeric(k)
  a2 <- numeric(k)
  d <- numeric(N)
  u <- numeric(N)
  near <- numeric(k)
  bas <- integer(k)
  pos <- integer(N + 1L + k)
  low <- integer(k)
  free <- integer(k)
  for (rep in seq_len(R)) {
    # The reference units as rows of the programs (outputs with a minus sign).
    for (j in seq_len(N)) {
      v <- mult[j, rep]
      for (i in seq_len(m)) P[j, i] <- if (ori == 1L) Xr[j, i] * v else Xr[j, i]
      for (i in seq_len(s)) P[j, m + i] <- if (ori == 2L) -Yr[j, i] * v else -Yr[j, i]
      if (rts != 1L) P[j, k] <- sg
    }
    nf <- 0L
    for (i in seq_len(k)) {
      v <- 0
      low[i] <- 1L
      for (j in seq_len(N)) {
        if (abs(P[j, i]) > v) v <- abs(P[j, i])
        if (P[j, i] < 0) low[i] <- 0L
      }
      top[i] <- v
    }
    for (h in seq_len(K)) for (l in seq_len(k)) fd[h, l] <- 0
    for (o in seq_len(K)) {
      # The unit's program, sum_j P[j, i] l_j - gr[i] th + slack = rr[i], and
      # its scaled form, with g and rhs in place of gr and rr.
      r0 <- 0L
      for (i in seq_len(m)) {
        v <- X[o, i]
        gr[i] <- v
        rr[i] <- 0
        sc[i] <- if (v != 0) 1 / abs(v) else if (top[i] > 0) 1 / top[i] else 1
        g[i] <- if (v > 0) 1 else if (v < 0) -1 else 0
        rhs[i] <- 0
        if (r0 == 0L && v > 0 && low[i] == 1L) r0 <- i
      }
      for (i in seq_len(s)) {
        v <- Y[o, i]
        gr[m + i] <- 0
        rr[m + i] <- -v
        sc[m + i] <- if (v != 0) 1 / abs(v) else if (top[m + i] > 0) 1 / top[m + i] else 1
        g[m + i] <- 0
        rhs[m + i] <- if (v > 0) -1 else if (v < 0) 1 else 0
      }
      if (rts != 1L) {
        gr[k] <- if (ori == 2L) sg else 0
        rr[k] <- if (ori == 1L) sg else 0
        sc[k] <- 1
        g[k] <- gr[k]
        rhs[k] <- rr[k]
      }
      # A reference unit that uses an input (nobody's is below zero) of which
      # the unit has none cannot have a weight: pos = -1 leaves it out.
      ban <- 0L
      for (i in seq_len(ms)) if (gr[i] == 0 && rr[i] == 0 && low[i] == 1L && top[i] > 0) {
        ban <- 1L
        for (j in seq_len(N)) if (P[j, i] > 0) pos[j] <- -1L
      }
      # The known basis with the largest bound on this unit's th.
      f0 <- 0L
      if (nf > 0L) {
        h1 <- drop(fd %*% gr)
        h2 <- drop(fd %*% rr)
        best <- -1e300
        for (h in seq_len(nf)) if (h1[h] < 0) if (h2[h] > -best * h1[h]) {
          p <- 0L
          if (ban == 1L) for (l in seq_len(k)) if (fb[l, h] <= N) if (pos[fb[l, h]] < 0L) p <- 1L
          if (p == 0L) {
            best <- -h2[h] / h1[h]
            f0 <- h
          }
        }
      }
      start <- if (f0 > 0L) 1L else 2L
      st <- 0L
      pt <- 0L
      it <- 0L
      done <- 0L
      bad <- 0L
      care <- 0L
      fresh <- 0L
      need <- 0L
      while (st == 0L) {
        if (bad == 1L) {
          # No reliable answer this way: once more from the slacks, then none.
          for (i in seq_len(k)) pos[bas[i]] <- 0L
          if (done == 1L) st <- 3L
          done <- 1L
          bad <- 0L
          care <- 1L
          start <- 2L
          it <- 0L
          next
        }
        if (start > 0L) {
          if (start == 2L && r0 == 0L) {
            st <- 3L
            break
          }
          for (i in seq_len(k)) bas[i] <- if (start == 1L) fb[i, f0] else if (i == r0) th else th + i
          for (i in seq_len(k)) {
            j <- bas[i]
            pos[j] <- i
            v <- 1
            if (j == th) {
              pt <- i
              for (l in seq_len(k)) B[l, i] <- -g[l]
            } else if (j > th) for (l in seq_len(k)) B[l, i] <- if (j == th + l) 1 else 0
            else {
              v <- 0
              for (l in seq_len(k)) v <- v + abs(P[j, l]) * sc[l]
              for (l in seq_len(k)) B[l, i] <- P[j, l] * sc[l] / v
            }
            cb[i] <- v
          }
          start <- 0L
          need <- 1L
        }
        if (need == 1L) {
          # Invert the basis (Gauss-Jordan with scaled rows and row exchanges),
          # refine its row of th (with care, all rows) and the solution once and
          # price all reference units. Refined entries that are only rounding of
          # their own terms become zero.
          for (l in seq_len(k)) {
            v <- 0
            for (i in seq_len(k)) if (abs(B[l, i]) > v) v <- abs(B[l, i])
            if (v == 0) v <- 1
            for (i in seq_len(k)) {
              M[l, i] <- B[l, i] / v
              Bi[l, i] <- if (l == i) 1 / v else 0
            }
          }
          for (i in seq_len(k)) {
            p <- i
            for (l in i:k) if (abs(M[l, i]) > abs(M[p, i])) p <- l
            if (abs(M[p, i]) < 1e-14) {
              bad <- 1L
              break
            }
            if (p != i) for (l in seq_len(k)) {
              v <- M[i, l]
              M[i, l] <- M[p, l]
              M[p, l] <- v
              v <- Bi[i, l]
              Bi[i, l] <- Bi[p, l]
              Bi[p, l] <- v
            }
            v <- M[i, i]
            for (l in seq_len(k)) {
              M[i, l] <- M[i, l] / v
              Bi[i, l] <- Bi[i, l] / v
            }
            for (p in seq_len(k)) if (p != i) {
              v <- M[p, i]
              if (v != 0) for (l in seq_len(k)) {
                M[p, l] <- M[p, l] - v * M[i, l]
                Bi[p, l] <- Bi[p, l] - v * Bi[i, l]
              }
            }
          }
          if (bad == 1L) next
          for (i in seq_len(k)) if (i == pt || care == 1L) {
            for (l in seq_len(k)) {
              v <- if (l == i) 1 else 0
              part <- v
              for (p in seq_len(k)) {
                al <- Bi[i, p] * B[p, l]
                v <- v - al
                part <- part + abs(al)
              }
              e[l] <- v
              own[l] <- part
            }
            for (l in seq_len(k)) {
              v <- Bi[i, l]
              part <- abs(v)
              for (p in seq_len(k)) {
                v <- v + e[p] * Bi[p, l]
                part <- part + own[p] * abs(Bi[p, l])
              }
              w[l] <- if (abs(v) > 1e-14 * part) v else 0
              if (full == 1L && i == pt) near[l] <- part
            }
            for (l in seq_len(k)) Bi[i, l] <- w[l]
          }
          for (i in seq_len(k)) {
            v <- 0
            for (l in seq_len(k)) v <- v + Bi[i, l] * rhs[l]
            xB[i] <- v
          }
          for (l in seq_len(k)) {
            v <- rhs[l]
            for (i in seq_len(k)) v <- v - B[l, i] * xB[i]
            e[l] <- v
          }
          for (i in seq_len(k)) {
            v <- 0
            for (l in seq_len(k)) v <- v + Bi[i, l] * e[l]
            xB[i] <- xB[i] + v
          }
          # The multiplier of a row with a basic slack is zero.
          for (l in seq_len(k)) a2[l] <- if (pos[th + l] > 0L) 0 else -Bi[pt, l] * sc[l]
          d <- drop(P %*% a2)
          need <- 0L
          fresh <- 1L
        }
        # The leaving row: the largest violation relative to the length of the
        # inverse's row (after 200 steps, against cycling, the lowest
        # variable). A violation counts when it changes some row by more than
        # 1e-11 of the unit's own amount there (own) and is not rounding of its
        # own terms. th is free and stays.
        for (l in seq_len(k)) {
          v <- abs(g[l] * xB[pt]) + abs(rhs[l])
          own[l] <- if (v > 0) v else 1
        }
        lv <- 0L
        q <- 0L
        worst <- 0
        miss <- 0
        for (i in seq_len(k)) if (i != pt) {
          v <- -xB[i]
          if (bas[i] == fix && v < 0) v <- -v
          if (v > 0) {
            al <- 0
            size <- 0
            part <- 0
            for (l in seq_len(k)) {
              al <- al + Bi[i, l] * Bi[i, l]
              size <- size + abs(Bi[i, l] * rhs[l])
              if (abs(B[l, i]) > part * own[l]) part <- abs(B[l, i]) / own[l]
            }
            if (v * part > 1e-11 && v > 1e-14 * size) {
              part <- if (v > 1e-12 * size) v * part else 0
              v <- v * v / al
              if (lv == 0L || (it < 200L && v > worst) || (it >= 200L && bas[i] < bas[lv])) {
                worst <- v
                lv <- i
                miss <- part
              }
            }
          }
        }
        step <- 0
        if (lv > 0L) {
          # Dual step. The entering column has the smallest ratio of reduced
          # cost to pivot and, among near ties, the largest pivot (after 200
          # steps the first column). A pivot must be more than rounding of its
          # own terms; when the first pass finds none, the second one, with a
          # fresh inverse and all its rows refined, takes smaller ones.
          dn <- if (bas[lv] == fix && xB[lv] > 0) 1 else -1
          big <- 1
          for (l in seq_len(k)) {
            v <- Bi[lv, l]
            if (abs(v) > big) big <- abs(v)
            a1[l] <- v * sc[l] * dn
          }
          u <- drop(P %*% a1)
          tie <- 1e-12
          if (xB[pt] > 0 && xB[pt] < abs(xB[lv])) tie <- 1e-12 * xB[pt] / abs(xB[lv])
          best <- 1e300
          for (pass in 1:2) if (q == 0L && (pass == 1L || (fresh == 1L && care == 1L))) {
            lim <- if (pass == 1L) 1e-9 else 1e-14
            bal <- 0
            for (j in seq_len(N)) if (u[j] > 0) {
              v <- if (d[j] > 0) d[j] / u[j] else 0
              if (v < best + tie) if (pos[j] == 0L) {
                al <- 0
                size <- 0
                for (l in seq_len(k)) {
                  al <- al + abs(P[j, l]) * sc[l]
                  size <- size + abs(P[j, l] * a1[l])
                }
                al <- u[j] / al
                if (u[j] > lim * size) if (v < best - tie || (it < 200L && al > bal) || (it >= 200L && v < best)) {
                  best <- v
                  bal <- al
                  q <- j
                }
              }
            }
            for (l in seq_len(k)) if (pos[th + l] == 0L && th + l != fix) {
              al <- Bi[lv, l] * dn
              if (al > (if (pass == 1L) lim * big else 0)) {
                v <- if (Bi[pt, l] < 0) -Bi[pt, l] / al else 0
                if (v < best - tie || (it < 200L && v < best + tie && al > bal) || (it >= 200L && v < best)) {
                  best <- v
                  bal <- al
                  q <- th + l
                }
              }
            }
          }
          if (q == 0L) {
            if (miss <= 1e-9) xB[lv] <- 0 else if (fresh == 0L || care == 0L) {
              care <- 1L
              need <- 1L
            } else {
              # No column can repair this row, so the program is infeasible, if
              # the row holds in the data's units: it must not involve th or
              # the other basic units, and its right-hand side must be positive.
              st <- 2L
              v <- 0
              al <- 0
              size <- 0
              part <- 0
              for (l in seq_len(k)) {
                v <- v + gr[l] * a1[l]
                al <- al + abs(gr[l] * a1[l])
                size <- size + rr[l] * a1[l]
                part <- part + abs(rr[l] * a1[l])
              }
              if (abs(v) > 1e-10 * al || size <= 1e-12 * part) bad <- 1L
              for (i in seq_len(k)) if (i != lv && bas[i] <= N) {
                size <- 0
                for (l in seq_len(k)) size <- size + abs(P[bas[i], l] * a1[l])
                if (abs(u[bas[i]]) > 1e-10 * size) bad <- 1L
              }
              # A reference unit that serves this one alone is a solution, so a
              # unit that is among them always has one.
              for (j in seq_len(N)) if (bad == 0L && pos[j] >= 0L) {
                p <- 1L
                for (l in seq_len(ms)) {
                  if (l <= m) {
                    if (ori == 2L && P[j, l] > gr[l]) p <- 0L
                  } else if (ori == 1L) {
                    if (P[j, l] > rr[l]) p <- 0L
                  } else if (rr[l] < 0 && P[j, l] >= 0) p <- 0L
                }
                if (p == 1L) bad <- 1L
              }
              if (bad == 1L) st <- 0L
            }
            next
          }
          step <- best
        } else if (fresh == 0L) {
          need <- 1L
          next
        } else {
          # Primal step: the most negative reduced cost. The weights of any
          # solution, multiplied by size, add up to at most (m + 1) th, so that
          # reduced costs above -1e-11 size leave th as it is.
          best <- 0
          for (l in seq_len(k)) if (pos[th + l] == 0L && th + l != fix && a2[l] < 0) if (-Bi[pt, l] < best) {
            best <- -Bi[pt, l]
            q <- th + l
          }
          for (j in seq_len(N)) if (d[j] < 0) {
            al <- 0
            part <- 0
            size <- 0
            if (rts == 2L || rts == 3L) size <- if (ori == 1L) abs(xB[pt]) else 1
            for (l in seq_len(k)) {
              v <- abs(P[j, l]) * sc[l]
              al <- al + v
              part <- part + abs(P[j, l] * a2[l])
              if (l <= m) if (low[l] == 1L && gr[l] > 0) size <- size + v
            }
            if (pos[j] < 0L) {
              if (d[j] < -1e-11 * size) ban <- 2L
            } else if (d[j] < -1e-11 * size && d[j] < -1e-13 * part) {
              if (pos[j] > 0L) bad <- 1L else if (d[j] < best * al) {
                best <- d[j] / al
                q <- j
              }
            } else if (size > 0 && d[j] < -1e-6 * size) bad <- 1L
          }
          if (q == 0L) {
            # The proof, in the data's units: the weights satisfy every row and
            # the multipliers give the same th.
            for (l in seq_len(k)) {
              v <- -gr[l] * xB[pt] - rr[l]
              size <- abs(gr[l] * xB[pt]) + abs(rr[l])
              part <- 0
              for (i in seq_len(k)) if (bas[i] <= N && xB[i] > 0) {
                al <- P[bas[i], l] * (xB[i] / cb[i])
                v <- v + al
                part <- part + abs(al)
              }
              if (th + l == fix) v <- abs(v)
              if (v > 1.1e-9 * size && (size > 0 || v > 1e-13 * part)) bad <- 1L
            }
            v <- 0
            al <- 0
            part <- 0
            for (l in seq_len(k)) {
              v <- v + a2[l] * gr[l]
              al <- al - a2[l] * rr[l]
              part <- part + abs(a2[l] * gr[l] * xB[pt]) + abs(a2[l] * rr[l])
            }
            size <- abs(al - v * xB[pt])
            if (v <= 0 || (size > 1e-9 * abs(al) && size > 1e-13 * part)) bad <- 1L
            if (bad == 0L) st <- 1L
            next
          }
          bad <- 0L
        }
        csq <- 1
        if (q <= N) {
          csq <- 0
          for (l in seq_len(k)) csq <- csq + abs(P[q, l]) * sc[l]
          for (l in seq_len(k)) e[l] <- P[q, l] * sc[l] / csq
        } else for (l in seq_len(k)) e[l] <- if (q == th + l) 1 else 0
        for (i in seq_len(k)) {
          v <- 0
          for (l in seq_len(k)) v <- v + Bi[i, l] * e[l]
          w[i] <- v
        }
        if (lv > 0L) d <- d - step * u else {
          # The first basic variable to reach zero leaves; th cannot, as an
          # input that nobody has below zero bounds it.
          need <- 1L
          best <- 1e300
          bal <- 0
          for (i in seq_len(k)) if (i != pt) {
            v <- w[i]
            if (bas[i] == fix && v < 0) v <- -v
            part <- 0
            for (l in seq_len(k)) part <- part + abs(Bi[i, l] * e[l])
            if (v > 1e-12 * part) {
              al <- if (xB[i] > 0) xB[i] / v else 0
              if (al < best * (1 - 1e-12) || (al <= best * (1 + 1e-12) && v > bal)) {
                best <- al
                bal <- v
                lv <- i
              }
            }
          }
        }
        it <- it + 1L
        if (lv == 0L || it > 1000L) {
          bad <- 1L
          next
        }
        v <- xB[lv] / w[lv]
        for (i in seq_len(k)) if (i != lv) xB[i] <- xB[i] - v * w[i]
        xB[lv] <- v
        for (l in seq_len(k)) {
          v <- Bi[lv, l] / w[lv]
          Bi[lv, l] <- v
          for (i in seq_len(k)) if (i != lv) Bi[i, l] <- Bi[i, l] - v * w[i]
          B[l, lv] <- e[l]
        }
        cb[lv] <- csq
        pos[bas[lv]] <- 0L
        bas[lv] <- q
        pos[q] <- lv
        fresh <- 0L
      }
      out[o, rep] <- if (st == 1L) xB[pt] else if (st == 2L) -1 else -2
      if (st == 1L && ban < 2L && (it > 0L || f0 == 0L || done == 1L)) {
        nf <- nf + 1L
        for (l in seq_len(k)) {
          fb[l, nf] <- bas[l]
          fd[nf, l] <- -a2[l]
        }
      }
      if (full == 1L && st == 1L) {
        # A unit left out must not undercut the multipliers either: that of an
        # input it uses and this unit has none of can be as large as needed.
        if (ban == 2L) for (j in seq_len(N)) if (d[j] < 0 && pos[j] < 0L) {
          q <- 0L
          best <- 0
          for (i in seq_len(ms)) if (gr[i] == 0 && rr[i] == 0 && low[i] == 1L && P[j, i] * sc[i] > best) {
            best <- P[j, i] * sc[i]
            q <- i
          }
          step <- -d[j] / P[j, q]
          a2[q] <- a2[q] + step
          for (h in seq_len(N)) d[h] <- d[h] + step * P[h, q]
        }
        for (l in seq_len(k)) out[o, 1L + N + k + l] <- a2[l]
        # Second stage: the largest sum of input and output slacks, in the
        # data's units, among the solutions with this th; these are reached
        # through columns of reduced cost zero, which leave d as it is. Zero
        # means that a change of the amounts by 1e-10 of themselves can make it
        # so (near: a multiplier's sensitivity to such a change), else noise in
        # computed data would hide slacks; a step may move th by 1e-10 at most.
        for (l in seq_len(k)) free[l] <- if (a2[l] <= 1e-10 * near[l] * sc[l]) 1L else 0L
        it <- 0L
        while (it < 1000L) {
          for (l in seq_len(k)) {
            v <- 0
            part <- 0
            for (i in seq_len(k)) if (bas[i] > th) if (bas[i] - th <= ms) {
              al <- Bi[i, l] / sc[bas[i] - th]
              v <- v + al
              part <- part + abs(al)
            }
            a1[l] <- -v * sc[l]
            own[l] <- part * sc[l]
          }
          u <- drop(P %*% a1)
          q <- 0L
          best <- 0
          for (j in seq_len(N)) if (u[j] > best && (it < 200L || q == 0L)) if (pos[j] == 0L) {
            size <- 0
            if (rts == 2L || rts == 3L) size <- if (ori == 1L) out[o, 1L] else 1
            part <- 0
            al <- 0
            for (l in seq_len(k)) {
              if (l <= m) if (low[l] == 1L && gr[l] > 0) size <- size + abs(P[j, l]) * sc[l]
              part <- part + abs(P[j, l] * a2[l])
              al <- al + abs(P[j, l] * a1[l])
            }
            if ((d[j] < 1e-10 * size || d[j] < 1e-10 * part) && u[j] > 1e-10 * al) {
              best <- u[j]
              q <- j
            }
          }
          for (l in seq_len(k)) if (pos[th + l] == 0L && th + l != fix && free[l] == 1L) {
            # The slack of the sum of the weights is free, but does not count.
            al <- if (l <= ms) 1 else 0
            v <- al + a1[l]
            if (v > best && v > 1e-10 * (al + own[l]) && (it < 200L || q == 0L)) {
              best <- v
              q <- th + l
            }
          }
          if (q == 0L) break
          csq <- 1
          if (q <= N) {
            csq <- 0
            for (l in seq_len(k)) csq <- csq + abs(P[q, l]) * sc[l]
            for (l in seq_len(k)) e[l] <- P[q, l] * sc[l] / csq
          } else for (l in seq_len(k)) e[l] <- if (q == th + l) 1 else 0
          for (i in seq_len(k)) {
            v <- 0
            for (l in seq_len(k)) v <- v + Bi[i, l] * e[l]
            w[i] <- v
          }
          lv <- 0L
          best <- 1e300
          bal <- 0
          for (i in seq_len(k)) if (i != pt) {
            v <- w[i]
            if (bas[i] == fix && v < 0) v <- -v
            if (v > 1e-9) {
              al <- if (xB[i] > 0) xB[i] / v else 0
              if (al < best - 1e-12 || (it < 200L && al < best + 1e-12 && v > bal) ||
                    (it >= 200L && (al < best || (al == best && bas[i] < bas[lv])))) {
                best <- al
                bal <- v
                lv <- i
              }
            }
          }
          if (lv == 0L) break
          v <- if (q <= N) d[q] / csq else a2[q - th] / sc[q - th]
          if (v * best > 1e-10 * out[o, 1L]) {
            if (q <= N) d[q] <- 1e300 else free[q - th] <- 0L
            it <- it + 1L
            next
          }
          for (i in seq_len(k)) if (i != lv) xB[i] <- xB[i] - best * w[i]
          xB[lv] <- best
          for (l in seq_len(k)) {
            v <- Bi[lv, l] / w[lv]
            Bi[lv, l] <- v
            for (i in seq_len(k)) if (i != lv) Bi[i, l] <- Bi[i, l] - v * w[i]
            B[l, lv] <- e[l]
          }
          cb[lv] <- csq
          pos[bas[lv]] <- 0L
          bas[lv] <- q
          pos[q] <- lv
          it <- it + 1L
        }
        # The weights and slacks of the last basis, refined once; those below
        # 1e-11 of the unit's own amounts, or rounding, are zero.
        for (l in seq_len(k)) {
          v <- rhs[l]
          for (i in seq_len(k)) v <- v - B[l, i] * xB[i]
          e[l] <- v
          v <- abs(g[l] * xB[pt]) + abs(rhs[l])
          own[l] <- if (v > 0) v else 1
        }
        for (i in seq_len(k)) if (i != pt) {
          v <- xB[i]
          size <- 0
          part <- 0
          for (l in seq_len(k)) {
            v <- v + Bi[i, l] * e[l]
            size <- size + abs(Bi[i, l] * rhs[l])
            if (abs(B[l, i]) > part * own[l]) part <- abs(B[l, i]) / own[l]
          }
          if (v * part < 1e-11 || v < 1e-14 * size) v <- 0
          j <- bas[i]
          if (j <= N) out[o, 1L + j] <- v / cb[i]
          else if (j - th <= ms) out[o, 1L + N + j - th] <- v / sc[j - th]
          else out[o, 1L + N + j - th] <- v
        }
        # They must satisfy the program in the data's units.
        bad <- 0L
        if (it >= 1000L) bad <- 1L
        for (l in seq_len(k)) {
          v <- out[o, 1L + N + l] - gr[l] * out[o, 1L] - rr[l]
          size <- abs(out[o, 1L + N + l]) + abs(gr[l] * out[o, 1L]) + abs(rr[l])
          for (i in seq_len(k)) if (bas[i] <= N) {
            al <- P[bas[i], l] * out[o, 1L + bas[i]]
            v <- v + al
            size <- size + abs(al)
          }
          if (abs(v) > 1e-9 * size) bad <- 1L
        }
        if (bad == 1L) out[o, 1L] <- -2
      }
      for (i in seq_len(k)) pos[bas[i]] <- 0L
      if (ban > 0L) for (j in seq_len(N)) pos[j] <- 0L
    }
  }
  out
}

# The kernel for a number of programs. Building the native code takes about
# half a minute, once per computer, if it did not come with the package; a small
# analysis takes less in GNU R, with the same result, and does not wait for it.
aw_dea_solver <- function(programs) {
  if (is.null(aw_state$dea)) {
    if (programs < 1500 && is.null(aw_ready_unit("aw_dea"))) return(aw_dea_kernel)
    aw_state$dea <- aw_compile(aw_dea_kernel, name = "aw_dea")
  }
  aw_state$dea
}

# Units with a problem, for a message: at most five, by name or number.
aw_dea_which <- function(bad, names) {
  i <- which(bad)
  lab <- if (is.null(names)) i else names[i]
  paste0(paste(utils::head(lab, 5L), collapse = ", "), if (length(i) > 5L) paste0(" and ", length(i) - 5L, " more"))
}

# A numeric matrix, one row per unit; a vector is one input or output.
aw_dea_matrix <- function(x, what) {
  if (is.data.frame(x)) {
    if (!all(vapply(x, is.numeric, NA))) stop(what, " has columns that are not numbers.", call. = FALSE)
    x <- as.matrix(x)
  }
  if (!is.numeric(x) || length(dim(x)) > 2L) {
    stop(what, " must be a numeric matrix, data frame or vector.", call. = FALSE)
  }
  rn <- if (is.matrix(x)) rownames(x) else names(x)
  p <- if (is.matrix(x)) ncol(x) else 1L
  v <- matrix(as.double(x), ncol = p, dimnames = if (!is.null(rn)) list(rn, NULL))
  if (!length(v)) stop(what, " is empty.", call. = FALSE)
  bad <- rowSums(!is.finite(v)) > 0
  if (any(bad)) {
    stop(what, " has missing or infinite values (unit ", aw_dea_which(bad, rn), "): complete or leave out these units.",
         call. = FALSE)
  }
  v
}

# The checked data, the kernel's codes and the names of an analysis.
aw_dea_spec <- function(X, Y, RTS, ORIENTATION, XREF = NULL, YREF = NULL, FRONT.IDX = NULL) {
  pick <- function(v, codes, what) {
    if (length(v) != 1L || is.na(v)) v <- ""
    i <- if (is.numeric(v)) match(v, seq_along(codes)) else match(tolower(v), codes)
    if (is.na(i)) stop(what, " must be one of ", paste0("\"", codes, "\"", collapse = ", "), ".", call. = FALSE)
    codes[i]
  }
  # In the order of Benchmarking's numeric codes 1 to 4 and 1 to 2.
  rts <- pick(RTS, c("vrs", "drs", "crs", "irs"), "RTS")
  ori <- pick(ORIENTATION, c("in", "out"), "ORIENTATION")
  if (is.null(XREF) != is.null(YREF)) stop("XREF and YREF must be given together.", call. = FALSE)
  X <- aw_dea_matrix(X, "X")
  Y <- aw_dea_matrix(Y, "Y")
  if (nrow(X) != nrow(Y)) stop("X and Y must have the same units: ", nrow(X), " and ", nrow(Y), " rows.", call. = FALSE)
  own <- is.null(XREF)
  Xr <- if (own) X else aw_dea_matrix(XREF, "XREF")
  Yr <- if (own) Y else aw_dea_matrix(YREF, "YREF")
  if (nrow(Xr) != nrow(Yr)) stop("XREF and YREF must have the same units.", call. = FALSE)
  if (ncol(Xr) != ncol(X) || ncol(Yr) != ncol(Y)) {
    stop("XREF and YREF must have the inputs and outputs of X and Y.", call. = FALSE)
  }
  ref <- rownames(Xr)
  if (is.null(ref)) ref <- rownames(Yr)
  ref <- if (is.null(ref)) paste0("L", seq_len(nrow(Xr))) else paste0("L_", ref)
  if (!is.null(FRONT.IDX)) {
    keep <- seq_len(nrow(Xr))[FRONT.IDX]
    if (!length(keep) || anyNA(keep) || (is.logical(FRONT.IDX) && length(FRONT.IDX) != nrow(Xr))) {
      stop("FRONT.IDX must select reference units.", call. = FALSE)
    }
    Xr <- Xr[keep, , drop = FALSE]
    Yr <- Yr[keep, , drop = FALSE]
    ref <- ref[keep]
  }
  units <- rownames(X)
  if (is.null(units)) units <- rownames(Y)
  # A score multiplies the inputs (input orientation) or the outputs, which
  # negative amounts turn around; on the other side a negative amount stands
  # for a fixed quantity (Benchmarking's help page).
  if (ori == "in" && (any(X < 0) || any(Xr < 0))) {
    stop("inputs must not be negative with ORIENTATION = \"in\".", call. = FALSE)
  }
  if (ori == "out" && (any(Y < 0) || any(Yr < 0))) {
    stop("outputs must not be negative with ORIENTATION = \"out\".", call. = FALSE)
  }
  low <- colSums(Xr < 0) == 0
  bad <- rowSums(X[, low, drop = FALSE] > 0) == 0
  if (any(bad)) {
    stop("every unit needs a positive input (unit ", aw_dea_which(bad, units), " has none)",
         if (!all(low)) " among the inputs that no reference unit has below zero", ".", call. = FALSE)
  }
  list(X = X, Y = Y, Xr = Xr, Yr = Yr, rts = rts, ori = ori, units = units, ref = ref,
       code = c(match(rts, c("crs", "vrs", "drs", "irs")), match(ori, c("in", "out"))))
}

# The kernel for a spec: th for each unit and column of mult, or (full) the
# whole solution for the reference units as they are.
aw_dea_run <- function(spec, mult = matrix(1, nrow(spec$Xr), 1L), full = FALSE, programs = nrow(spec$X) * ncol(mult)) {
  aw_dea_solver(programs)(unname(spec$X), unname(spec$Y), unname(spec$Xr), unname(spec$Yr), mult,
                          spec$code[1L], spec$code[2L], as.integer(full))
}

# Scores from th: theta, or phi = 1 / th. A program without a solution gives
# Inf (a minimum over nothing), or -Inf for a maximum. In output orientation
# th only tells the two cases apart in which the reference units can work with
# the unit's inputs: phi is 0 when they fail to make some output that it makes,
# and Inf when it makes none (th = 0).
aw_dea_eff <- function(spec, th) {
  refuse <- function(bad) {
    stop("no reliable score for unit ", aw_dea_which(bad, spec$units), ": its amounts and those of the reference units ",
         "are too many orders of magnitude apart, or equal but for their last digits. Check them for a wrong unit or ",
         "decimal place, and round them.", call. = FALSE)
  }
  if (any(th == -2)) refuse(rowSums(th == -2) > 0)
  none <- th == -1
  eff <- if (spec$ori == "in") th else 1 / th
  eff[none] <- if (spec$ori == "in") Inf else -Inf
  if (spec$ori == "out" && any(th <= 0) && ncol(th) == 1L) {
    i <- which(th <= 0)
    one <- function(n) matrix(1, n, 1L)
    N <- nrow(spec$Xr)
    # Weights with sum_j l_j x_j <= x_o, whatever the outputs: the inputs with
    # a minus sign as outputs, the sum of the weights as the only input.
    can <- drop(aw_dea_solver(length(i))(one(length(i)), -unname(spec$X[i, , drop = FALSE]), one(N), -unname(spec$Xr),
                                         one(N), spec$code[1L], 1L, 0L))
    if (any(can == -2)) refuse(seq_along(th) %in% i[can == -2])
    eff[i] <- ifelse(can < 0, -Inf, ifelse(none[i], 0, Inf))
  }
  # Rounding (below 1e-14 in the tests) must not hide an efficient unit.
  eff[abs(eff - 1) < 1e-10] <- 1
  eff
}

#' Data envelopment analysis (DEA), compiled
#'
#' Efficiency scores of units (hospitals, banks, schools) that turn inputs
#' into outputs, by the envelopment programs of Charnes, Cooper and Rhodes
#' (1978; constant returns to scale, "CCR") and Banker, Charnes and Cooper
#' (1984; variable returns, "BCC"), in input or output orientation. A
#' compiled replacement for `Benchmarking::dea()` with its argument names,
#' defaults and result.
#'
#' For unit `o`, input orientation finds the smallest `theta` for which some
#' combination of the reference units makes at least the unit's outputs from
#' at most `theta` times its inputs; output orientation finds the largest
#' `phi` for which one makes at least `phi` times its outputs from at most its
#' inputs. The weights of the combination are free under `"crs"`, sum to one
#' under `"vrs"`, to at most one under `"drs"` and to at least one under
#' `"irs"`. A score of 1 marks a unit on the frontier. The weights returned
#' leave the largest sum of slacks (excess inputs and missing outputs) at that
#' score, so a unit with score 1 and no slack is efficient in the strong
#' sense. A unit's target, the point of the frontier it is compared with, is
#' `lambda %*% X` and `lambda %*% Y` (`XREF` and `YREF` in their place, when
#' given). Neither the weights nor the multipliers (`DUAL = TRUE`) need be
#' unique; the scores are.
#'
#' Every score is proven from the data before it is returned: weights that
#' satisfy the program and multipliers that give the same score, or, for a unit
#' without a solution, a combination of constraints that cannot be met. When
#' amounts are too many orders of magnitude apart for that (more than about 15),
#' the function stops and names the unit. Amounts that agree to nine digits or
#' more may count as equal, so that `0.1 + 0.2` and `0.3` do.
#'
#' Scores agree with `Benchmarking` within 1e-9 (within about 1e-11 on
#' ordinary data); where the two differed by more, exact arithmetic confirmed
#' Arwad's (ADR-0016). Unlike `Benchmarking`, `aw_dea()` stops with a message
#' on missing values and on negative inputs in input orientation (or negative
#' outputs in output orientation) instead of returning scores for them. On the
#' other side a negative amount is allowed: it stands for a fixed output (or
#' input), as `Benchmarking`'s help page describes.
#'
#' @param X,Y Inputs and outputs: numeric matrices or data frames with one row
#'   per unit, or vectors for a single input or output.
#' @param RTS Returns to scale: `"vrs"`, `"crs"`, `"drs"` or `"irs"`.
#' @param ORIENTATION `"in"` or `"out"`.
#' @param XREF,YREF Inputs and outputs of the reference units, when these are
#'   not the units of `X` and `Y`.
#' @param FRONT.IDX An index of the reference units that make up the
#'   technology; `NULL` for all.
#' @param SLACK Return the slacks (`slack`, `sum`, `sx`, `sy`).
#' @param DUAL Return the multipliers (`ux`, `vy`, `gamma`).
#' @param FAST Return the vector of scores alone, which skips the weights and
#'   slacks.
#' @return An object of class `c("aw_dea", "Farrell")`, so that
#'   `Benchmarking`'s `summary()`, `peers()`, `excess()` and `slack()` work on
#'   it: a list with `eff` (the scores: `theta` at most 1 or `phi` at least 1
#'   for units that are among the reference units), `lambda` (one row of weights
#'   per unit, one column per reference unit), `RTS` and `ORIENTATION`; with
#'   `SLACK = TRUE` the slacks `sx` and `sy`, their `sum`, and `slack` (`TRUE`
#'   when the sum is positive); with `DUAL = TRUE` the multipliers `ux` and `vy`,
#'   and `gamma` for the sum of the weights. When the reference units differ
#'   from the units, a program can have no solution: the score is then `Inf`
#'   (input orientation) or `-Inf` (output), and the weights are `NA`. A unit
#'   without outputs has `phi = Inf` if some combination of the reference units
#'   needs no more than its inputs.
#'
#'   With `V` equal to `sum(vy * y)` in input orientation, where `sum(ux * x)`
#'   is 1, or to `sum(ux * x)` in output orientation, where `sum(vy * y)` is 1,
#'   the multipliers give the score as `V` under `"crs"`, `V - gamma` under
#'   `"drs"`, `V + gamma` under `"irs"` and `V - gamma[, 1] + gamma[, 2]` under
#'   `"vrs"`, whose two columns belong to the bounds "at most 1" and "at least
#'   1".
#' @references
#' Charnes, A., Cooper, W. W., & Rhodes, E. (1978). Measuring the efficiency of
#' decision making units. *European Journal of Operational Research*, 2(6),
#' 429-444.
#'
#' Banker, R. D., Charnes, A., & Cooper, W. W. (1984). Some models for estimating
#' technical and scale inefficiencies in data envelopment analysis. *Management
#' Science*, 30(9), 1078-1092.
#' @seealso [aw_boot_dea()] for bias-corrected scores and confidence intervals.
#' @export
#' @examples
#' # Eight stores: employees (input) and sales (output)
#' employees <- c(A = 2, B = 3, C = 3, D = 4, E = 5, F = 5, G = 6, H = 8)
#' sales <- c(1, 3, 2, 3, 4, 2, 3, 5)
#' crs <- aw_dea(employees, sales, RTS = "crs")
#' vrs <- aw_dea(employees, sales, RTS = "vrs", SLACK = TRUE)
#' vrs
#' # Scale efficiency, and returns to scale: where it is below 1, they are
#' # increasing if the scores under "drs" and "crs" agree, else decreasing
#' drs <- aw_dea(employees, sales, RTS = "drs")
#' same <- function(a, b) abs(a$eff - b$eff) < 1e-9
#' data.frame(ccr = crs$eff, bcc = vrs$eff, scale = crs$eff / vrs$eff,
#'            returns = ifelse(same(crs, vrs), "constant",
#'                             ifelse(same(crs, drs), "increasing", "decreasing")))
aw_dea <- function(X, Y, RTS = "vrs", ORIENTATION = "in", XREF = NULL, YREF = NULL, FRONT.IDX = NULL,
                   SLACK = FALSE, DUAL = FALSE, FAST = FALSE) {
  spec <- aw_dea_spec(X, Y, RTS, ORIENTATION, XREF, YREF, FRONT.IDX)
  z <- aw_dea_run(spec, full = !isTRUE(FAST))
  eff <- drop(aw_dea_eff(spec, z[, 1L, drop = FALSE]))
  names(eff) <- spec$units
  if (isTRUE(FAST)) return(eff)
  K <- nrow(spec$X)
  N <- nrow(spec$Xr)
  m <- ncol(spec$X)
  s <- ncol(spec$Y)
  # The kernel's weights, slacks and multipliers are per unit of phi in
  # output orientation; none for a unit without a finite, positive score.
  f <- if (spec$ori == "in") rep(1, K) else unname(eff)
  f[!is.finite(eff) | z[, 1L] < 0] <- NA
  part <- function(from, n, names) {
    v <- z[, from + seq_len(n), drop = FALSE] * f
    dimnames(v) <- list(spec$units, names)
    v
  }
  out <- list(eff = eff, lambda = part(1L, N, spec$ref), objval = unname(eff), RTS = spec$rts, primal = NULL,
              dual = NULL, ux = NULL, vy = NULL, gamma = NULL, ORIENTATION = spec$ori, TRANSPOSE = FALSE, param = NULL)
  if (isTRUE(DUAL)) {
    at <- 1L + N + (ncol(z) - 1L - N) %/% 2L
    out$ux <- part(at, m, paste0("u", seq_len(m)))
    out$vy <- part(at + m, s, paste0("v", seq_len(s)))
    if (spec$rts != "crs") {
      # One column for each bound on the sum of the weights, signed as in
      # Benchmarking; under vrs the kernel's multiplier of the equation is that
      # of "<= 1" when positive and that of ">= 1" when negative.
      g <- z[, ncol(z)] * f
      g <- if (spec$rts == "vrs") cbind(gamma1 = pmax(g, 0), gamma2 = pmax(-g, 0)) else cbind(gamma = g)
      if (spec$ori == "out") g <- 0 - g
      rownames(g) <- spec$units
      out$gamma <- g
    }
  }
  if (isTRUE(SLACK)) {
    sx <- part(1L + N, m, paste0("sx", seq_len(m)))
    sy <- part(1L + N + m, s, paste0("sy", seq_len(s)))
    sum <- unname(rowSums(sx) + rowSums(sy))
    out <- c(out, list(slack = sum > 0, sum = sum, sx = sx, sy = sy))
  }
  structure(out, class = c("aw_dea", "Farrell"))
}

aw_dea_title <- function(rts, ori, K, n = "units") {
  paste0("DEA, ", toupper(rts), ", ", if (ori == "in") "input" else "output", " orientation: ", K, " ", n)
}

#' @export
print.aw_dea <- function(x, digits = 4, ...) {
  cat(aw_dea_title(x$RTS, x$ORIENTATION, length(x$eff)), "\n", sep = "")
  ok <- is.finite(x$eff)
  cat("Score 1: ", sum(x$eff == 1), " of ", length(x$eff), " units; mean ", format(mean(x$eff[ok]), digits = digits),
      if (!all(ok)) paste0(" (", sum(!ok), " without a finite score)"), "\n", sep = "")
  n <- min(length(x$eff), 20L)
  print(utils::head(x$eff, n), digits = digits)
  if (length(x$eff) > n) cat("... and ", length(x$eff) - n, " more in $eff\n", sep = "")
  invisible(x)
}

# th over `cores` processes, each taking a contiguous block of replicates.
aw_dea_run_cores <- function(spec, mult, cores) {
  cores <- min(cores, ncol(mult))
  if (cores == 1L) return(aw_dea_run(spec, mult))
  parts <- parallel::splitIndices(ncol(mult), cores)
  # Native code is built here, for the workers to load.
  all <- nrow(spec$X) * ncol(mult)
  aw_dea_run(spec, mult[, 1L, drop = FALSE], programs = all)
  if (.Platform$OS.type == "unix") {
    out <- parallel::mclapply(parts, function(cols) aw_dea_run(spec, mult[, cols, drop = FALSE], programs = all),
                              mc.cores = cores)
  } else {
    cl <- aw_cluster(cores)
    on.exit(parallel::stopCluster(cl))
    out <- parallel::parLapply(cl, parts, function(cols, spec, mult, all) {
      get("aw_dea_run", envir = asNamespace("arwad"))(spec, mult[, cols, drop = FALSE], programs = all)
    }, spec = spec, mult = mult, all = all)
  }
  if (!all(vapply(out, is.matrix, NA))) return(aw_dea_run(spec, mult))
  do.call(cbind, out)
}

#' Bias-corrected DEA scores and confidence intervals, compiled
#'
#' DEA scores are too favourable, because the best practice they are measured
#' against comes from the same sample. The homogeneous smoothed bootstrap of
#' Simar and Wilson (1998) estimates that bias and gives confidence intervals.
#' A compiled replacement for `Benchmarking::dea.boot()`: after the same
#' [set.seed()], it draws the same random numbers and returns the same results,
#' every replicate included, to the accuracy of `Benchmarking`'s solver
#' (ADR-0016).
#'
#' With `E` the reciprocal of the input score (or the output score itself), at
#' least 1 for every unit, each replicate draws `n` values from the scores and
#' their reflections at 1, `c(E, 2 - E)`, adds normal noise with bandwidth `h`,
#' corrects the variance and reflects values below 1. Each unit's inputs (or
#' outputs) are then rescaled to have the drawn score instead of its own, and
#' all units are scored against these. `h` is the normal reference rule on the
#' scores other than 1 and their reflections, scaled to the spread of `E`. The
#' bias is the mean replicate minus the score, on the scale of `E`; the
#' interval is the basic bootstrap interval on that scale.
#'
#' The noise is independent between units and unrelated to their size or
#' inputs, an assumption of the method. When every unit is efficient there is
#' nothing to draw from, and the function stops. Intervals need many
#' replicates: 2,000 is the usual number and the default here (`Benchmarking`'s
#' is 200). The first large bootstrap on a computer builds the compiled code,
#' which takes about half a minute once.
#'
#' @inheritParams aw_dea
#' @param NREP The number of bootstrap replicates.
#' @param alpha One minus the confidence level of the intervals.
#' @param cores The number of processes to run the replicates in; the result
#'   does not depend on it.
#' @return An object of class `aw_boot_dea`, a list with `Benchmarking`'s fields:
#'   `eff` (the scores), `eff.bc` (corrected for bias), `bias`
#'   (`eff - eff.bc`), `var` (the variance of the replicates), `conf.int` (lower
#'   and upper limits; the column names are the quantiles of `E` they come
#'   from), `eref` (the scores of the reference units) and `boot` (one row per
#'   unit, one column per replicate).
#' @references
#' Simar, L., & Wilson, P. W. (1998). Sensitivity analysis of efficiency scores:
#' How to bootstrap in nonparametric frontier models. *Management Science*,
#' 44(1), 49-61.
#' @seealso [aw_dea()]
#' @export
#' @examples
#' # Twenty hospitals: beds and staff, patients treated
#' set.seed(1)
#' beds <- round(runif(20, 50, 400))
#' staff <- round(beds * runif(20, 1.5, 3))
#' patients <- round(30 * beds^0.5 * staff^0.4 * runif(20, 0.6, 1))
#' set.seed(2)
#' aw_boot_dea(cbind(beds, staff), patients, NREP = 200)
aw_boot_dea <- function(X, Y, NREP = 2000L, RTS = "vrs", ORIENTATION = "in", alpha = 0.05, cores = 1L) {
  spec <- aw_dea_spec(X, Y, RTS, ORIENTATION)
  count <- function(v, least, what) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < least) {
      stop(what, " must be a number of at least ", least, ".", call. = FALSE)
    }
    as.integer(v)
  }
  NREP <- count(NREP, 2L, "NREP")
  cores <- count(cores, 1L, "cores")
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha >= 1) {
    stop("alpha must be a number between 0 and 1.", call. = FALSE)
  }
  eff <- drop(aw_dea_eff(spec, aw_dea_run(spec)))
  if (any(!is.finite(eff) | eff <= 0)) {
    stop("the bootstrap needs a positive, finite score for every unit (not unit ",
         aw_dea_which(!is.finite(eff) | eff <= 0, spec$units), ").", call. = FALSE)
  }
  E <- if (spec$ori == "in") 1 / eff else eff
  n <- length(E)
  off <- eff[abs(E - 1) > 1e-6]
  if (!length(off)) stop("every unit is efficient, so there is no distribution of scores to draw from.", call. = FALSE)
  if (length(off) == 1L) warning("only one unit is inefficient: the bootstrap rests on a single score.", call. = FALSE)
  # Bandwidth: the normal reference rule on the scores other than 1 and their
  # reflections, adjusted to the number and spread of all E.
  r2 <- c(off, 2 - off)
  k <- length(off)
  h <- 0.9 * min(stats::sd(r2), stats::IQR(r2) / 1.349) * (2 * k)^(-1 / 5) * 2^(1 / 5) * (k / n)^(1 / 5) *
    stats::sd(E) / stats::sd(r2)
  all2 <- c(E, 2 - E)
  shrink <- sqrt(1 + h^2 / stats::var(all2))
  mult <- matrix(0, n, NREP)
  for (b in seq_len(NREP)) {
    be <- sample(all2, n, TRUE)
    z <- stats::rnorm(n)
    t <- mean(be) + (be + h * z - mean(be)) / shrink
    t <- ifelse(t < 1, 2 - t, t)
    mult[, b] <- if (spec$ori == "in") t / E else E / t
  }
  th <- aw_dea_run_cores(spec, mult, cores)
  if (any(th <= 0)) stop("no reliable score for ", sum(th <= 0), " of the bootstrap's programs.", call. = FALSE)
  Es <- 1 / th
  bc <- 2 * E - rowMeans(Es)
  q <- c(alpha / 2, 1 - alpha / 2)
  ci <- E + t(apply(E - Es, 1L, stats::quantile, probs = q, names = FALSE, type = 9))
  colnames(ci) <- paste0(format(100 * q, trim = TRUE), "%")
  boot <- if (spec$ori == "in") th else Es
  if (spec$ori == "in") {
    bc <- 1 / bc
    ci <- 1 / ci[, 2:1, drop = FALSE]
  }
  names(eff) <- names(bc) <- rownames(ci) <- rownames(boot) <- spec$units
  structure(list(eff = eff, eff.bc = bc, bias = eff - bc, var = apply(boot, 1L, stats::var), conf.int = ci, eref = eff,
                 boot = boot), class = c("aw_boot_dea", "list"), RTS = spec$rts, ORIENTATION = spec$ori, alpha = alpha)
}

#' @export
print.aw_boot_dea <- function(x, digits = 4, ...) {
  cat(aw_dea_title(attr(x, "RTS"), attr(x, "ORIENTATION"), length(x$eff)), "\n", sep = "")
  cat("Smoothed bootstrap (Simar & Wilson, 1998), ", ncol(x$boot), " replicates; ", 100 * (1 - attr(x, "alpha")),
      "% intervals\n", sep = "")
  tab <- data.frame(score = x$eff, corrected = x$eff.bc, bias = x$bias,
                    lower = x$conf.int[, 1L], upper = x$conf.int[, 2L])
  if (!is.null(names(x$eff))) rownames(tab) <- make.unique(names(x$eff))
  n <- min(nrow(tab), 20L)
  print(utils::head(tab, n), digits = digits)
  if (nrow(tab) > n) cat("... and ", nrow(tab) - n, " more units\n", sep = "")
  invisible(x)
}
