# aw_dea() and aw_boot_dea(): docs/adr/0016-dea.md.

dea_rts <- c("crs", "vrs", "drs", "irs")

# Ordinary data (kinds 1 to 5: rounded amounts, a unit of measure 1e6 times
# larger, zero outputs, duplicated and doubled units, continuous).
dea_data <- function(seed) {
  set.seed(seed)
  n <- sample(5:40, 1)
  m <- sample(1:4, 1)
  s <- sample(1:3, 1)
  X <- matrix(runif(n * m, 1, 100), n)
  base <- exp(rowMeans(log(X)))
  Y <- matrix(sapply(seq_len(s), function(r) base^runif(1, 0.5, 1) * runif(n, 0.3, 1)), n)
  kind <- seed %% 5
  if (kind == 1) {
    X <- round(X)
    Y <- round(Y) + 1
  }
  if (kind == 2) X[, 1] <- X[, 1] * 1e6
  if (kind == 3) Y[sample(n, max(1, n %/% 5)), 1] <- 0
  if (kind == 4 && n > 8) {
    X[2, ] <- X[1, ]
    Y[2, ] <- Y[1, ]
    X[3, ] <- 2 * X[1, ]
    Y[3, ] <- 2 * Y[1, ]
  }
  if (any(rowSums(Y) == 0)) Y[rowSums(Y) == 0, s] <- 1
  list(X = X, Y = Y)
}

# Hard data (kinds 0 to 5): ties everywhere, small integers, units of measure
# from 1e-6 to 1e9, zero inputs, duplicates on one facet, no relation at all.
dea_hard <- function(seed) {
  set.seed(seed + 1000)
  kind <- seed %% 6
  n <- sample(3:50, 1)
  m <- sample(1:6, 1)
  s <- sample(1:5, 1)
  X <- matrix(sample(1:3, n * m, TRUE), n)
  Y <- matrix(sample(0:3, n * s, TRUE), n)
  if (kind == 1) {
    X <- matrix(sample(1:9, n * m, TRUE), n)
    Y <- matrix(sample(1:9, n * s, TRUE), n)
  }
  if (kind == 2) {
    X <- matrix(rlnorm(n * m, 0, 2), n) %*% diag(10^sample(-6:9, m, TRUE), m)
    Y <- matrix(rlnorm(n * s, 0, 2), n) %*% diag(10^sample(-6:9, s, TRUE), s)
  }
  if (kind == 3) {
    X[sample(length(X), length(X) %/% 4)] <- 0
    X[rowSums(X) == 0, 1] <- 1
  }
  if (kind == 4) {
    b <- matrix(runif(n * m, 1, 5), n)
    X <- b[sample(n, n, TRUE), , drop = FALSE]
    Y <- matrix(rowSums(X), n, s) * matrix(sample(c(0.5, 1), n * s, TRUE), n)
  }
  if (kind == 5) {
    X <- matrix(runif(n * m), n)
    Y <- matrix(runif(n * s), n)
  }
  if (any(rowSums(Y) == 0)) Y[rowSums(Y) == 0, 1] <- 1
  list(X = X, Y = Y)
}

# How far the returned solution is from proving its scores: the weights and
# slacks must satisfy the program (the score can be reached), the multipliers
# its dual (nothing better exists), and both must have the score's value.
dea_gap <- function(a, X, Y, Xr, Yr) {
  ok <- is.finite(a$eff) & !is.na(a$lambda[, 1])
  if (!any(ok)) return(0)
  pick <- function(v) v[ok, , drop = FALSE]
  X <- pick(X)
  Y <- pick(Y)
  L <- pick(a$lambda)
  e <- a$eff[ok]
  inp <- a$ORIENTATION == "in"
  rel <- function(d, b, r) abs(d) / ifelse(b == 0, rep(pmax(apply(abs(r), 2, max), 1e-300), each = nrow(b)), abs(b))
  bx <- if (inp) X * e else X
  by <- if (inp) Y else Y * e
  sum1 <- rowSums(L)
  g <- if (a$RTS == "crs") 0 * e else drop(pick(a$gamma) %*% switch(a$RTS, vrs = c(-1, 1), drs = -1, irs = 1))
  A <- pick(a$ux) %*% t(Xr)
  B <- pick(a$vy) %*% t(Yr)
  sg <- if (inp) -1 else 1
  one <- if (inp) rowSums(pick(a$ux) * X) else rowSums(pick(a$vy) * Y)
  val <- g + if (inp) rowSums(pick(a$vy) * Y) else rowSums(pick(a$ux) * X)
  max(rel(L %*% Xr + pick(a$sx) - bx, bx, Xr), rel(L %*% Yr - pick(a$sy) - by, by, Yr),
      -L, -pick(a$sx), -pick(a$sy), -pick(a$ux), -pick(a$vy),
      switch(a$RTS, crs = 0, vrs = abs(sum1 - 1), drs = c(sum1 - 1, -sg * g), irs = c(1 - sum1, sg * g)),
      -(A - B + sg * g) / (1 + abs(A) + abs(B) + abs(g)), abs(one - 1), abs(val - e) / pmax(1, e))
}

# Whether the unit's program has a solution (with a positive score, in output
# orientation), by lpSolve: some combination makes its outputs from any
# multiple of its inputs, or some part of its outputs from its inputs.
dea_possible <- function(x, y, Xr, Yr, rts, ori) {
  skip_if_not_installed("lpSolve")
  use <- which(ori == "out" | x == 0)
  # The variables: the weights, then phi (fixed at 1 in input orientation).
  A <- rbind(cbind(t(Xr[, use, drop = FALSE]), rep(0, length(use))), cbind(t(Yr) / ifelse(y > 0, y, 1), -(y > 0)),
             c(rep(1, nrow(Xr)), 0), c(rep(0, nrow(Xr)), 1))
  dir <- c(rep("<=", length(use)), rep(">=", length(y)), switch(rts, vrs = "=", drs = "<=", irs = ">=", crs = ">="),
           if (ori == "in") "=" else "<=")
  b <- c(x[use], rep(0, length(y)), if (rts == "crs") 0 else 1, 1)
  r <- lpSolve::lp("max", c(rep(0, nrow(Xr)), 1), A, dir, b)
  r$status == 0 && r$objval > 1e-9
}

test_that("the textbook example: eight stores, one input, one output", {
  # Cooper, Seiford and Tone (2007), Example 2.1: with one input and one
  # output the CCR score is the unit's output per input over the best.
  x <- c(A = 2, B = 3, C = 3, D = 4, E = 5, F = 5, G = 6, H = 8)
  y <- c(1, 3, 2, 3, 4, 2, 3, 5)
  a <- aw_dea(x, y, RTS = "crs")
  expect_equal(a$eff, (y / x) / max(y / x), tolerance = 1e-14)
  expect_equal(aw_dea(x, y, RTS = "crs", ORIENTATION = "out")$eff, 1 / a$eff, tolerance = 1e-14)
  expect_equal(unname(aw_dea(x, y)$eff), c(1, 1, 5 / 6, 0.75, 1, 0.5, 0.5, 1), tolerance = 1e-14)
  expect_output(print(a), "DEA, CRS, input orientation: 8 units")
})

test_that("the kernel's native code gives GNU R's results", {
  skip_if_no_toolchain()
  # From here on the native code is loaded, and used by the tests below.
  g <- arwad:::aw_dea_solver(Inf)
  for (seed in 1:12) {
    d <- if (seed %% 2) dea_data(seed) else dea_hard(seed)
    n <- nrow(d$X)
    storage.mode(d$X) <- storage.mode(d$Y) <- "double"
    set.seed(seed)
    args <- list(d$X, d$Y, d$X, d$Y, cbind(rep(1, n), runif(n, 0.8, 1.3)), seed %% 4L + 1L, seed %% 3L %% 2L + 1L,
                 as.integer(seed %% 5 > 1))
    expect_same_as_r(arwad:::aw_dea_kernel, g, args, paste("aw_dea_kernel, seed", seed))
  }
  s <- aw_stats(g)
  expect_equal(s$bailouts, 0)
})

test_that("aw_dea() gives the scores of Benchmarking::dea() on 60 data sets", {
  skip_if_not_installed("Benchmarking")
  for (seed in 1:60) {
    d <- dea_data(seed)
    # Two of the eight settings for each data set, all of them in turn.
    for (k in seed + c(0, 3)) {
      rts <- dea_rts[k %% 4 + 1]
      ori <- c("in", "out")[(k %/% 4) %% 2 + 1]
      a <- aw_dea(d$X, d$Y, RTS = rts, ORIENTATION = ori, SLACK = TRUE)
      utils::capture.output(b <- Benchmarking::dea(d$X, d$Y, RTS = rts, ORIENTATION = ori, SLACK = TRUE))
      lab <- paste("seed", seed, rts, ori)
      expect_lte(max(abs(a$eff / b$eff - 1)), 1e-9, label = lab)
      # Its slacks carry its solver's tolerance.
      expect_lte(max(abs(a$sum - b$sum) / (1 + abs(b$sum))), 1e-4, label = paste(lab, "slacks"))
      expect_identical(aw_dea(d$X, d$Y, RTS = rts, ORIENTATION = ori, FAST = TRUE), a$eff)
    }
  }
})

test_that("aw_dea() gives the multipliers of Benchmarking::dea() where they are unique", {
  skip_if_not_installed("Benchmarking")
  seen <- c(vrs = 0, crs = 0, drs = 0, irs = 0)
  for (seed in seq(5, 60, 5)) {
    d <- dea_data(seed)
    for (rts in dea_rts) for (ori in c("in", "out")) {
      a <- aw_dea(d$X, d$Y, RTS = rts, ORIENTATION = ori, SLACK = TRUE, DUAL = TRUE)
      utils::capture.output(b <- Benchmarking::dea(d$X, d$Y, RTS = rts, ORIENTATION = ori, DUAL = TRUE))
      expect_identical(lapply(a[c("ux", "vy", "gamma")], dimnames), lapply(b[c("ux", "vy", "gamma")], dimnames))
      # As many positive variables as constraints: one solution of the dual.
      free <- if (rts %in% c("drs", "irs")) abs(rowSums(a$lambda) - 1) > 1e-7 else 0
      one <- rowSums(a$lambda > 1e-7) + rowSums(a$sx > 1e-7) + rowSums(a$sy > 1e-7) + free + 1 ==
        ncol(d$X) + ncol(d$Y) + (rts != "crs")
      if (!any(one)) next
      seen[rts] <- seen[rts] + sum(one)
      lab <- paste("seed", seed, rts, ori)
      expect_lte(max(abs((a$ux - b$ux) * d$X)[one, ], abs((a$vy - b$vy) * d$Y)[one, ]), 1e-9, label = lab)
      if (rts != "crs") expect_lte(max(abs(a$gamma - b$gamma)[one, ]), 1e-9, label = paste(lab, "gamma"))
    }
  }
  expect_true(all(seen >= 50))
})

test_that("weights and multipliers prove every score, on ordinary and hard data", {
  gap <- 0
  scores <- 0
  wrong <- character()
  for (seed in 1:36) {
    for (d in list(dea_data(seed), dea_hard(seed))) {
      n <- nrow(d$X)
      set.seed(seed)
      # Against all units, then a separate group of reference units.
      for (ref in list(seq_len(n), if (n >= 6) sample(n, max(2, n %/% 3)))) {
        if (is.null(ref)) next
        own <- length(ref) == n
        ev <- if (own) ref else setdiff(seq_len(n), ref)
        X <- d$X[ev, , drop = FALSE]
        Y <- d$Y[ev, , drop = FALSE]
        Xr <- d$X[ref, , drop = FALSE]
        Yr <- d$Y[ref, , drop = FALSE]
        for (rts in dea_rts) for (ori in c("in", "out")) {
          a <- aw_dea(X, Y, RTS = rts, ORIENTATION = ori, XREF = Xr, YREF = Yr, SLACK = TRUE, DUAL = TRUE)
          gap <- max(gap, dea_gap(a, X, Y, Xr, Yr))
          scores <- scores + sum(is.finite(a$eff))
          bad <- if (own) !is.finite(a$eff) | (if (ori == "in") a$eff > 1 else a$eff < 1)
          else vapply(seq_along(a$eff), function(i) {
            (!is.finite(a$eff[i]) || a$eff[i] == 0) && dea_possible(X[i, ], Y[i, ], Xr, Yr, rts, ori)
          }, NA)
          if (any(bad)) wrong <- c(wrong, paste("seed", seed, rts, ori, "unit", which(bad)))
        }
      }
    }
  }
  expect_identical(wrong, character())
  expect_lte(gap, 1e-9)
  expect_gte(scores, 15000)
})

test_that("programs without a solution, zero outputs and fixed quantities", {
  ref <- list(X = cbind(c(2, 4, 6), c(3, 2, 5)), Y = matrix(c(2, 5, 6)))
  run <- function(x, y, rts, ori) {
    aw_dea(matrix(x, 1), matrix(y, 1), RTS = rts, ORIENTATION = ori, XREF = ref$X, YREF = ref$Y, SLACK = TRUE)
  }
  # More output than any combination makes; less input than any one needs.
  a <- run(c(5, 5), 9, "vrs", "in")
  expect_identical(a$eff, Inf)
  expect_true(all(is.na(a$lambda)), all(is.na(a$sx)))
  expect_identical(run(c(1, 1), 1, "vrs", "out")$eff, -Inf)
  expect_true(is.finite(run(c(5, 5), 9, "crs", "in")$eff))
  # Without an input that all reference units need, nothing can be made: 0
  # where making nothing is allowed, no solution where it is not.
  expect_identical(run(c(1, 0), 1, "crs", "out")$eff, 0)
  expect_identical(run(c(1, 0), 1, "vrs", "out")$eff, -Inf)
  # Reference units that work without the input make only the other output.
  a <- aw_dea(cbind(3, 0), cbind(1, 1), XREF = cbind(c(2, 2), c(0, 1)), YREF = cbind(c(4, 1), c(0, 5)),
              ORIENTATION = "out")
  expect_identical(a$eff, 0)
  # A unit without outputs.
  x <- c(1, 2, 3)
  y <- c(0, 2, 2)
  expect_identical(aw_dea(x, y, RTS = "crs")$eff, c(0, 1, 2 / 3))
  expect_identical(aw_dea(x, y, RTS = "crs", ORIENTATION = "out")$eff[1], Inf)
  # That unit has no solution when nobody works with inputs as small as its.
  expect_identical(aw_dea(1:3, c(0, 0, 0), ORIENTATION = "out", XREF = 2:3, YREF = 1:2)$eff, c(-Inf, Inf, Inf))
  expect_identical(aw_dea(1, 0, RTS = "drs", ORIENTATION = "out", XREF = 2, YREF = 1)$eff, Inf)
  # A fixed input as a negative output (Benchmarking's help page): the unit
  # is compared with combinations that use no more of it.
  staff <- c(4, 6, 8, 5, 9)
  beds <- c(10, 12, 10, 8, 11)
  made <- c(5, 9, 8, 4, 7)
  a <- aw_dea(staff, cbind(made, -beds), SLACK = TRUE)
  expect_lte(max(a$lambda %*% beds - beds), 1e-12)
  expect_true(all(a$eff >= aw_dea(staff, made)$eff - 1e-12))
  # A reference unit that needs none of the inputs, with a fixed quantity:
  # weights and multipliers prove each score, and where there is none lpSolve
  # finds none either.
  for (seed in 1:60) {
    set.seed(seed)
    r <- sample(2:5, 1)
    x <- matrix(c(0, runif(r)))
    y <- cbind(c(1, runif(r)) * 2048, -c(0.3, runif(r)))
    unit <- cbind(runif(1) * 2048, -runif(1))
    for (rts in c("crs", "irs")) {
      a <- aw_dea(1, unit, RTS = rts, XREF = x, YREF = y, SLACK = TRUE, DUAL = TRUE)
      expect_lte(dea_gap(a, matrix(1), unit, x, y), 1e-12)
      if (is.infinite(a$eff)) {
        skip_if_not_installed("lpSolve")
        b <- lpSolve::lp("min", x, rbind(t(y), 1), rep(">=", 3), c(unit, rts == "irs"))
        expect_equal(b$status, 2)
      }
    }
  }
})

test_that("units many orders of magnitude away from the reference units", {
  expect_equal(aw_dea(1e-6, 1, RTS = "crs", XREF = 1e4, YREF = 1)$eff, 1e10, tolerance = 1e-14)
  expect_equal(aw_dea(1, 1e10, RTS = "crs", ORIENTATION = "out", XREF = 1, YREF = 1)$eff, 1e-10, tolerance = 1e-14)
  # One input, one output, constant returns: the score is the unit's output
  # per input over the best one's.
  for (seed in 1:40) {
    set.seed(seed)
    r <- sample(2:9, 1)
    x <- 10^runif(5, -6, 6)
    y <- 10^runif(5, -6, 6)
    xr <- 10^runif(r, -6, 6)
    yr <- 10^runif(r, -6, 6)
    want <- (y / x) / max(yr / xr)
    expect_equal(aw_dea(x, y, RTS = "crs", XREF = xr, YREF = yr)$eff, want, tolerance = 1e-12)
    expect_equal(aw_dea(x, y, RTS = "crs", ORIENTATION = "out", XREF = xr, YREF = yr)$eff, 1 / want, tolerance = 1e-12)
  }
  # An amount that is small next to the other units' is still an amount: units
  # that need some of an input cannot be combined for a unit that has none.
  x <- cbind(1, 0)
  xr <- cbind(c(1, 1, 3), c(1e-9, 1e6, 0))
  for (rts in c("crs", "vrs", "drs", "irs")) {
    expect_identical(aw_dea(x, 1, RTS = rts, XREF = xr[1:2, ], YREF = c(5, 5))$eff, Inf)
    expect_equal(aw_dea(x, 1, RTS = rts, XREF = xr, YREF = c(5, 5, 1))$eff, 3, tolerance = 1e-14)
  }
  # Without a proof there is no score, but a message that names the unit.
  spec <- arwad:::aw_dea_spec(c(a = 1, b = 2), 1:2, "vrs", "in")
  expect_error(arwad:::aw_dea_eff(spec, matrix(c(1, -2))), "no reliable score for unit b")
})

test_that("amounts that are equal but for rounding count as equal", {
  # 0.1 + 0.2 is 0.3 and a little more in binary: both units use the same, and
  # the second makes twice as much.
  for (rts in c("crs", "vrs", "drs", "irs")) {
    expect_equal(aw_dea(c(0.3, 0.1 + 0.2), 1:2, RTS = rts, ORIENTATION = "out")$eff, c(2, 1), tolerance = 1e-14)
  }
  # Decimals have ties that their binary form breaks: the results are those of
  # the same table in whole numbers.
  for (seed in 1:24) {
    set.seed(seed)
    n <- sample(4:8, 1)
    X <- matrix(as.numeric(sample(6, 2 * n, TRUE)), n)
    Y <- matrix(as.numeric(sample(6, 2 * n, TRUE)), n)
    rts <- c("crs", "vrs", "drs", "irs")[1 + seed %% 4]
    ori <- c("in", "out")[1 + seed %/% 4 %% 2]
    a <- aw_dea(X, Y, rts, ori, SLACK = TRUE, DUAL = TRUE)
    b <- aw_dea(X / 10, Y / 10, rts, ori, SLACK = TRUE, DUAL = TRUE)
    expect_equal(b$eff, a$eff, tolerance = 1e-13)
    expect_lte(max(abs(b$sum - a$sum / 10)), 1e-13)
    expect_true(all(b$ux >= 0) && all(b$vy >= 0))
  }
  # A unit that is among the reference units is never without a solution, even
  # where inputs differ in the ninth digit only.
  x <- rbind(c(1 - 2.5e-9, 20), c(1, 1), c(1 - 5e-9, 2), c(1, 2))
  y <- c(0.5, 1e-6, 0, 1)
  for (rts in c("vrs", "irs")) {
    th <- arwad:::aw_dea_run(arwad:::aw_dea_spec(x, y, rts, "out"))
    expect_false(any(th == -1))
    expect_equal(aw_dea(x[2, , drop = FALSE], y[2], rts, "out", XREF = x, YREF = y)$eff, 1, tolerance = 1e-9)
  }
  # Two units that serve another one only together, one of them by a hair: the
  # exact score is e / (1e-6 + e). It must come out or be refused, never be 0.
  for (e in 10^-(6:12)) for (rts in c("vrs", "irs")) {
    a <- tryCatch(aw_dea(1, 1, rts, "out", XREF = c(1 + 1e-6, 1 - e), YREF = c(1, 0))$eff, error = conditionMessage)
    if (is.character(a)) expect_match(a, "no reliable score for unit 1") else {
      expect_gt(a, 0)
      expect_lte(abs(a - e / (1e-6 + e)), 1e-9)
    }
  }
})

test_that("the slack sum is the largest one, also when it needs weights that add up to more than one", {
  # By hand: 0.75 units of A, or 1.5 of B, make the unit's first output from
  # three quarters of its input. Weights adding up to at least 1 allow
  # everything from (0.5, 0.5) to (0, 1.5), and B leaves the most slack.
  A <- c(4, 4, 3)
  B <- c(2, 2, 5)
  ref <- rbind(A, B)
  for (rts in c("crs", "irs")) {
    z <- aw_dea(4, cbind(3, 2), RTS = rts, XREF = ref[, 1], YREF = ref[, 2:3], SLACK = TRUE)
    expect_equal(c(z$eff, z$lambda, z$sum), c(0.75, 0, 1.5, 5.5), tolerance = 1e-14)
  }
  z <- aw_dea(4, cbind(3, 2), RTS = "drs", XREF = ref[, 1], YREF = ref[, 2:3], SLACK = TRUE)
  expect_equal(c(z$eff, z$lambda, z$sum), c(0.75, 0.5, 0.5, 2), tolerance = 1e-14)
  # Unit 2 makes no more of the second output than unit 1, which uses 1 instead
  # of 4 and makes 3 instead of 1 of the first: score 1, slacks 3 and 2. Noise
  # in the twelfth digit, as in computed data, does not hide them.
  for (e in c(0, 1e-12, -1e-12)) {
    y <- cbind(c(3, 1, 2), c(4, 4 * (1 + e), 3))
    for (rts in c("vrs", "drs")) {
      z <- aw_dea(c(1, 4, 1), y, RTS = rts, ORIENTATION = "out", SLACK = TRUE)
      expect_equal(c(z$eff[2], z$sum[2]), c(1, 5), tolerance = 1e-11)
    }
  }
})

test_that("Benchmarking's tools work on the result", {
  skip_if_not_installed("Benchmarking")
  d <- dea_data(5)
  rownames(d$X) <- paste0("U", seq_len(nrow(d$X)))
  for (ori in c("in", "out")) {
    a <- aw_dea(d$X, d$Y, ORIENTATION = ori, SLACK = TRUE)
    b <- Benchmarking::dea(d$X, d$Y, ORIENTATION = ori)
    expect_named(a$eff, rownames(d$X))
    expect_equal(Benchmarking::peers(a), Benchmarking::peers(b), ignore_attr = TRUE)
    expect_equal(unname(a$lambda), unname(b$lambda), tolerance = 1e-8)
    expect_equal(Benchmarking::excess(a, d$X, d$Y), Benchmarking::excess(b, d$X, d$Y), tolerance = 1e-8)
    expect_equal(Benchmarking::slack(d$X, d$Y, a)$sum, a$sum, tolerance = 1e-6)
    expect_output(summary(a), "Number of firms with efficiency==1")
  }
  # A subset of the units as the technology, by number or logical index.
  i <- c(1, 3, 4)
  a <- aw_dea(d$X, d$Y, RTS = "crs", FRONT.IDX = i)
  expect_equal(a$eff, Benchmarking::dea(d$X, d$Y, RTS = "crs", FRONT.IDX = i)$eff, tolerance = 1e-9)
  expect_identical(aw_dea(d$X, d$Y, RTS = "crs", FRONT.IDX = seq_len(nrow(d$X)) %in% i), a)
  expect_identical(colnames(a$lambda), paste0("L_U", i))
  # Its slacks for a subset need XREF and YREF (ADR-0016, decision 5).
  a <- aw_dea(d$X, d$Y, RTS = "crs", FRONT.IDX = i, SLACK = TRUE)
  b <- Benchmarking::dea(d$X, d$Y, RTS = "crs", XREF = d$X[i, ], YREF = d$Y[i, , drop = FALSE], SLACK = TRUE)
  expect_equal(a$sum, b$sum, tolerance = 1e-6)
  expect_identical(aw_dea(d$X, d$Y, RTS = "crs", FRONT.IDX = setdiff(-seq_len(nrow(d$X)), -i), SLACK = TRUE), a)
  # Benchmarking's numeric codes.
  expect_identical(aw_dea(d$X, d$Y, RTS = 3, ORIENTATION = 2), aw_dea(d$X, d$Y, RTS = "crs", ORIENTATION = "out"))
})

test_that("aw_boot_dea() is Benchmarking::dea.boot() for the same seed", {
  skip_if_not_installed("Benchmarking")
  done <- 0
  for (seed in c(5, 7, 10, 12, 15, 17, 20, 22, 25, 30)) {
    d <- dea_data(seed)
    # dea.boot() 0.33 stops with an error for "irs".
    rts <- c("vrs", "crs", "drs")[seed %% 3 + 1]
    for (ori in c("in", "out")) {
      set.seed(seed)
      utils::capture.output(b <- tryCatch(suppressMessages(
        Benchmarking::dea.boot(d$X, d$Y, NREP = 20, RTS = rts, ORIENTATION = ori, alpha = 0.1)),
        error = function(e) NULL))
      s <- .Random.seed
      if (is.null(b)) {
        expect_error(aw_boot_dea(d$X, d$Y, NREP = 20, RTS = rts, ORIENTATION = ori), "every unit is efficient")
        next
      }
      done <- done + 1
      set.seed(seed)
      a <- aw_boot_dea(d$X, d$Y, NREP = 20, RTS = rts, ORIENTATION = ori, alpha = 0.1)
      lab <- paste("seed", seed, rts, ori)
      expect_identical(.Random.seed, s, label = lab)
      expect_identical(names(a), names(b))
      expect_identical(dimnames(a$conf.int), dimnames(b$conf.int))
      # In a few programs of the output orientation its solver stops 1e-9 to
      # 1e-6 short of the optimum, or without a solution (ADR-0016).
      off <- abs(a$boot - b$boot)
      expect_gte(mean(!is.na(off) & off <= 1e-9), 0.95, label = paste(lab, "replicates"))
      expect_lte(max(off, na.rm = TRUE), 1e-5, label = paste(lab, "replicates"))
      if (anyNA(off)) next
      for (k in c("eff", "eff.bc", "bias", "var", "conf.int", "eref")) {
        expect_lte(max(abs(a[[k]] - b[[k]])), if (max(off) <= 1e-9) 1e-9 else 1e-5, label = paste(lab, k))
      }
    }
  }
  expect_gte(done, 16)
})

test_that("the bootstrap follows Simar and Wilson's steps, also for increasing returns", {
  skip_if_not_installed("Benchmarking")
  d <- dea_data(10)
  n <- nrow(d$X)
  f <- Benchmarking::dea(d$X, d$Y, RTS = "irs")$eff
  E <- 1 / f
  r <- c(f[f < 1], 2 - f[f < 1])
  k <- sum(f < 1)
  h <- 0.9 * min(sd(r), IQR(r) / 1.349) * (2 * k)^(-1 / 5) * 2^(1 / 5) * (k / n)^(1 / 5) * sd(E) / sd(r)
  set.seed(4)
  want <- sapply(1:12, function(b) {
    be <- sample(c(E, 2 - E), n, TRUE)
    t <- mean(be) + (be + h * rnorm(n) - mean(be)) / sqrt(1 + h^2 / var(c(E, 2 - E)))
    t <- ifelse(t < 1, 2 - t, t)
    Benchmarking::dea(d$X, d$Y, RTS = "irs", XREF = d$X * t / E, YREF = d$Y)$eff
  })
  set.seed(4)
  a <- aw_boot_dea(d$X, d$Y, NREP = 12, RTS = "irs")
  expect_equal(a$boot, unname(want), tolerance = 1e-9)
  expect_equal(a$eff.bc, unname(1 / (2 * E - rowMeans(1 / want))), tolerance = 1e-9)
  expect_true(all(a$conf.int[, 1] < a$eff.bc & a$eff.bc < a$conf.int[, 2] + 1e-9))
  expect_output(print(a), "12 replicates; 95% intervals")
  # The number of processes does not change the result.
  set.seed(4)
  expect_identical(aw_boot_dea(d$X, d$Y, NREP = 12, RTS = "irs", cores = 2), a)
})

test_that("data that DEA cannot use are refused with a message", {
  x <- cbind(c(2, 3, 5), c(1, 2, 2))
  y <- c(1, 3, 4)
  bad <- x
  bad[2, 1] <- NA
  expect_error(aw_dea(bad, y), "X has missing or infinite values \\(unit 2\\)")
  expect_error(aw_dea(-x, y), "inputs must not be negative")
  expect_error(aw_dea(x, -y, ORIENTATION = "out"), "outputs must not be negative")
  expect_error(aw_dea(rbind(x, 0), c(y, 1)), "every unit needs a positive input \\(unit 4 has none\\)")
  expect_error(aw_dea(x, y[-1]), "same units")
  expect_error(aw_dea(x, y, RTS = "fdh"), "RTS must be one of")
  expect_error(aw_dea(x, y, ORIENTATION = "graph"), "ORIENTATION must be one of")
  expect_error(aw_dea(x, y, XREF = x), "together")
  expect_error(aw_dea(data.frame(a = c("u", "v", "w")), y), "not numbers")
  expect_error(aw_boot_dea(c(1, 2), c(1, 2), RTS = "crs"), "every unit is efficient")
  expect_warning(aw_boot_dea(c(1, 2, 3), c(1, 2, 2), RTS = "crs", NREP = 3), "only one unit is inefficient")
  expect_error(aw_dea(x, y, FRONT.IDX = c(TRUE, FALSE)), "FRONT.IDX must select reference units")
  for (n in list(1, NA, c(10, 20), Inf, "50")) expect_error(aw_boot_dea(x, y, NREP = n), "NREP must be a number")
  for (n in list(0, NA, NULL, 1:2)) expect_error(aw_boot_dea(x, y, NREP = 5, cores = n), "cores must be a number")
})
