# One-off check of aw_dea() against exact rational arithmetic (exact_lp.py), for what validate-dea.R leaves out
# (docs/adr/0016-dea.md, decision 3):
#   1. scores of a unit whose amounts and those of the reference units lie 3 to 18 orders of magnitude apart, where
#      rounding can decide: each must be right or refused with a message, never wrong;
#   2. the largest sum of slacks and the multipliers of whole analyses, with zeros, ties and other units of measure;
#   3. decimal amounts, whose ties their binary form breaks (0.1 + 0.2 and 0.3): the results must be those of the same
#      table in whole numbers;
#   4. whole numbers with noise of 1e-15 to 1e-11 of themselves, as computed data carry: the results must be those of the
#      table without noise;
#   5. amounts that differ from the third to the twelfth digit only: a score must be the exact one for amounts of the
#      unit within 2.5e-9 of those given, since rounding there can decide which units count as equal.
# Run from the repository root: Rscript research/dea/validate-exact.R (about six minutes). It needs Python 3 and an
# installed arwad, and writes research/dea/validate-exact.log.
library(arwad)
options(digits = 3, width = 120)
sink(file.path("research", "dea", "validate-exact.log"), split = TRUE)
cat("aw_dea() against exact arithmetic, run", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
cat("R ", R.version$major, ".", R.version$minor, "; arwad ", as.character(packageVersion("arwad")), "\n", sep = "")

settings <- expand.grid(ori = c("in", "out"), rts = c("crs", "vrs", "drs", "irs"), stringsAsFactors = FALSE)

# The programs of the units x, y against Xr, Yr as text for exact_lp.py (hexadecimal, so nothing is rounded), and its answers.
hex <- function(v) paste(sprintf("%a", v), collapse = " ")
programs <- function(X, Y, Xr, Yr, rts, ori) {
  ref <- apply(cbind(Xr, Yr), 1, hex)
  unlist(lapply(seq_len(nrow(X)), function(i) c(paste("case", i, rts, ori, nrow(Xr), ncol(X), ncol(Y)), hex(X[i, ]), hex(Y[i, ]), ref)))
}
exact <- function(txt, ori, slacks = FALSE) {
  f <- tempfile()
  writeLines(txt, f)
  r <- strsplit(system2("python", c(file.path("research", "dea", "exact_lp.py"), f, if (slacks) "--slacks"), stdout = TRUE), " ")
  word <- vapply(r, `[`, "", 2)
  v <- suppressWarnings(as.numeric(word))
  v[word == "infeasible"] <- ifelse(ori == "in", Inf, -Inf)[word == "infeasible"]
  v[word == "unbounded"] <- Inf
  data.frame(score = v, slack = suppressWarnings(as.numeric(vapply(r, `[`, "", 3))))
}
# The relative error of a result; 0 where both are zero or infinite, and Inf where only one of them is.
off <- function(a, v) {
  e <- ifelse(is.finite(v) & v != 0, abs(a / v - 1), ifelse(a == v, 0, Inf))
  ifelse(is.na(e), Inf, e)
}
# Gives every unit a positive input and an output.
complete <- function(M, size) {
  for (i in which(rowSums(M) == 0)) M[i, sample(ncol(M), 1)] <- size[i]
  M
}

cat("\n1. Amounts 3 to 18 orders of magnitude apart: 500 units, 8 settings each, against 2 to 14 other units\n")
txt <- list()
res <- list()
for (seed in 1:500) {
  set.seed(seed)
  n <- sample(2:14, 1) + 1
  m <- sample(1:4, 1)
  s <- sample(1:3, 1)
  width <- sample(c(3, 6, 9, 12, 15, 18), 1)
  size <- 10^runif(n, -width / 2, width / 2)
  X <- matrix(runif(n * m, 1, 10), n) * size
  Y <- matrix(runif(n * s, 1, 10), n) * size^runif(1, 0.5, 1)
  if (seed %% 3 == 0) {
    X[sample(length(X), length(X) %/% 5)] <- 0
    Y[sample(length(Y), length(Y) %/% 5)] <- 0
  }
  if (seed %% 5 == 0) {
    X <- X %*% diag(10^runif(m, -6, 6), m)
    Y <- Y %*% diag(10^runif(s, -6, 6), s)
  }
  X <- complete(X, size)
  Y <- complete(Y, size)
  for (k in seq_len(nrow(settings))) {
    x <- X[1, , drop = FALSE]
    y <- Y[1, , drop = FALSE]
    Xr <- X[-1, , drop = FALSE]
    Yr <- Y[-1, , drop = FALSE]
    a <- tryCatch(unname(aw_dea(x, y, settings$rts[k], settings$ori[k], XREF = Xr, YREF = Yr, FAST = TRUE)),
                  error = function(e) if (grepl("^no reliable score", conditionMessage(e))) NA else stop(e))
    res[[length(res) + 1]] <- data.frame(width = width, ori = settings$ori[k], mine = a)
    txt[[length(txt) + 1]] <- programs(x, y, Xr, Yr, settings$rts[k], settings$ori[k])
  }
}
res <- do.call(rbind, res)
v <- exact(unlist(txt), res$ori)$score
refused <- is.na(res$mine)
e <- off(res$mine, v)
by_width <- function(z) c(tapply(z, res$width, sum))
print(data.frame(orders = sort(unique(res$width)), programs = by_width(rep(1, length(v))), "no solution" = by_width(!is.finite(v)),
                 refused = by_width(refused), wrong = by_width(!refused & e > 1e-9), check.names = FALSE), row.names = FALSE)
cat("largest relative error of a score:", format(max(e[!refused]), digits = 2), "\n")

cat("\n2. Slacks and multipliers\n")
# ties: small whole numbers; else sizes up to 6 orders of magnitude apart. Other units of measure are powers of two, which
# leave every tie exact.
check <- function(seeds, ties) {
  txt <- list()
  res <- list()
  under <- 0
  for (seed in seeds) {
    set.seed(seed)
    n <- if (ties) sample(3:7, 1) else sample(3:12, 1)
    m <- if (ties) sample(1:2, 1) else sample(1:4, 1)
    s <- sample(1:3, 1)
    size <- if (ties) rep(1, n) else 10^(runif(n, -1, 1) * sample(c(0.25, 0.5, 1.5, 3), 1))
    X <- if (ties) matrix(as.numeric(sample(1:4, n * m, TRUE)), n) else matrix(runif(n * m, 1, 10), n) * size
    Y <- if (ties) matrix(as.numeric(sample(1:6, n * s, TRUE)), n) else matrix(runif(n * s, 1, 10), n) * size^runif(1, 0.5, 1)
    if (seed %% 4 == 1) {
      X <- ceiling(X)
      Y <- ceiling(Y)
    }
    if (seed %% 3 == 0) {
      X[sample(length(X), length(X) %/% 5)] <- 0
      Y[sample(length(Y), length(Y) %/% 5)] <- 0
    }
    if (seed %% 5 == 0) {
      X <- X %*% diag(2^sample(-10:10, m, TRUE), m)
      Y <- Y %*% diag(2^sample(-10:10, s, TRUE), s)
    }
    X <- complete(X, size)
    Y <- complete(Y, size)
    unit <- if (seed %% 2 == 0) seq_len(n) else 1:2          # among the reference units, or apart from them
    ref <- if (seed %% 2 == 0) seq_len(n) else 3:n
    x <- X[unit, , drop = FALSE]
    y <- Y[unit, , drop = FALSE]
    Xr <- X[ref, , drop = FALSE]
    Yr <- Y[ref, , drop = FALSE]
    for (k in seq_len(nrow(settings))) {
      rts <- settings$rts[k]
      ori <- settings$ori[k]
      a <- aw_dea(x, y, rts, ori, XREF = Xr, YREF = Yr, SLACK = TRUE, DUAL = TRUE)
      # The score that the multipliers give (?aw_dea), and by how much a reference unit undercuts them, relative to its terms.
      g <- if (rts == "crs") 0 * a$eff else drop(as.matrix(a$gamma) %*% switch(rts, vrs = c(-1, 1), drs = -1, irs = 1))
      A <- a$ux %*% t(Xr)
      B <- a$vy %*% t(Yr)
      side <- if (ori == "in") -g else g
      ok <- is.finite(a$eff) & a$eff > 0
      if (any(ok)) under <- max(under, -((A - B + side) / (abs(A) + abs(B) + abs(side)))[ok, ], na.rm = TRUE)
      res[[length(res) + 1]] <- data.frame(ori = ori, mine = unname(a$eff), sum = unname(a$sum),
                                           value = unname(g + if (ori == "in") rowSums(a$vy * y) else rowSums(a$ux * x)))
      txt[[length(txt) + 1]] <- programs(x, y, Xr, Yr, rts, ori)
    }
  }
  res <- do.call(rbind, res)
  v <- exact(unlist(txt), res$ori, slacks = TRUE)
  has <- is.finite(v$score) & v$score > 0
  cat(if (ties) "small whole numbers, ties everywhere:" else "sizes up to 6 orders of magnitude apart:", nrow(v), "programs,",
      sum(!is.finite(v$score)), "without a solution (all recognised:", paste0(all(res$mine[!is.finite(v$score)] == v$score[!is.finite(v$score)]), ")\n"))
  cat("  largest relative error: scores", format(max(off(res$mine, v$score)), digits = 2), "| sums of slacks",
      format(max(off(res$sum, v$slack)[has]), digits = 2), "(", sum(v$slack[has] == 0), "of", sum(has), "are zero ) | scores from the multipliers",
      format(max(off(res$value, v$score)[has]), digits = 2), "\n  multipliers undercut by a reference unit by at most", format(under, digits = 2), "of its terms\n")
}
check(1:140, ties = FALSE)
check(1:200, ties = TRUE)

cat("\n3. Decimal amounts, full of ties that their binary form breaks\n")
txt <- list()
res <- list()
for (seed in 1:500) {
  set.seed(seed)
  n <- sample(3:9, 1)
  m <- sample(1:3, 1)
  s <- sample(1:2, 1)
  part <- sample(c(10, 100, 1000, 30, 7), 1)
  top <- sample(c(4, 9, 40), 1)
  X <- matrix(as.numeric(sample(1:top, n * m, TRUE)), n)
  Y <- matrix(as.numeric(sample(1:top, n * s, TRUE)), n)
  if (seed %% 3 == 0) Y[sample(length(Y), length(Y) %/% 5)] <- 0
  if (seed %% 5 == 0) X[sample(length(X), length(X) %/% 6)] <- 0
  X <- complete(X, rep(1, n))
  Y <- complete(Y, rep(1, n))
  unit <- if (seed %% 2 == 0) seq_len(n) else 1:2
  ref <- if (seed %% 2 == 0) seq_len(n) else 3:n
  x <- X[unit, , drop = FALSE]
  y <- Y[unit, , drop = FALSE]
  Xr <- X[ref, , drop = FALSE]
  Yr <- Y[ref, , drop = FALSE]
  for (k in seq_len(nrow(settings))) {
    a <- aw_dea(x / part, y / part, settings$rts[k], settings$ori[k], XREF = Xr / part, YREF = Yr / part, SLACK = TRUE, DUAL = TRUE)
    res[[length(res) + 1]] <- data.frame(ori = settings$ori[k], mine = unname(a$eff), sum = unname(a$sum) * part, least = suppressWarnings(min(a$ux, a$vy, na.rm = TRUE)))
    txt[[length(txt) + 1]] <- programs(x, y, Xr, Yr, settings$rts[k], settings$ori[k])
  }
}
res <- do.call(rbind, res)
v <- exact(unlist(txt), res$ori, slacks = TRUE)
has <- is.finite(v$score) & v$score > 0
cat(nrow(v), "programs; largest relative error: scores", format(max(off(res$mine, v$score)), digits = 2), "| sums of slacks",
    format(max(off(res$sum, v$slack)[has]), digits = 2), "| smallest multiplier", min(res$least), "\n")

cat("\n4. Whole numbers with noise, as in computed data\n")
txt <- list()
res <- list()
for (seed in 1:300) {
  set.seed(seed)
  n <- sample(4:9, 1)
  m <- sample(1:3, 1)
  s <- sample(1:2, 1)
  top <- sample(c(4, 9, 40), 1)
  X <- matrix(as.numeric(sample(1:top, n * m, TRUE)), n)
  Y <- matrix(as.numeric(sample(1:top, n * s, TRUE)), n)
  noise <- 10^-(15 - seed %% 5)
  Xn <- X * (1 + noise * matrix(runif(n * m, -1, 1), n))
  Yn <- Y * (1 + noise * matrix(runif(n * s, -1, 1), n))
  for (k in seq_len(nrow(settings))) {
    a <- aw_dea(Xn, Yn, settings$rts[k], settings$ori[k], SLACK = TRUE)
    res[[length(res) + 1]] <- data.frame(noise = noise, ori = settings$ori[k], mine = unname(a$eff), sum = unname(a$sum))
    txt[[length(txt) + 1]] <- programs(X, Y, X, Y, settings$rts[k], settings$ori[k])
  }
}
res <- do.call(rbind, res)
v <- exact(unlist(txt), res$ori, slacks = TRUE)
by_noise <- function(z, f) c(tapply(z, res$noise, f))
print(data.frame(noise = sort(unique(res$noise)), programs = by_noise(res$mine, length), "largest error of a score" = by_noise(off(res$mine, v$score), max),
                 "of a sum of slacks" = by_noise(abs(res$sum - v$slack) / pmax(v$slack, 1), max), check.names = FALSE), row.names = FALSE)

cat("\n5. Amounts that differ from the third to the twelfth digit only\n")
txt <- list()
res <- list()
for (seed in 1:200) {
  set.seed(seed)
  n <- sample(2:9, 1)
  m <- sample(1:3, 1)
  s <- sample(1:2, 1)
  near <- function() {
    gap <- 10^-runif(1, 3, 12)
    runif(1, 1, 10) * (1 + gap * if (runif(1) < 0.5) sample(-5:5, n, TRUE) else rnorm(n))
  }
  X <- vapply(seq_len(m), function(i) if (i == 1 || runif(1) < 0.4) near() else runif(n, 1, 20), numeric(n))
  Y <- vapply(seq_len(s), function(i) switch(sample(3, 1), near(), runif(n, 1, 20), 10^-runif(n, 0, 6)), numeric(n))
  if (seed %% 5 == 0) X <- X %*% diag(10^runif(m, -6, 6), m)
  unit <- if (seed %% 2 == 0 || n < 4) seq_len(n) else 1:2
  ref <- if (seed %% 2 == 0 || n < 4) seq_len(n) else 3:n
  x <- X[unit, , drop = FALSE]
  y <- Y[unit, , drop = FALSE]
  Xr <- X[ref, , drop = FALSE]
  Yr <- Y[ref, , drop = FALSE]
  for (k in seq_len(nrow(settings))) {
    # The kernel's own answers (-1: no solution, -2: refused): aw_dea() would stop at the first unit without a proof.
    ori <- settings$ori[k]
    th <- drop(arwad:::aw_dea_run(arwad:::aw_dea_spec(x, y, settings$rts[k], ori, Xr, Yr)))
    mine <- if (ori == "in") ifelse(th == -1, Inf, th) else ifelse(th == -1, -Inf, 1 / th)
    mine[th == -2] <- NA
    res[[length(res) + 1]] <- data.frame(ori = ori, own = length(ref) == n, mine = mine)
    # Row by row the amounts as they are, a little looser and a little tighter.
    for (q in c(0, 2.5e-9, -2.5e-9)) txt[[length(txt) + 1]] <- programs(x * (1 + q), y * (1 - q), Xr, Yr, settings$rts[k], ori)
  }
}
sizes <- vapply(res, nrow, 1L)
at <- rep(seq_along(res), 3 * sizes)
v <- exact(unlist(txt), rep(vapply(res, function(r) r$ori[1], ""), 3 * sizes))$score
v <- do.call(rbind, lapply(split(v, at), matrix, ncol = 3))
res <- do.call(rbind, res)
low <- pmin(v[, 2], v[, 3])
high <- pmax(v[, 2], v[, 3])
refused <- is.na(res$mine)
wrong <- !refused & !(res$mine >= low * (1 - 1e-9) & res$mine <= high * (1 + 1e-9))
cat(nrow(v), "programs;", sum(refused), "refused;", sum(wrong), "outside the exact scores for amounts within 2.5e-9 of those given;",
    sum(res$own & !refused & !is.finite(res$mine)), "without a solution for a unit among the reference units;",
    sum(!refused & off(res$mine, v[, 1]) > 1e-9), "more than 1e-9 from the exact score of the amounts as they are\n")
sink()
