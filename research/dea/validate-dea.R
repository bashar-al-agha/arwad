# One-off validation of aw_dea() and aw_boot_dea() (docs/adr/0016-dea.md) beyond the unit tests:
#   1. scores against Benchmarking::dea() and deaR::model_basic();
#   2. scores against exact rational arithmetic (exact_lp.py): the programs on which Arwad and Benchmarking differ
#      most, and programs drawn at random, also without a solution;
#   3. the smoothed bootstrap against Benchmarking::dea.boot() from the same seed, the replicates that differ most
#      again in exact arithmetic;
#   4. the electricity plants of Simar and Wilson (1998), against deaR::bootstrap_basic() (other random numbers);
#   5. run times (informal, one run each, development laptop; not a benchmark).
# Run from the repository root: Rscript research/dea/validate-dea.R (about five minutes). It needs Benchmarking, deaR, Python
# and an installed arwad, and writes research/dea/validate-dea.log.
suppressWarnings(suppressPackageStartupMessages({
  library(Benchmarking)
  library(deaR)
  library(arwad)
}))
options(digits = 4, width = 120)
sink(file.path("research", "dea", "validate-dea.log"), split = TRUE)
cat("aw_dea() and aw_boot_dea(), run", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
cat("R ", R.version$major, ".", R.version$minor, "; arwad ", as.character(packageVersion("arwad")), "; Benchmarking ",
    as.character(packageVersion("Benchmarking")), "; deaR ", as.character(packageVersion("deaR")), "\n", sep = "")

# The generators of the unit tests: ordinary and hard data.
src <- readLines(file.path("r", "tests", "testthat", "test-dea.R"))
eval(parse(text = src[grep("^dea_rts <- ", src):(grep("^# How far the returned", src) - 1)]))
quiet <- function(e) {
  v <- NULL
  utils::capture.output(v <- suppressWarnings(suppressMessages(e)))
  v
}

# Programs for exact_lp.py, and its scores.
hex <- function(v) paste(sprintf("%a", v), collapse = " ")
program <- function(x, y, Xr, Yr, rts, ori) {
  list(rts = rts, ori = ori, txt = c(paste(nrow(Xr), length(x), length(y)), hex(x), hex(y), apply(cbind(Xr, Yr), 1, hex)))
}
exact <- function(programs) {
  f <- tempfile()
  writeLines(unlist(lapply(seq_along(programs), function(i) {
    p <- programs[[i]]
    c(paste("case", i, p$rts, p$ori, p$txt[1]), p$txt[-1])
  })), f)
  s <- sub("^[^ ]+ ", "", system2("python", c(file.path("research", "dea", "exact_lp.py"), f), stdout = TRUE))
  ori <- vapply(programs, `[[`, "", "ori")
  v <- suppressWarnings(as.numeric(s))
  v[s == "infeasible"] <- ifelse(ori == "in", Inf, -Inf)[s == "infeasible"]
  v[s == "unbounded"] <- Inf
  v
}

cat("\n1. Scores, 120 data sets, 8 settings each\n")
worst <- list()
n <- 0
top <- c(ordinary = 0, hard = 0)
over <- c(ordinary = 0, hard = 0)
unsolved <- 0
for (seed in 1:60) for (kind in names(top)) {
  d <- if (kind == "ordinary") dea_data(seed) else dea_hard(seed)
  for (rts in dea_rts) for (ori in c("in", "out")) {
    a <- aw_dea(d$X, d$Y, RTS = rts, ORIENTATION = ori, FAST = TRUE)
    b <- quiet(dea(d$X, d$Y, RTS = rts, ORIENTATION = ori, FAST = TRUE))
    e <- abs(a - b) / pmax(1, abs(b))
    unsolved <- unsolved + sum(!is.finite(b))
    e[!is.finite(e)] <- 0
    n <- n + length(e)
    top[kind] <- max(top[kind], e)
    over[kind] <- over[kind] + sum(e > 1e-9)
    i <- which.max(e)
    worst[[length(worst) + 1]] <- c(program(d$X[i, ], d$Y[i, ], d$X, d$Y, rts, ori), diff = e[i], mine = a[i], ref = b[i])
  }
}
cat(n, "scores; largest relative difference from Benchmarking::dea():", format(top["ordinary"], digits = 2),
    "on ordinary data,", format(top["hard"], digits = 2), "on hard data;", sum(over), "above 1e-9;", unsolved,
    "not solved by Benchmarking\n")
top <- 0
for (seed in seq(4, 60, 4)) {
  d <- dea_data(seed)
  dd <- make_deadata(data.frame(unit = seq_len(nrow(d$X)), d$X, d$Y), ni = ncol(d$X), no = ncol(d$Y))
  for (rts in c("crs", "vrs")) for (ori in c("in", "out")) {
    f <- efficiencies(quiet(model_basic(dd, orientation = if (ori == "in") "io" else "oo", rts = rts)))
    top <- max(top, abs(aw_dea(d$X, d$Y, RTS = rts, ORIENTATION = ori, FAST = TRUE) / unname(f) - 1))
  }
}
cat("largest relative difference from deaR::model_basic(), 15 data sets, crs and vrs:", format(top, digits = 2), "\n")

cat("\n2. Exact arithmetic\n")
worst <- worst[order(-vapply(worst, `[[`, 1, "diff"))][1:30]
v <- exact(worst)
cat("the 30 programs with the largest differences: Arwad is within", format(max(abs(vapply(worst, `[[`, 1, "mine") - v)), digits = 2),
    "of the exact score, Benchmarking within", format(max(abs(vapply(worst, `[[`, 1, "ref") - v)), digits = 2), "\n")
drawn <- list()
mine <- numeric()
for (seed in 1:60) for (g in 1:2) for (own in c(TRUE, FALSE)) {
  d <- if (g == 1) dea_data(seed) else dea_hard(seed)
  k <- nrow(d$X)
  set.seed(seed + 77)
  if (!own && k < 6) next
  ref <- if (own) seq_len(k) else sample(k, max(2, k %/% 3))
  i <- if (own) sample(k, 1) else sample(setdiff(seq_len(k), ref), 1)
  rts <- sample(dea_rts, 1)
  ori <- sample(c("in", "out"), 1)
  Xr <- d$X[ref, , drop = FALSE]
  Yr <- d$Y[ref, , drop = FALSE]
  drawn[[length(drawn) + 1]] <- program(d$X[i, ], d$Y[i, ], Xr, Yr, rts, ori)
  mine <- c(mine, aw_dea(d$X[i, , drop = FALSE], d$Y[i, , drop = FALSE], RTS = rts, ORIENTATION = ori, XREF = Xr,
                         YREF = Yr, FAST = TRUE))
}
v <- exact(drawn)
fin <- is.finite(v) & is.finite(mine)
cat(length(v), "programs drawn at random (half against a separate group of units):", sum(fin),
    "scores within", format(max((abs(mine - v) / pmax(1, abs(v)))[fin]), digits = 2), "(relative) of the exact one;",
    sum(!fin), "programs without a finite score,", sum(mine[!fin] == v[!fin]), "with the exact status\n")

cat("\n3. Bootstrap from the same seed, 60 data sets, crs, vrs and drs, both orientations\n")
# dea.boot() 0.33 stops for "irs". The pseudo data of replicate b, as in ?aw_boot_dea.
draws <- function(eff, ori, B) {
  E <- if (ori == "in") 1 / eff else eff
  k <- length(E)
  off <- eff[abs(E - 1) > 1e-6]
  r <- c(off, 2 - off)
  h <- 0.9 * min(sd(r), IQR(r) / 1.349) * (2 * length(off))^(-1 / 5) * 2^(1 / 5) * (length(off) / k)^(1 / 5) * sd(E) / sd(r)
  sapply(seq_len(B), function(b) {
    be <- sample(c(E, 2 - E), k, TRUE)
    t <- mean(be) + (be + h * rnorm(k) - mean(be)) / sqrt(1 + h^2 / var(c(E, 2 - E)))
    t <- ifelse(t < 1, 2 - t, t)
    if (ori == "in") t / E else E / t
  })
}
cnt <- c(runs = 0, state = 0, scores = 0, within = 0, unsolved = 0)
worst <- list()
for (seed in 1:60) {
  d <- dea_data(seed)
  if (seed %% 5 == 3) d$Y <- pmax(d$Y, 1)
  for (rts in c("crs", "vrs", "drs")) for (ori in c("in", "out")) {
    set.seed(seed)
    b <- tryCatch(quiet(dea.boot(d$X, d$Y, NREP = 25, RTS = rts, ORIENTATION = ori)), error = function(e) NULL)
    s <- .Random.seed
    if (is.null(b)) next
    set.seed(seed)
    a <- quiet(aw_boot_dea(d$X, d$Y, NREP = 25, RTS = rts, ORIENTATION = ori))
    e <- abs(a$boot - b$boot)
    cnt <- cnt + c(1, identical(s, .Random.seed), length(e), sum(e <= 1e-9, na.rm = TRUE), sum(is.na(e)))
    e[is.na(e)] <- 0
    i <- which.max(e)
    set.seed(seed)
    M <- draws(a$eff, ori, 25)[, col(e)[i]]
    u <- row(e)[i]
    worst[[length(worst) + 1]] <- c(program(d$X[u, ], d$Y[u, ], if (ori == "in") d$X * M else d$X,
                                            if (ori == "in") d$Y else d$Y * M, rts, ori),
                                    diff = e[i], mine = a$boot[i], ref = b$boot[i])
  }
}
cat(cnt["runs"], "bootstraps,", cnt["state"], "with the same random-number state afterwards;", cnt["scores"], "replicate scores,",
    cnt["within"], "within 1e-9,", cnt["unsolved"], "not solved by Benchmarking\n")
worst <- worst[order(-vapply(worst, `[[`, 1, "diff"))][1:30]
v <- exact(worst)
cat("the largest difference of each of the 30 most different bootstraps: Arwad is within",
    format(max(abs(vapply(worst, `[[`, 1, "mine") - v)), digits = 2), "of the exact score, Benchmarking within",
    format(max(abs(vapply(worst, `[[`, 1, "ref") - v)), digits = 2), "\n")

cat("\n4. The 19 electricity plants of Simar and Wilson (1998), constant returns, input orientation\n")
data(Electric_plants)
X <- as.matrix(Electric_plants[, c("Labor", "Fuel", "Capital")])
Y <- as.matrix(Electric_plants[, "Output", drop = FALSE])
rownames(X) <- as.character(Electric_plants$Plant)
set.seed(1)
a <- aw_boot_dea(X, Y, RTS = "crs")
set.seed(1)
t2 <- system.time(b <- quiet(bootstrap_basic(make_deadata(Electric_plants, ni = 3, no = 1), orientation = "io", rts = "crs",
                                             B = 1000, h = "h2")))[[3]]
print(data.frame(score = a$eff, arwad = a$eff.bc, deaR = unname(b$score_bc), lower = a$conf.int[, 1], lower_deaR = b$CI[, 1],
                 upper = a$conf.int[, 2], upper_deaR = b$CI[, 2]))
cat("largest difference in the corrected scores", format(max(abs(a$eff.bc - unname(b$score_bc))), digits = 2),
    "(2,000 and 1,000 replicates, different random numbers)\n")

cat("\n5. Seconds for the bootstrap with 2,000 replicates, vrs, input orientation (informal, one run each)\n")
cat("electricity plants: deaR", round(2 * t2, 1), "(from 1,000 replicates)\n")
for (z in list(c(50, 2, 1), c(100, 3, 2), c(200, 3, 2))) {
  set.seed(z[1])
  X <- matrix(runif(z[1] * z[2], 10, 100), z[1])
  Y <- sapply(seq_len(z[3]), function(r) exp(rowMeans(log(X)))^(1 - 0.2 * (r - 1)) * runif(z[1], 0.4, 1))
  part <- 100
  t1 <- system.time(aw_boot_dea(X, Y))[[3]]
  t2 <- system.time(quiet(dea.boot(X, Y, NREP = part)))[[3]] * 2000 / part
  cat(z[1], "units,", z[2], "inputs,", z[3], "outputs: Arwad", round(t1, 1), "on one core, Benchmarking about", round(t2),
      "(from", part, "replicates)\n")
}
sink()
