# Phase 2, DEA: which program is right where the replicate scores of
# Benchmarking::dea.boot() and aw_boot_dea() in dea_boot_rounds.R differ by more
# than 1e-9? Each of these linear programs is rebuilt from the same random
# numbers and solved in exact fractions (research/dea/exact_lp.py).
# Usage (from the repository root, with ARWAD_GOOSE set, Benchmarking installed
# and Python 3 on the path):
#   Rscript bench/phase2/dea_boot_differences.R
# Writes bench/phase2/dea_boot_differences.csv; REPORT.md interprets it.

suppressPackageStartupMessages({
  library(arwad)
  library(Benchmarking)
})
nrep <- 2000L
# The data of dea_boot_rounds.R with 100 and 200 units (with 50 units no score differs by more than 1e-9).
make <- function(n, m, s) {
  set.seed(n)
  X <- matrix(runif(n * m, 10, 100), n)
  list(X = X, Y = sapply(seq_len(s), function(r) exp(rowMeans(log(X)))^(1 - 0.2 * (r - 1)) * runif(n, 0.4, 1)))
}
# What each replicate multiplies the reference units' inputs by (?aw_boot_dea, input orientation).
factors <- function(eff, B) {
  E <- 1 / eff
  n <- length(E)
  off <- eff[abs(E - 1) > 1e-6]
  r <- c(off, 2 - off)
  h <- 0.9 * min(sd(r), IQR(r) / 1.349) * (2 * length(off))^(-1 / 5) * 2^(1 / 5) * (length(off) / n)^(1 / 5) * sd(E) / sd(r)
  sapply(seq_len(B), function(b) {
    be <- sample(c(E, 2 - E), n, TRUE)
    t <- mean(be) + (be + h * rnorm(n) - mean(be)) / sqrt(1 + h^2 / var(c(E, 2 - E)))
    ifelse(t < 1, 2 - t, t) / E
  })
}
hex <- function(v) paste(sprintf("%a", v), collapse = " ")
res <- NULL
for (d in list(make(100, 3, 2), make(200, 3, 2))) {
  set.seed(123)
  utils::capture.output(b <- suppressWarnings(dea.boot(d$X, d$Y, NREP = nrep, RTS = "vrs", ORIENTATION = "in")))
  set.seed(123)
  a <- aw_boot_dea(d$X, d$Y, NREP = nrep, RTS = "vrs", ORIENTATION = "in")
  set.seed(123)
  M <- factors(a$eff, nrep)
  at <- which(abs(a$boot / b$boot - 1) > 1e-9, arr.ind = TRUE)
  f <- tempfile()
  writeLines(unlist(lapply(seq_len(nrow(at)), function(k) {
    i <- at[k, 1L]
    c(paste("case", k, "vrs", "in", nrow(d$X), ncol(d$X), ncol(d$Y)), hex(d$X[i, ]), hex(d$Y[i, ]),
      apply(cbind(d$X * M[, at[k, 2L]], d$Y), 1L, hex))
  })), f)
  exact <- as.numeric(vapply(strsplit(system2("python", c("research/dea/exact_lp.py", f), stdout = TRUE), " "), `[`, "", 2L))
  res <- rbind(res, data.frame(units = nrow(d$X), unit = at[, 1L], replicate = at[, 2L], exact = sprintf("%.17g", exact),
                               arwad_error = signif(abs(a$boot[at] / exact - 1), 2),
                               benchmarking_error = signif(abs(b$boot[at] / exact - 1), 2)))
}
utils::write.csv(res, file.path("bench", "phase2", "dea_boot_differences.csv"), row.names = FALSE)
cat(nrow(res), "scores differ by more than 1e-9; largest relative error: Arwad", max(res$arwad_error), "| Benchmarking",
    max(res$benchmarking_error), "\n")
