# Phase 2, DEA: Benchmarking::dea.boot() against aw_boot_dea(), the smoothed
# bootstrap of Simar and Wilson (1998) with 2,000 replicates (variable returns
# to scale, input orientation), on simulated data of 50, 100 and 200 units.
# Three rounds, Benchmarking first in each, memory freed between runs; one
# core each, and Arwad also on all cores, an option dea.boot() does not have.
# Both start from the same seed and so solve the same programs: every
# replicate score of Arwad is compared with Benchmarking's, and the state of
# the random-number generator after the call.
# Figures: Benchmarking's fastest run against Arwad's median (ADR-0006).
# Usage (from the repository root, with ARWAD_GOOSE set and Benchmarking
# installed):
#   Rscript bench/phase2/dea_boot_rounds.R
# Writes bench/phase2/dea_boot_rounds.csv; REPORT.md interprets it.

suppressPackageStartupMessages({
  library(arwad)
  library(Benchmarking)
})
options(arwad.cache_dir = file.path(tempdir(), "arwad-bench-cache"), width = 120)
stopifnot(aw_toolchain()$ok)
nrep <- 2000L
cores <- parallel::detectCores()

# Inputs uniform on 10 to 100; outputs from their geometric mean times an
# efficiency uniform on 0.4 to 1 (the data of research/dea/validate-dea.R).
make <- function(n, m, s) {
  set.seed(n)
  X <- matrix(runif(n * m, 10, 100), n)
  list(X = X, Y = sapply(seq_len(s), function(r) exp(rowMeans(log(X)))^(1 - 0.2 * (r - 1)) * runif(n, 0.4, 1)))
}
sets <- list(make(50, 2, 1), make(100, 3, 2), make(200, 3, 2))
time_run <- function(f) {
  set.seed(123)
  t <- system.time(utils::capture.output(out <- suppressWarnings(f())))[["elapsed"]]
  list(t = t, out = out, state = .Random.seed)
}

# The engine's build, in a fresh cache; not part of the times below.
cold <- system.time(aw_boot_dea(sets[[1]]$X, sets[[1]]$Y, NREP = 100L))[["elapsed"]]
info <- NULL
utils::capture.output(info <- aw_explain(arwad:::aw_state$dea))
stopifnot(sum(info$bailouts) == 0L)
cat("first call, engine built from scratch:", round(cold, 1), "s\n")

res <- NULL
for (r in 1:3) for (d in sets) {
  b <- time_run(function() dea.boot(d$X, d$Y, NREP = nrep, RTS = "vrs", ORIENTATION = "in"))
  invisible(gc())
  a <- time_run(function() aw_boot_dea(d$X, d$Y, NREP = nrep, RTS = "vrs", ORIENTATION = "in"))
  invisible(gc())
  p <- time_run(function() aw_boot_dea(d$X, d$Y, NREP = nrep, RTS = "vrs", ORIENTATION = "in", cores = cores))
  gap <- abs(a$out$boot / b$out$boot - 1)
  res <- rbind(res, data.frame(
    round = r, units = nrow(d$X), inputs = ncol(d$X), outputs = ncol(d$Y), programs = nrow(d$X) * nrep,
    benchmarking_s = round(b$t, 2), arwad_s = round(a$t, 2), arwad_all_cores_s = round(p$t, 2),
    within_1e9 = sum(gap <= 1e-9, na.rm = TRUE), unsolved = sum(is.na(gap)),
    largest_difference = signif(max(gap, na.rm = TRUE), 2),
    corrected_scores = signif(max(abs(a$out$eff.bc / b$out$eff.bc - 1)), 2),
    same_state = identical(a$state, b$state), same_all_cores = identical(a$out$boot, p$out$boot)))
  rm(a, b, p, gap)
  invisible(gc())
  print(res[nrow(res), ], row.names = FALSE)
  utils::write.csv(res, file.path("bench", "phase2", "dea_boot_rounds.csv"), row.names = FALSE)
}
info <- NULL
utils::capture.output(info <- aw_explain(arwad:::aw_state$dea))
stopifnot(sum(info$bailouts) == 0L)
cat("\nBenchmarking's fastest run against Arwad's median, one core and", cores, "cores:\n")
for (n in unique(res$units)) {
  q <- res[res$units == n, ]
  cat(sprintf("%d units: %.1f s against %.2f s (%.1f times faster) and %.2f s (%.1f times)\n", n, min(q$benchmarking_s),
              stats::median(q$arwad_s), min(q$benchmarking_s) / stats::median(q$arwad_s),
              stats::median(q$arwad_all_cores_s), min(q$benchmarking_s) / stats::median(q$arwad_all_cores_s)))
}
cat(R.version.string, "| arwad", as.character(packageVersion("arwad")), "| Benchmarking",
    as.character(packageVersion("Benchmarking")), "| lpSolveAPI", as.character(packageVersion("lpSolveAPI")), "|",
    utils::sessionInfo()$running, "\n")
