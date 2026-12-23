# Phase 2, panel models: the bootstrap over units, aw_boot_panel(), against
# loops in R, for fixed effects, random effects (Swamy-Arora) and two-way fixed
# effects, 1,000 resamples each, on simulated unbalanced panels of 100 and 500
# units over 10 periods (one row in five missing) with four regressors.
# Contenders, all on the same resamples (same seed) and one core:
#   plm loop   plm::plm() on the rows of the drawn units: what users write;
#   QR loop    .lm.fit() on those rows' deviations from the units' means, which
#              are computed once: the fastest plain way, fixed effects only;
#   GNU R      aw_boot_panel() with its kernel run by GNU R, 100 units only: what
#              the method gains without compiling;
#   Arwad      aw_boot_panel(), native code.
# Three rounds, plm first in each, memory freed between runs. Arwad and the QR
# loop finish in fractions of a second, so each of their times is the median of
# ten calls. Every coefficient of every resample is compared with plm's, and the
# state of the random-number generator after the call.
# Figures: plm's fastest run against Arwad's median (ADR-0006).
# Usage (from the repository root, with ARWAD_GOOSE set and plm installed):
#   Rscript bench/phase2/panel_boot_rounds.R
# Writes bench/phase2/panel_boot_rounds.csv; REPORT.md interprets it.

suppressPackageStartupMessages({
  library(arwad)
  library(plm)
})
options(arwad.cache_dir = file.path(tempdir(), "arwad-bench-cache"), width = 150)
stopifnot(aw_toolchain()$ok)
B <- 1000L
rounds <- as.integer(Sys.getenv("ROUNDS", "3"))
index <- c("id", "yr")
f <- y ~ x1 + x2 + x3 + x4

make <- function(n, p = 10L) {
  set.seed(n)
  d <- data.frame(id = rep(seq_len(n), each = p), yr = rep(seq_len(p), n))
  for (k in 1:4) d[[paste0("x", k)]] <- rnorm(n * p) + rnorm(n)[d$id] + rnorm(p)[d$yr]
  d$y <- d$x1 + 0.5 * d$x2 + rnorm(n)[d$id] + rnorm(p)[d$yr] + rnorm(n * p)
  d <- d[sort(sample.int(n * p, 0.8 * n * p)), ]
  rownames(d) <- NULL
  d
}
sets <- list(make(100L), make(500L))
models <- list("fixed effects" = c("individual", "within"), "random effects" = c("individual", "random"),
               "two-way fixed effects" = c("twoways", "within"))

plm_loop <- function(d, m) {
  rows <- split(seq_len(nrow(d)), d$id)
  G <- length(rows)
  out <- NULL
  for (b in seq_len(B)) {
    i <- sample.int(G, replace = TRUE)
    e <- d[unlist(rows[i], use.names = FALSE), ]
    e$id <- rep(seq_len(G), lengths(rows[i]))
    cf <- coef(plm(f, data = e, index = index, effect = m[1L], model = m[2L]))
    if (is.null(out)) out <- matrix(0, B, length(cf))
    out[b, ] <- cf
  }
  out
}
qr_loop <- function(d) {
  X <- as.matrix(d[paste0("x", 1:4)])
  X <- X - (rowsum(X, d$id) / tabulate(d$id))[d$id, ]
  y <- d$y - ave(d$y, d$id)
  rows <- split(seq_len(nrow(d)), d$id)
  G <- length(rows)
  out <- matrix(0, B, 4L)
  for (b in seq_len(B)) {
    at <- unlist(rows[sample.int(G, replace = TRUE)], use.names = FALSE)
    out[b, ] <- .lm.fit(X[at, ], y[at])$coefficients
  }
  out
}
time_run <- function(fun, calls = 1L) {
  invisible(gc())
  t <- numeric(calls)
  for (k in seq_len(calls)) {
    set.seed(123)
    t0 <- Sys.time()
    out <- fun()
    t[k] <- as.numeric(Sys.time() - t0, units = "secs")
  }
  list(t = stats::median(t), out = out, state = .Random.seed)
}
# The same call with the kernel left to GNU R.
in_r <- function(fun) {
  unit <- arwad:::aw_panel_unit
  on.exit(utils::assignInNamespace("aw_panel_unit", unit, "arwad"))
  utils::assignInNamespace("aw_panel_unit", function(which, secs) if (which == "sum") arwad:::aw_panel_sum_kernel else arwad:::aw_panel_re_kernel, "arwad")
  fun()
}

# The engine's two kernels, built in a fresh cache; not part of the times below.
cold <- c(sum = 0, re = 0)
for (k in names(cold)) {
  cold[[k]] <- system.time({
    fit <- aw_panel(f, sets[[1L]], model = if (k == "re") "random" else "within", index = index)
    # A job large enough to be compiled.
    arwad:::aw_panel_unit(k, 1e6)
    aw_boot_panel(fit, 10L)
  })[["elapsed"]]
}
cat("first call, kernels built from scratch:", round(cold, 1), "s\n")

res <- NULL
for (r in seq_len(rounds)) for (d in sets) for (nm in names(models)) {
  m <- models[[nm]]
  p <- time_run(function() plm_loop(d, m))
  q <- if (nm == "fixed effects") time_run(function() qr_loop(d), 10L)
  boot <- function() aw_boot_panel(aw_panel(f, d, m[1L], m[2L], index), B)$replicates
  g <- if (nrow(d) <= 1000L) time_run(function() in_r(boot))
  a <- time_run(boot, 10L)
  stopifnot(is.null(g) || identical(g$out, a$out))
  res <- rbind(res, data.frame(
    round = r, model = nm, units = length(unique(d$id)), rows = nrow(d), resamples = B,
    plm_s = round(p$t, 2), qr_loop_s = if (is.null(q)) NA else round(q$t, 3), kernel_in_r_s = if (is.null(g)) NA else round(g$t, 3), arwad_s = round(a$t, 4),
    largest_difference = signif(max(abs(a$out / p$out - 1)), 2), same_state = identical(a$state, p$state)))
  rm(p, q, g, a)
  print(res[nrow(res), ], row.names = FALSE)
  utils::write.csv(res, file.path("bench", "phase2", "panel_boot_rounds.csv"), row.names = FALSE)
}
for (u in c("panel_sum", "panel_re")) {
  info <- NULL
  utils::capture.output(info <- aw_explain(arwad:::aw_state[[u]]))
  stopifnot(all(info$native), sum(info$bailouts) == 0L)
}
cat("\nplm's fastest run against Arwad's median,", B, "resamples, one core:\n")
for (n in unique(res$units)) for (nm in names(models)) {
  q <- res[res$units == n & res$model == nm, ]
  cat(sprintf("%d units, %s: %.1f s against %.4f s (%.0f times faster)%s%s\n", n, nm, min(q$plm_s), stats::median(q$arwad_s),
              min(q$plm_s) / stats::median(q$arwad_s),
              if (nm == "fixed effects") sprintf("; QR loop %.3f s (%.1f times)", min(q$qr_loop_s), min(q$qr_loop_s) / stats::median(q$arwad_s)) else "",
              if (n == 100) sprintf("; kernel in GNU R %.3f s", min(q$kernel_in_r_s)) else ""))
}
cat(R.version.string, "| arwad", as.character(packageVersion("arwad")), "| plm", as.character(packageVersion("plm")), "|",
    utils::sessionInfo()$running, "\n")
