# Several defensible models (ADR-0019): how often does one of them show an effect
# that is not there, and does aw_panel_robustness() allow for that?
#
# Part 1. The regressor x is related to three control variables and has no
# effect. 32 models: fixed or random effects, each with and without every
# control variable and the year dummies. How often is the main model (fixed
# effects, everything included) significant at the 5% level, how often the best
# of the 32, and how often the best with its p-value adjusted for the choice?
#
# Part 2. x has the effect 0.3, and the first control variable matters too, so
# that the 4 of 8 models without it are wrong. How often does the interval of the
# main model, of a wrong model, and the interval over all 8 models contain 0.3?
#
# 8 years, errors related over time (autocorrelation 0.7).
# From the repository root: Rscript research/panel/choice.R (about an hour;
# needs arwad). Numbers after the file name choose cases, so that two processes
# can share them. Output: choice.log.
suppressPackageStartupMessages(library(arwad))
R <- 1000L
B <- 1999L
index <- c("unit", "year")
f <- y ~ x + z1 + z2 + z3 + factor(year)
related <- function(n) {
  e <- matrix(stats::rnorm(n * 8L), n)
  for (t in 2:8) e[, t] <- 0.7 * e[, t - 1L] + sqrt(1 - 0.7^2) * e[, t]
  c(e)
}
make <- function(n) {
  d <- expand.grid(unit = seq_len(n), year = 1:8)
  for (z in c("z1", "z2", "z3")) d[[z]] <- related(n) + stats::rnorm(n)[d$unit]
  d$x <- 0.5 * (d$z1 + d$z2 + d$z3) + related(n) + stats::rnorm(n)[d$unit]
  d$y <- stats::rnorm(n)[d$unit] + stats::rnorm(8L)[d$year] / 2 + related(n)
  d
}
run <- function(d, optional) {
  aw_panel_robustness(aw_panel(f, d, index = index), "x", optional, aw_panel(f, d, model = "random", index = index), B = B)
}
sizes <- c(12L, 20L, 40L)
pick <- as.integer(commandArgs(TRUE))
if (!length(pick)) pick <- seq_along(sizes)
for (j in pick) {
  n <- sizes[j]
  set.seed(n)
  r <- vapply(seq_len(R), function(s) {
    d <- make(n)
    a <- run(d, c("z1", "z2", "z3", "factor(year)"))$models
    d$y <- d$y + 0.3 * d$x + 0.5 * d$z1
    b <- run(d, c("z1", "factor(year)"))
    inside <- b$models$lower <= 0.3 & b$models$upper >= 0.3
    c(nrow(a), a$p.value[1L] <= 0.05, min(a$p.value) <= 0.05, min(a$p.adjusted) <= 0.05,
      nrow(b$models), inside[1L], inside[match("fixed effects without z1", rownames(b$models))], b$interval[[1L]] <= 0.3 && b$interval[[2L]] >= 0.3)
  }, numeric(8L))
  p <- rowMeans(r)
  cat(sprintf("%d units\n   no effect, %d models:    significant at 5%%: main model %.1f%%, best model %.1f%%, best model adjusted %.1f%%\n", n, as.integer(p[1L]), 100 * p[2L], 100 * p[3L], 100 * p[4L]))
  cat(sprintf("   effect 0.3, %d models:   95%% interval contains it: main model %.1f%%, a wrong model %.1f%%, over all models %.1f%%\n", as.integer(p[5L]), 100 * p[6L], 100 * p[7L], 100 * p[8L]))
}
if (max(pick) == length(sizes)) {
  cat(sprintf("%d simulated panels per case; simulation error of a share of 5%%: %.1f points\n", R, 100 * sqrt(0.05 * 0.95 / R)))
  cat(R.version.string, "| arwad", as.character(packageVersion("arwad")), "\n")
}
