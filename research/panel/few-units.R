# Panel models with few units (ADR-0018): how often does each test reject at the
# 5% level when the regressor has no effect, and how often does it find an
# effect that is there?
#
# Fixed effects of the units and of the years, 8 years, errors related over time
# within a unit (autocorrelation 0.7) and of different size from unit to unit.
# First a regressor that varies in every unit, in panels where units enter in
# different years; then a reform that starts in year 5 in a few of the units,
# in complete panels.
#
# "clustered" is the usual clustered standard error with the t distribution with
# (units - 1) degrees of freedom; "jackknife", "WCR-C" and "WCR-S" as in
# aw_panel_wild(). "effect found" tests the hypothesis that the coefficient is
# 0.5 (reform: 1, about one standard deviation of the errors) higher than it is.
# That is the same as testing 0 when there is an effect of that size.
#
# From the repository root: Rscript research/panel/few-units.R (about fifteen
# minutes; needs arwad). Numbers after the file name choose cases, so that two
# processes can share them. Output: few-units.log.
suppressPackageStartupMessages(library(arwad))
R <- 2000L
B <- 399L
cells <- rbind(data.frame(n = c(5L, 6L, 8L, 10L, 15L, 20L, 30L), reform = 0L),
               data.frame(n = 12L, reform = c(1L, 2L, 3L, 4L, 6L)), data.frame(n = 30L, reform = c(2L, 4L)))
related <- function(n) {
  e <- matrix(stats::rnorm(n * 8L), n)
  for (t in 2:8) e[, t] <- 0.7 * e[, t - 1L] + sqrt(1 - 0.7^2) * e[, t]
  c(e)
}
make <- function(n, reform) {
  d <- expand.grid(unit = seq_len(n), year = 1:8)
  size <- exp(stats::rnorm(n, 0, 0.5))[d$unit]
  d$x <- if (reform) as.numeric(d$unit <= reform & d$year > 4) else related(n) * exp(stats::rnorm(n, 0, 0.5))[d$unit]
  d$y <- stats::rnorm(n)[d$unit] + stats::rnorm(8L)[d$year] + related(n) * size
  if (!reform) d <- d[d$year >= sample.int(4L, n, replace = TRUE)[d$unit], ]
  d
}
pick <- as.integer(commandArgs(TRUE))
if (!length(pick)) pick <- seq_len(nrow(cells))
if (min(pick) == 1L) {
  cat("                      clusters    rejects although there is no effect (%)     effect found (%)\n")
  cat("                      that count  clustered jackknife  WCR-C  WCR-S          clustered jackknife  WCR-S\n")
}
for (j in pick) {
  k <- cells[j, ]
  set.seed(1000L * k$n + k$reform)
  away <- if (k$reform) 1 else 0.5
  r <- vapply(seq_len(R), function(s) {
    fe <- aw_panel(y ~ x + factor(year), make(k$n, k$reform), index = c("unit", "year"))
    a <- aw_panel_wild(fe, "x", B = B)$coefficients
    b <- aw_panel_wild(fe, "x", B = B, type = "WCR-C")$coefficients
    crit <- stats::qt(0.975, k$n - 1)
    c(a$effective, abs(a$estimate) > crit * a$se.clustered, abs(a$estimate) > crit * a$se.jackknife, b$p.value <= 0.05, a$p.value <= 0.05,
      abs(a$estimate - away) > crit * a$se.clustered, abs(a$estimate - away) > crit * a$se.jackknife, a$lower > away || a$upper < away)
  }, numeric(8L))
  p <- ifelse(is.na(r[, 1L]), "   -", sprintf("%4.1f", c(1, rep(100, 7L)) * rowMeans(r)))
  cat(sprintf("%2d units%-13s %s        %s      %s      %s   %s           %s      %s      %s\n", k$n, if (k$reform) paste(", reform in", k$reform) else "",
              p[1L], p[2L], p[3L], p[4L], p[5L], p[6L], p[7L], p[8L]))
}
if (max(pick) == nrow(cells)) {
  cat(sprintf("%d simulated panels per row; simulation error of a share of 5%%: %.1f points. -: no estimate without the only unit with the reform.\n",
              R, 100 * sqrt(0.05 * 0.95 / R)))
  cat(R.version.string, "| arwad", as.character(packageVersion("arwad")), "\n")
}
