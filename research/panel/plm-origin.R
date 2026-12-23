# What plm 2.6-7 reports for unbalanced random-effects panels when a constant is
# added to the response, which changes nothing about the relation between the
# variables (ADR-0017, decisions 5 and 6):
#   1. R-squared of random effects;
#   2. the regression form of the Hausman test, phtest(method = "aux"), and its
#      rejection rate when random effects are true;
#   3. the classical statistic when the difference of the covariance matrices is
#      not positive definite.
# From the repository root: Rscript research/panel/plm-origin.R (about four
# minutes; needs plm and arwad). Output: plm-origin.log.
suppressPackageStartupMessages({
  library(arwad)
  library(plm)
})
index <- c("i", "t")
# n units with 2 to 10 rows each (or 6 each); random effects are true, and the
# units' numbers of rows are related to x, as attrition often is.
make <- function(seed, n = 60L, balanced = FALSE, level = 0) {
  set.seed(seed)
  size <- if (balanced) rep(6L, n) else sample(2:10, n, TRUE)
  i <- rep(seq_len(n), size)
  d <- data.frame(i = i, t = sequence(size), x = rnorm(length(i)) + rnorm(n)[i] + size[i] / 5)
  d$y <- level + d$x + rnorm(n)[i] + rnorm(length(i))
  d
}

cat("1. R-squared of random effects, the same data with a constant added to the response\n")
for (balanced in c(TRUE, FALSE)) for (level in c(0, 5, 20, 100)) {
  d <- make(1L, balanced = balanced, level = level)
  cat(sprintf("   %-10s response + %-4g plm %.4f   Arwad %.4f\n", if (balanced) "balanced" else "unbalanced", level,
              summary(plm(y ~ x, d, model = "random", index = index))$r.squared[[1L]],
              aw_panel(y ~ x, d, model = "random", index = index)$r.squared))
}

cat("\n2. Hausman test in the regression form, random effects true, 400 simulated panels of 60 units:\n",
    "  share rejected at the 5% level\n", sep = "")
R <- 400L
for (balanced in c(TRUE, FALSE)) for (level in c(0, 20)) {
  hit <- vapply(seq_len(R), function(s) {
    d <- make(s, balanced = balanced, level = level)
    fe <- aw_panel(y ~ x, d, index = index)
    c(phtest(y ~ x, data = d, index = index, method = "aux")$p.value,
      phtest(y ~ x, data = d, index = index, method = "aux", vcov = function(m) vcovHC(m, type = "sss"))$p.value,
      aw_hausman(fe, "aux", "classical")$p.value, aw_hausman(fe, "aux")$p.value) < 0.05
  }, logical(4L))
  p <- rowMeans(hit)
  cat(sprintf("   %-10s mean response %-3g plm %.3f, clustered %.3f   Arwad %.3f, clustered %.3f\n",
              if (balanced) "balanced" else "unbalanced", level, p[1L], p[2L], p[3L], p[4L]))
}
cat(sprintf("   (simulation error of a share of 0.05: %.3f)\n", sqrt(0.05 * 0.95 / R)))

cat("\n3. Classical statistic, 12 units, 4 periods, two regressors, random effects true, 400 simulated panels\n")
out <- vapply(seq_len(400L), function(s) {
  set.seed(s)
  d <- data.frame(i = rep(1:12, each = 4L), t = rep(1:4, 12L), x = rnorm(48L), z = rnorm(48L))
  d$y <- d$x + 0.6 * rnorm(12L)[d$i] + rnorm(48L)
  h <- suppressWarnings(aw_hausman(aw_panel(y ~ x + z, d, index = index)))
  p <- phtest(plm(y ~ x + z, d, index = index), plm(y ~ x + z, d, index = index, model = "random"))
  c(is.na(h$p.value), h$statistic < 0, p$statistic >= 0, is.na(h$p.value) && p$p.value < 0.05)
}, logical(4L))
cat(sprintf("   difference not positive definite: %d of 400; statistic negative: %d; plm's reported statistic >= 0: %d;\n   plm's p-value below 0.05 among the undefined ones: %d\n",
            sum(out[1L, ]), sum(out[2L, ]), sum(out[3L, ]), sum(out[4L, ])))
cat("\n", R.version.string, "| arwad", as.character(packageVersion("arwad")), "| plm", as.character(packageVersion("plm")), "\n")
