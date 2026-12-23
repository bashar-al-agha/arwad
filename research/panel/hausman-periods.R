# The Hausman test with year dummies in the model (ADR-0017, decision 6): how
# often do plm 2.6-7 and Arwad reject random effects at the 5% level when they
# are right (relation 0) and when the unit effects are related to a regressor
# (relation 0.3)?
#
# phtest() compares every coefficient that both models estimate, year dummies
# included; "not defined" counts the panels in which the difference of the two
# covariance matrices is not positive definite, although it prints a p-value.
# aw_hausman() compares only the regressors that differ between the units of a
# period, the ones the test is about (Wooldridge, 2010, section 10.7.3).
#
# From the repository root: Rscript research/panel/hausman-periods.R (about eight
# minutes; needs plm and arwad). Numbers after the file name choose cases, so
# that two processes can share them. Output: hausman-periods.log.
suppressPackageStartupMessages({
  library(arwad)
  library(plm)
})
index <- c("i", "t")
R <- 400L
# n units over 8 years; in unbalanced panels 15% of the rows are missing at
# random. The response has mean zero, so that the defect shown in section 2 of
# plm-origin.R plays no part.
make <- function(seed, n, balanced, relation) {
  set.seed(seed)
  d <- expand.grid(t = 1:8, i = seq_len(n))
  N <- nrow(d)
  a <- rnorm(n)[d$i]
  d$x <- rnorm(N) + relation * a + rnorm(n)[d$i] / 2
  d$z <- rnorm(N) + rnorm(n)[d$i]
  d$y <- d$x + 0.5 * d$z + a + rnorm(8L)[d$t] + rnorm(N)
  if (!balanced) d <- d[sort(sample.int(N, round(0.85 * N))), ]
  d$year <- factor(d$t)
  d$y <- d$y - mean(d$y)
  d
}
sss <- function(m) vcovHC(m, type = "sss")
cells <- rbind(expand.grid(relation = c(0, 0.3), n = 60L, balanced = TRUE),
               expand.grid(relation = c(0, 0.3), n = c(30L, 60L, 150L), balanced = FALSE))
pick <- as.integer(commandArgs(TRUE))
if (!length(pick)) pick <- seq_len(nrow(cells))
f <- y ~ x + z + year
for (j in pick) {
  k <- cells[j, ]
  r <- vapply(seq_len(R), function(s) {
    d <- make(s, k$n, k$balanced, k$relation)
    # plm() stops when the between regression has collinear regressors, as
    # year dummies can be there; such panels count for Arwad only.
    fe <- plm(f, d, index = index)
    re <- tryCatch(plm(f, d, index = index, model = "random"), error = function(e) NULL)
    ref <- c(NA, NA, NA)
    if (!is.null(re)) {
      both <- names(coef(fe))
      root <- 1 / sqrt(diag(vcov(fe)))
      ref <- c(min(eigen((vcov(fe) - vcov(re)[both, both]) * outer(root, root), TRUE, TRUE)$values) <= 1e-12,
               phtest(fe, re)$p.value < 0.05,
               tryCatch(phtest(f, data = d, index = index, method = "aux", vcov = sss)$p.value < 0.05, error = function(e) NA))
    }
    a <- aw_panel(f, d, index = index)
    h <- suppressWarnings(aw_hausman(a))
    c(ref, is.na(h$p.value), !is.na(h$p.value) && h$p.value < 0.05, aw_hausman(a, "aux")$p.value < 0.05)
  }, logical(6L))
  p <- 100 * rowMeans(r, na.rm = TRUE)
  stops <- sum(is.na(r[1L, ]))
  aux <- if (all(is.na(r[3L, ]))) "stops with an error" else sprintf("rejects %.1f%%", p[3L])
  cat(sprintf("%-10s %3d units, relation %.1f\n   plm:   classical rejects %5.1f%% (not defined in %.1f%%), clustered %s%s\n   Arwad: classical rejects %5.1f%% (not defined in %.1f%%), clustered rejects %.1f%%\n",
              if (k$balanced) "balanced" else "unbalanced", k$n, k$relation, p[2L], p[1L], aux,
              if (stops) paste0("; no random-effects estimate in ", stops, " panels") else "", p[5L], p[4L], p[6L]))
}
if (max(pick) == nrow(cells)) {
  cat(sprintf("%d simulated panels per case; simulation error of a share of 5%%: %.1f points\n", R, 100 * sqrt(0.05 * 0.95 / R)))
  cat(R.version.string, "| arwad", as.character(packageVersion("arwad")), "| plm", as.character(packageVersion("plm")), "\n")
}
