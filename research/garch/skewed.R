# What happens to Student's t when the shocks are skewed, and does aw_garch() notice?
#
# GJR-GARCH(1,1) with an asymmetry of 0.100 and shocks from different distributions,
# estimated with Student's t and with the normal distribution. Student's t is symmetric:
# for skewed shocks its estimates move away from the truth (Newey and Steigerwald, 1997).
# Run from the repository root: Rscript research/garch/skewed.R (about 5 minutes).
suppressPackageStartupMessages(library(arwad))
if (!exists("aw_garch_model")) for (f in c("aw_garch_model", "aw_garch_spec", "aw_garch_at", "aw_garch_paths", "aw_garch_skewed")) assign(f, getFromNamespace(f, "arwad"))
R <- as.integer(Sys.getenv("SERIES", "500"))
set.seed(8)
chi <- function(df) function(k) (rchisq(k, df) - df) / sqrt(2 * df)
shocks <- list(normal = rnorm, "Student's t, 5 df" = function(k) rt(k, 5) / sqrt(5 / 3), "Student's t, 3 df" = function(k) rt(k, 3) / sqrt(3),
               "chi-squared, 40 df" = chi(40), "chi-squared, 20 df" = chi(20), "chi-squared, 8 df" = chi(8), "chi-squared, 4 df" = chi(4))
true <- aw_garch_spec("gjr", c(1, 1), c(0, 0), "no", "normal")
other <- aw_garch_spec("gjr", c(1, 1), c(0, 0), "no", "t")
skewness <- c("0", "0", "0", "0.45", "0.63", "1.00", "1.41")
cat("Medians of", R, "series; the true asymmetry is 0.100. `noticed`: aw_garch() recommends the normal distribution.\n\n")
for (n in c(500L, 2000L)) {
  x <- matrix(0, n + 300L, 0L)
  none <- matrix(0, n, 0L)
  tab <- t(vapply(shocks, function(draw) {
    Z <- matrix(draw((n + 300L) * R), ncol = R)
    Y <- aw_garch_paths(c(0.05, 0.02, 0.03, 0.10, 0.90), Z, x, x, true, aw_garch_at(true, 0L, 0L), 1)[-(1:300), ]
    a <- vapply(seq_len(R), function(i) {
      t <- aw_garch_model(Y[, i], none, none, other, searches = 1L)
      q <- aw_garch_model(Y[, i], none, none, true, searches = 1L)
      c(t$coef[["gamma1"]], q$coef[["gamma1"]], aw_garch_skewed(t))
    }, numeric(3L))
    c(sprintf("%.3f", c(median(a[1L, ]), median(a[2L, ]))), sprintf("%.1f%%", 100 * mean(a[3L, ])))
  }, character(3L)))
  tab <- cbind(skewness, tab)
  dimnames(tab) <- list(names(shocks), c("skewness", "Student's t", "normal", "noticed"))
  cat(n, "values\n")
  print(tab, quote = FALSE, right = TRUE)
  cat("\n")
}
