# The level of the test itself in its hardest case, short series: how often does aw_garch()
# find an asymmetry in series of 500 values without one?
#
# Unlike tests.R, each series gets its own 199 simulated series, as in a real analysis.
# Run from the repository root, once for each case, for example in three parts at the same
# time (10 to 20 minutes each on two cores):
#   Rscript research/garch/level.R gjr normal normal
#   Rscript research/garch/level.R gjr t skewed
# The arguments: model (gjr or egarch), distribution of the likelihood (normal or t), shocks
# (normal, t5 or skewed). The output of all cases together is level.log.
suppressPackageStartupMessages(library(arwad))
if (!exists("aw_garch_boot")) for (f in c("aw_garch_boot", "aw_garch_model", "aw_garch_focus", "aw_garch_se", "aw_garch_size", "aw_garch_metric", "aw_garch_without", "aw_garch_spec", "aw_garch_at", "aw_garch_paths")) assign(f, getFromNamespace(f, "arwad"))
args <- commandArgs(TRUE)
args <- args[!grepl("[.]R$", args)]
R <- as.integer(Sys.getenv("SERIES", "1000"))
n <- 500L
B <- 199L
none <- matrix(0, n, 0L)
set.seed(n + match(args[3L], c("normal", "t5", "skewed")) + 100L * match(args[2L], c("normal", "t")) + 1000L * match(args[1L], c("gjr", "egarch")))

# GARCH(1,1) without asymmetry, after 300 periods.
k <- (n + 300L) * R
Z <- matrix(switch(args[3L], normal = rnorm(k), t5 = rt(k, 5) / sqrt(5 / 3), skewed = (rchisq(k, 4) - 4) / sqrt(8)), ncol = R)
true <- aw_garch_spec("garch", c(1, 1), c(0, 0), "no", "normal")
x <- matrix(0, n + 300L, 0L)
Y <- aw_garch_paths(c(0.05, 0.02, 0.08, 0.90), Z, x, x, true, aw_garch_at(true, 0L, 0L), 1)[-(1:300), ]

spec <- aw_garch_spec(args[1L], c(1, 1), c(0, 0), "no", args[2L])
result <- vapply(seq_len(R), function(i) {
  m <- aw_garch_model(Y[, i], none, none, spec, searches = 2L)
  K <- length(m$coef)
  # At an edge of the parameter space there is no standard error and no asymmetry is found.
  if (aw_garch_size(m, "robust")$edge[K + 1L]) return(c(0, 1))
  f <- aw_garch_focus(m$coef, spec, m$at, names(m$coef))
  t <- abs(f$value[[K + 1L]] / aw_garch_se(f$G, m$vcov$robust)[K + 1L])
  metric <- aw_garch_metric(m)
  draws <- abs(aw_garch_boot(m, "robust", B, metric, aw_garch_without(m, 1L, metric))[, K + 1L])
  c(t, (1 + sum(draws >= t, na.rm = TRUE)) / (1 + sum(!is.na(draws))))
}, numeric(2L))
cat(sprintf("%-6s likelihood %-6s shocks %-6s: usual test %4.1f%%, aw_garch() %4.1f%% (at the 10%% level %4.1f%%), %d series\n", args[1L], args[2L], args[3L],
            100 * mean(result[1L, ] > qnorm(0.975), na.rm = TRUE), 100 * mean(result[2L, ] < 0.05 + 1e-9, na.rm = TRUE), 100 * mean(result[2L, ] < 0.1 + 1e-9, na.rm = TRUE), sum(!is.na(result[2L, ]))))
