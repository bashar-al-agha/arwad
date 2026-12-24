# Many meta-analyses in one call against loops over metafor, after a check that the results are the same.
library(arwad)
suppressPackageStartupMessages(library(metafor))
clock <- function(expr) {
  gc()
  t0 <- proc.time()[[3L]]
  value <- expr
  list(value = value, time = proc.time()[[3L]] - t0)
}
line <- function(what, n, ours, m, theirs) cat(sprintf("%-52s %8s in %6.2f s   metafor %5s in %6.2f s   per analysis %6.0f times\n", what, format(n, big.mark = ","), ours, format(m, big.mark = ","), theirs, (theirs / m) / (ours / n)))
invisible(aw_meta(data.frame(effect = c(0.1, 0.2, 0.4), variance = 0.1), checks = FALSE))
set.seed(1)
tight <- list(threshold = 1e-13, maxiter = 5000)

# 1. Simulated or resampled data sets that share the studies.
n <- 200000L
v <- exp(rnorm(20, -2))
Y <- matrix(rnorm(20 * n, 0.2), 20)
a <- clock(arwad:::aw_meta_run(Y, v, matrix(1, 20, 1)))
b <- clock(lapply(1:500, function(i) rma.uni(Y[, i], v)))
same <- vapply(1:50, function(i) { m <- rma.uni(Y[, i], v, control = tight); max(abs(c(m$beta - a$value$b[i], m$tau2 - a$value$tau2[i]))) }, 0)
stopifnot(max(same) < 1e-9)
line("20 studies, REML", n, a$time, 500L, b$time)

# 2. All subsets of 16 studies.
use <- unname(t(as.matrix(expand.grid(rep(list(0:1), 16)))))
use <- use[, colSums(use) > 1]
a <- clock(arwad:::aw_meta_run(Y[1:16, 1], v[1:16], matrix(1, 16, 1), use = use, tol = 1e-8))
b <- clock(lapply(sample(ncol(use), 500L), function(i) { j <- use[, i] == 1; rma.uni(Y[1:16, 1][j], v[1:16][j]) }))
line("all subsets of 16 studies", ncol(use), a$time, 500L, b$time)

# 3. Several effects per study, two variances.
id <- rep(1:20, each = 3)
v <- exp(rnorm(60, -2))
Y <- matrix(rnorm(60 * 5000, 0.2), 60) + matrix(rnorm(20 * 5000, 0, 0.4), 20)[id, ]
d <- list(v = v, study = id, rho = 0, K = 20L, n = 60L)
a <- clock(arwad:::aw_meta_run2(Y, d, matrix(1, 60, 1)))
row <- 1:60
b <- clock(lapply(1:50, function(i) rma.mv(Y[, i], v, random = ~ 1 | id / row)))
stopifnot(max(vapply(1:50, function(i) max(abs(b$value[[i]]$beta - a$value$b[i])), 0)) < 1e-4)
line("20 studies with 3 effects each, REML", 5000L, a$time, 50L, b$time)

# 4. A complete analysis with all checks.
trials <- aw_effect("RR", c(4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27), c(123, 306, 231, 13598, 5069, 1541, 2545, 88391, 7499, 1716, 50634, 2498, 16913),
                    c(11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29), c(139, 303, 220, 12867, 5808, 1451, 629, 88391, 7277, 1665, 27338, 2341, 17854))
a <- clock(aw_meta(trials))
cat(sprintf("aw_meta() of 13 trials with all checks: %.2f s\n", a$time))
