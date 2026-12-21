# SIMULATED examples and a separate REAL questionnaire illustration.
library(arwad)
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1L] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# The first comparator keeps only direct pair evidence. The second requires
# all cross limits to be positive and applies geometric cancellation to the
# same simultaneous limits. Neither is a conventional HTMT2 confidence interval.
compare <- function(fit, label) {
  g <- rep(1:2, lengths(fit$settings$blocks))
  d <- fit$settings$error_cor
  values <- vapply(seq_len(nrow(fit$candidates)), function(i) {
    keep <- !colnames(fit$limits) %in% fit$candidates$invalid[[i]]
    b <- fit$limits[keep, keep]
    within <- outer(g[keep], g[keep], "==")
    cross <- b[!within] - d
    if (is.na(fit$candidates$lower[i])) return(c(NA_real_, NA_real_))
    direct <- if (max(cross) > 0) max(cross) else -1
    gm <- function(x) exp(mean(log(x)))
    geometric <- -1
    if (min(cross) > 0) {
      upper <- pmin(b + d, 1)
      a <- upper[g[keep] == 1, g[keep] == 1]
      z <- upper[g[keep] == 2, g[keep] == 2]
      geometric <- gm(cross) / sqrt(gm(a[upper.tri(a)]) * gm(z[upper.tri(z)]))
    }
    c(direct, geometric)
  }, numeric(2))
  rows <- fit$frontier
  weakest <- function(k, rule) {
    v <- values[rule, fit$candidates$removed <= k]
    if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE)
  }
  rows$direct <- vapply(rows$budget, weakest, numeric(1), rule = 1L)
  rows$geometric <- vapply(rows$budget, weakest, numeric(1), rule = 2L)
  # Same candidate sets, same moments and same pair coverage.
  stopifnot(all(rows$lower + 1e-9 >= rows$direct, na.rm = TRUE),
            all(rows$lower + 1e-9 >= rows$geometric, na.rm = TRUE))
  rows$omitted <- vapply(rows$limiting, function(i) {
    if (is.na(i)) NA_character_ else paste(fit$candidates$invalid[[i]], collapse = "|")
  }, character(1))
  data.frame(design = label, n = fit$settings$n, d = d, target = fit$settings$target, rows)
}

set.seed(67113)
n <- 1200L
x <- rnorm(n)
noise <- rnorm(n)
common <- rnorm(n)
eps <- matrix(rnorm(8L * n), n)
simulate <- function(phi, shared = 0, invalid = FALSE) {
  y <- phi * x + sqrt(1 - phi^2) * noise
  a <- c(0.65, 0.70, 0.74, 0.18, 0.64, 0.68, 0.73, 0.22)
  v <- sqrt(shared) * common + sqrt(1 - shared) * eps
  signal <- cbind(matrix(x, n, 4L), matrix(y, n, 4L))
  dat <- sweep(signal, 2L, a, "*") + sweep(v, 2L, sqrt(1 - a^2), "*")
  if (invalid) dat[, 8L] <- 0.9 * x + 0.4 * eps[, 8L]
  colnames(dat) <- paste0(rep(c("X", "Y"), each = 4L), 1:4)
  as.data.frame(dat)
}
blocks <- list(X = paste0("X", 1:4), Y = paste0("Y", 1:4))
run <- function(dat, d, target, label) {
  fit <- aw_latent_robustness(dat, blocks, "gaussian", max_invalid = 1,
                              error_cor = d, target = target)
  print(fit)
  compare(fit, label)
}
shared <- simulate(0, shared = 0.3)
sim <- rbind(run(simulate(0.65), 0, 0.30, "unequal_loadings"),
             run(simulate(0.65, invalid = TRUE), 0, 0.30, "Y4_cross_loads"),
             run(shared, 0, 0, "shared_errors_ignored"),
             run(shared, 0.30, 0, "shared_errors_allowed"))
print(sim, row.names = FALSE)
utils::write.csv(sim, file.path(out, "SIMULATED_latent.csv"), row.names = FALSE)

# REAL. Match the rows and keying of the original BFI score illustration.
stopifnot(requireNamespace("psych", quietly = TRUE))
utils::data("bfi", package = "psych", envir = environment())
blocks <- list(agree = paste0("A", 1:5), conscientious = paste0("C", 1:5))
d <- bfi[unlist(blocks)]
d <- d[stats::complete.cases(d), ]
reverse <- c("A1", "C4", "C5")
d[reverse] <- 7 - d[reverse]
real <- do.call(rbind, lapply(c(0, 0.02, 0.05), function(delta) {
  fit <- aw_latent_robustness(d, blocks, "bounded", 2, delta, target = 0.10,
                               bounds = c(1, 6))
  compare(fit, "BFI")
}))
print(real, row.names = FALSE)
utils::write.csv(real, file.path(out, "REAL_latent.csv"), row.names = FALSE)
