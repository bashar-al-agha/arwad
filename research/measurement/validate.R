# Reproducible sensitivity checks. Run against an installation of this tree.
library(arwad)
stopifnot("aw_measurement_robustness" %in% getNamespaceExports("arwad"))
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1L] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_result <- function(x, file) {
  utils::write.csv(x, file.path(out, file), row.names = FALSE)
  print(x, row.names = FALSE, digits = 5)
}
estimate <- function(count, reps) {
  interval <- stats::binom.test(count, reps)$conf.int
  data.frame(count = count, reps = reps, rate = count / reps,
             lo = interval[1L], hi = interval[2L])
}

# SIMULATED. Four measurements per score. The last Y item can also load
# on X. The clean scores share only the factor correlation beta.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(61703)
gaussian <- function(n, beta, extra, reps = 20000L) {
  loadings <- cbind(c(rep(0.8, 4), 0, 0, 0, extra), rep(c(0, 0.8), each = 4))
  factors <- matrix(c(1, beta, beta, 1), 2)
  sigma <- loadings %*% factors %*% t(loadings) + diag(0.36, 8)
  # Sufficient statistic for all nine equal-weight correlations.
  S <- matrix(stats::rWishart(reps, n - 1L, sigma), 64L)
  B <- cbind(rep(1, 8), 1 - diag(8))
  x <- B
  x[5:8, ] <- 0
  y <- B - x
  moments <- function(a, b) {
    weights <- vapply(seq_len(ncol(a)), function(j) as.vector(outer(a[, j], b[, j])),
                      numeric(64))
    crossprod(weights, S)
  }
  rs <- moments(x, y) / sqrt(moments(x, x) * moments(y, y))
  weakest <- apply(rs, 2L, min)
  cutoff <- function(alpha) {
    z <- stats::qt(1 - alpha, n - 2)
    z / sqrt(z^2 + n - 2)
  }
  # For target = error_cor = 0 the exact Gaussian null is central t.
  # Cross-check the shortcut against actual rows reconstructed from S.
  q <- qr.Q(qr(cbind(1, matrix(stats::rnorm(n * 8L), n))))[, -1L]
  dat <- as.data.frame(q %*% chol(matrix(S[, 1L], 8L)))
  fit <- aw_measurement_robustness(dat, list(X = names(dat)[1:4], Y = names(dat)[5:8]),
                                   0.5, 0, "gaussian", max_drop = 1)
  stopifnot(max(abs(fit$scenarios$directed_r - rs[, 1L])) < 1e-12,
            identical(fit$frontier$supported,
                      c(rs[1L, 1L], weakest[1L]) > cutoff(0.025)))
  data.frame(n = n, beta = beta, cross_loading = extra,
             rule = c("full_only", "one_budget_iut", "joint_frontier"),
             rbind(estimate(sum(rs[1L, ] > cutoff(0.05)), reps),
                   estimate(sum(weakest > cutoff(0.05)), reps),
                   estimate(sum(weakest > cutoff(0.025)), reps)))
}
grid <- expand.grid(n = c(150L, 350L, 1000L), beta = c(0, 0.16), extra = c(0, 0.9))
g <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) do.call(gaussian, grid[i, ])))
save_result(g, "SIMULATED_gaussian.csv")

# SIMULATED. Exact binary boundary and positive alternative. Repeated
# columns deliberately isolate the sampling test from measurement error.
set.seed(61704)
bounded <- function(n, rho, reps = 2000L) {
  blocks <- list(X = c("x1", "x2"), Y = c("y1", "y2"))
  support <- replicate(reps, {
    x <- stats::rbinom(n, 1, 0.35)
    y <- ifelse(stats::runif(n) < rho, x, stats::rbinom(n, 1, 0.35))
    d <- data.frame(x1 = x, x2 = x, y1 = y, y2 = y)
    fit <- aw_measurement_robustness(d, blocks, 1, 0, "bounded", 0,
                                     target = 0.2, bounds = c(0, 1))
    fit$frontier$supported
  })
  data.frame(n = n, rho = rho, target = 0.2, estimate(sum(support), reps))
}
grid <- expand.grid(n = c(150L, 350L), rho = c(0.2, 0.5))
b <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) do.call(bounded, grid[i, ])))
save_result(b, "SIMULATED_bounded.csv")

# REAL, illustrative only. The public psych::bfi data dictionary supplies
# response endpoints and keys. No respondent data are written.
if (!requireNamespace("psych", quietly = TRUE)) stop("The BFI example requires psych.")
utils::data("bfi", package = "psych", envir = environment())
blocks <- list(agree = paste0("A", 1:5), conscientious = paste0("C", 1:5))
raw <- bfi[unlist(blocks)]
d <- raw[stats::complete.cases(raw), ]
reverse <- c("A1", "C4", "C5")
d[reverse] <- 7 - d[reverse]
fit <- aw_measurement_robustness(d, blocks, 0.60, 0.20, "bounded",
                                 max_drop = 2, target = 0, bounds = c(1, 6))
print(fit)
real <- data.frame(available = nrow(raw), included = nrow(d), fit$frontier)
real$weakest_items <- vapply(fit$scenarios$omitted[real$weakest], paste,
                              collapse = "|", FUN.VALUE = "")
real$directed_r <- fit$scenarios$directed_r[real$weakest]
real$lower <- fit$scenarios$lower[real$weakest]
save_result(real, "REAL_bfi.csv")
cat("R", as.character(getRversion()), "arwad", as.character(packageVersion("arwad")),
    "psych", as.character(packageVersion("psych")), "\n")
