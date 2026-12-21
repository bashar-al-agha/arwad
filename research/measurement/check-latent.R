# Independent numerical checks for the experimental latent bound.
# Requires an installation of this tree and lpSolve. No estimator source.
library(arwad)
stopifnot(requireNamespace("lpSolve", quietly = TRUE))
cycle <- getFromNamespace("aw_lr_cycle", "arwad")
pairs <- getFromNamespace("aw_lr_pairs", "arwad")
evidence <- getFromNamespace("aw_lr_evidence", "arwad")

# x_i = -log(loading_i), z = -log(q), all nonnegative. Maximize z.
reference <- function(mat, g, d) {
  m <- length(g)
  ij <- which(upper.tri(mat), arr.ind = TRUE)
  cross <- g[ij[, 1L]] != g[ij[, 2L]]
  rhs <- ifelse(cross, mat[ij] - d, pmin(1, mat[ij] + d))
  if (any(!cross & rhs <= 0)) return(NA_real_)
  if (!any(cross & rhs > 0)) return(-1)
  design <- diag(m)[ij[, 1L], ] + diag(m)[ij[, 2L], ]
  design <- cbind(design, as.numeric(cross))
  select <- !cross | rhs > 0
  model <- lpSolve::lp("max", c(rep(0, m), 1), design[select, , drop = FALSE],
                       ifelse(cross[select], "<=", ">="), -log(rhs[select]))
  if (model$status == 2L) return(NA_real_)
  stopifnot(model$status == 0L)
  exp(-model$objval)
}

set.seed(67112)
n <- 300L
gap <- numeric(n)
states <- character(n)
longest <- 0L
for (i in seq_len(n)) {
  m <- sample(4:12, 1)
  g <- rep(1:2, length.out = m)
  a <- runif(m, 0.2, 0.95)
  phi <- runif(1, 0.08, 0.90)
  cross <- outer(g, g, "!=")
  p <- outer(a, a)
  p[cross] <- p[cross] * phi
  noise <- matrix(runif(m * m, 0, 0.22), m)
  noise[lower.tri(noise)] <- t(noise)[lower.tri(noise)]
  p <- p + ifelse(cross, -noise, noise)
  d <- runif(1, 0, 0.1)
  if (i %% 3L == 0L) {
    p <- matrix(runif(m * m, -0.1, 1), m)
    p[lower.tri(p)] <- t(p)[lower.tri(p)]
  }
  diag(p) <- 1
  dimnames(p) <- list(paste0("i", seq_len(m)), paste0("i", seq_len(m)))
  fit <- cycle(p, g, d)
  want <- reference(p, g, d)
  states[i] <- fit$status
  stopifnot(is.na(fit$lower) == is.na(want))
  if (!is.na(want)) gap[i] <- abs(fit$lower - want)
  if (i %% 3L != 0L) stopifnot(fit$lower <= phi)
  w <- fit$witness
  if (fit$status == "bounded") {
    longest <- max(longest, nrow(w))
    stopifnot(identical(w$to, c(w$from[-1L], w$from[1L])),
              abs(exp(mean(log(w$numerator / w$denominator))) - want) < 1e-8)
  }
}
stopifnot(max(gap) < 1e-8, longest >= 4L)
cat("LP comparisons", n, "maximum absolute gap", format(max(gap), digits = 8),
    "longest witness", longest, "\n")
print(table(states))

# Explicitly enumerate every maximum matching, independently of compression.
all_matches <- function(v) {
  if (!length(v)) return(list(matrix(integer(), 0, 2)))
  result <- list()
  for (i in seq_along(v)[-1L]) {
    for (tail in all_matches(v[-c(1L, i)])) {
      result[[length(result) + 1L]] <- rbind(v[c(1L, i)], tail)
    }
  }
  result
}
for (m in 5:8) {
  x <- c(0, 0, 1, 0.25, 0.25, 0.5, 1, 0.75)[seq_len(m)]
  y <- c(1, 1, 0, 0.5, 1, 0.25, 0, 0.5)[seq_len(m)]
  matchings <- all_matches(seq_len(m + m %% 2L))
  for (h in c(-0.6, 0, 0.25, 0.9)) {
    products <- vapply(matchings, function(mat) {
      mat <- mat[mat[, 2] <= m, , drop = FALSE]
      w <- (x[mat[, 1]] - x[mat[, 2]]) * (y[mat[, 1]] - y[mat[, 2]])
      vapply(c(0.1, 0.25, 0.5, 0.75, 0.95), function(b) {
        prod(1 + b * (w - h / 2) / (1 + h / 2))
      }, numeric(1))
    }, numeric(5))
    ref <- log(mean(exp(rowMeans(log(products)))))
    stopifnot(abs(evidence(h, pairs(x, y)) - ref) < 1e-12)
  }
}
cat("Exhaustive odd/even matching comparisons passed for 16 cases.\n")
example(aw_latent_robustness, echo = FALSE)
stopifnot(nrow(fit$candidates) == 7L)
cat("Installed example passed. lpSolve", as.character(packageVersion("lpSolve")), "\n")
