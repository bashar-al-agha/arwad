# A linear regression compared with itself, each time with folds of its own: how does t vary?
# The formula of the specification (spec/methods/cvpat-pair) for many cases, K folds, R repetitions
# and p coefficients: t^2 = c^2 (Q1 - Q2)^2 / (Q1 + Q2), where c = (2K - 1) / (2K - 2) and Q1 and Q2 are
# independent chi-squared variables with v = R p (K - 1) degrees of freedom, one for each model.
# So the variance of t is c^2 2v / (v + 1), not 1. README.md has the derivation.
# Base R only. Run from the repository root: Rscript research/cvpat/formula.R > research/cvpat/formula.log
cat(R.version.string, "\n\n")
n <- 500L

# The squared error of each case, predicted without its fold: with X_F and e_F the rows and the
# residuals of the fold, its errors are e_F + X_F (X'X - X_F'X_F)^-1 X_F' e_F.
losses <- function(X, e, K, reps) {
  XX <- crossprod(X)
  total <- numeric(n)
  for (r in seq_len(reps)) {
    fold <- sample(rep_len(seq_len(K), n))
    for (k in seq_len(K)) {
      i <- which(fold == k)
      XF <- X[i, , drop = FALSE]
      total[i] <- total[i] + (e[i] + XF %*% solve(XX - crossprod(XF), crossprod(XF, e[i])))^2
    }
  }
  total / reps
}

# The formula for the errors against the plain way, one regression for each fold.
set.seed(1)
X <- cbind(1, matrix(rnorm(3 * n), n))
y <- drop(X %*% c(1, 0.5, 0, -0.3)) + rnorm(n)
state <- .Random.seed
quick <- losses(X, lm.fit(X, y)$residuals, 10L, 1L)
assign(".Random.seed", state, envir = globalenv())
fold <- sample(rep_len(1:10, n))
plain <- numeric(n)
for (k in 1:10) plain[fold == k] <- (y[fold == k] - X[fold == k, ] %*% lm.fit(X[fold != k, ], y[fold != k])$coefficients)^2
stopifnot(all.equal(quick, plain, tolerance = 1e-12))

spread <- function(K, v) ((2 * K - 1) / (2 * K - 2))^2 * 2 * v / (v + 1)
# Q1 + Q2 has 2v degrees of freedom and is independent of the share Q1 / (Q1 + Q2), a beta variable.
rate <- function(K, v) {
  z <- qnorm(0.975) * (2 * K - 2) / (2 * K - 1)
  2 * integrate(function(b) dbeta(b, v / 2, v / 2) * pchisq((z / (2 * b - 1))^2, 2 * v, lower.tail = FALSE), 0.5, 1,
                rel.tol = 1e-8)$value
}

cat(n, "cases; 10,000 data sets in each row, 2,000 with 10 repetitions\n")
cat("   folds  coefficients  repetitions   variance of t: simulated  formula   p < 0.05: simulated  formula\n")
for (k in list(c(2, 4, 1), c(3, 4, 1), c(5, 4, 1), c(10, 4, 1), c(20, 4, 1), c(10, 1, 1), c(10, 2, 1), c(10, 8, 1),
               c(5, 4, 10), c(10, 4, 10))) {
  K <- k[1L]
  p <- k[2L]
  reps <- k[3L]
  t <- vapply(seq_len(if (reps == 1) 10000L else 2000L), function(s) {
    X <- cbind(1, matrix(rnorm((p - 1) * n), n))
    e <- lm.fit(X, rnorm(n))$residuals
    d <- losses(X, e, K, reps) - losses(X, e, K, reps)
    mean(d) / (sd(d) / sqrt(n))
  }, 0)
  v <- reps * p * (K - 1)
  cat(sprintf("   %5d  %12d  %11d   %24.2f  %7.2f   %18.1f%%  %6.1f%%\n", K, p, reps, var(t), spread(K, v),
              100 * mean(abs(t) > qnorm(0.975)), 100 * rate(K, v)))
}
