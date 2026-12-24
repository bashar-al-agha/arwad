# The calculations of aw_meta() against metafor and clubSandwich on random meta-analyses: 400 with
# one effect per study (3 to 40 studies, up to two moderators) against rma.uni(), and 100 with
# several effects per study (up to two moderators) against rma.mv() and the robust tests CR2.
# Run from the repository root: Rscript research/meta/equivalence.R > research/meta/equivalence.log
suppressPackageStartupMessages({
  library(arwad)
  library(metafor)
  library(clubSandwich)
})
cat("metafor ", format(packageVersion("metafor")), ", clubSandwich ", format(packageVersion("clubSandwich")), "\n\n", sep = "")
rel <- function(a, b) max(abs(a - b) / (abs(b) + 1e-3))

set.seed(1)
worst <- c("log-likelihood" = 0, tau2 = 0, coefficients = 0, "standard errors" = 0, Q = 0, "Knapp-Hartung scale" = 0)
lower <- 0
stopped <- 0L
for (i in 1:400) {
  n <- sample(c(3:12, 20, 40), 1)
  p <- if (n < 6) 1L else sample(1:3, 1)
  X <- cbind(1, matrix(rnorm(n * (p - 1L)), n))
  v <- exp(rnorm(n, -2, runif(1, 0, 1.5)))
  y <- rnorm(n, X %*% rnorm(p), sqrt(v + sample(c(0, 0.02, 0.2, 2), 1)))
  a <- arwad:::aw_meta_run(y, v, X)
  m <- tryCatch(rma.uni(y, v, mods = ~ X - 1, method = "REML", test = "knha", control = list(threshold = 1e-13, maxiter = 5000)), error = function(e) NULL, warning = function(w) NULL)
  if (is.null(m)) {
    stopped <- stopped + 1L
    next
  }
  lik <- a$loglik - (n - p) / 2 * log(2 * pi)
  # Where metafor ends at another peak of the likelihood, only the height counts.
  if (lik - c(logLik(m)) > 1e-7) {
    lower <- lower + 1L
    next
  }
  now <- c(abs(lik - c(logLik(m))), rel(a$tau2, m$tau2), rel(a$b[1, ], as.numeric(m$beta)), rel(sqrt(a$scale * diag(matrix(a$C[1, ], p))), m$se), rel(arwad:::aw_meta_q(y, v, X, 0), m$QE), rel(a$scale, m$s2w))
  worst <- pmax(worst, now)
}
cat("400 meta-analyses with one effect per study, largest differences from rma.uni()\n")
print(signif(worst, 2))
cat("metafor stopped with a warning or an error in ", stopped, " and ended at a lower peak in ", lower, "\n\n", sep = "")

set.seed(2)
worst <- c("log-likelihood below metafor's" = -Inf, "coefficients at metafor's variances" = 0, "standard errors at metafor's variances" = 0, "robust standard errors" = 0, "CR2 standard errors" = 0, "their degrees of freedom" = 0,
           "p-values" = 0, "joint p-value (HTZ)" = 0, "tau (square roots of both variances)" = 0)
higher <- stopped <- none <- 0L
for (i in 1:100) {
  K <- sample(c(6:12, 25), 1)
  m <- c(3, sample(1:5, K - 1L, TRUE))
  id <- rep(seq_len(K), m)
  n <- length(id)
  row <- seq_len(n)
  rho <- sample(c(0, 0.3, 0.8), 1)
  p <- 1L + i %% 3L
  # The first moderator differs within the studies, the second one does not.
  X <- cbind(rep(1, n), rnorm(n), rnorm(K)[id])[, seq_len(p), drop = FALSE]
  v <- exp(rnorm(n, -2, 0.8))
  V <- outer(id, id, "==") * rho * sqrt(outer(v, v))
  diag(V) <- v
  y <- 0.3 + rnorm(K, 0, sample(c(0, 0.3, 1), 1))[id] + rnorm(n, 0, sample(c(0, 0.3), 1)) + drop(t(chol(V)) %*% rnorm(n))
  fit <- tryCatch(rma.mv(y, V, mods = ~ X - 1, random = ~ 1 | id / row), error = function(e) NULL, warning = function(w) NULL)
  if (is.null(fit)) {
    stopped <- stopped + 1L
    next
  }
  d <- list(y = y, v = v, study = id, rho = rho, K = K, n = n, X = X)
  best <- arwad:::aw_meta_run2(y, d, X)
  same <- arwad:::aw_meta_run2(y, d, X, at = matrix(fit$sigma2, 1L))
  lik <- best$loglik - (n - p) / 2 * log(2 * pi)
  w <- arwad:::aw_meta_wild(d, fit$sigma2[1L], fit$sigma2[2L], matrix(1, 1L, K), as.list(seq_len(p)), robust = FALSE)
  r <- arwad:::aw_meta_robust(d, fit$sigma2[1L], fit$sigma2[2L], diag(p))
  k <- coef_test(fit, vcov = "CR2", cluster = id, test = "Satterthwaite")
  joint <- 0
  if (p > 2L) {
    a <- arwad:::aw_meta_robust(d, fit$sigma2[1L], fit$sigma2[2L], diag(p)[, -1L], TRUE)$p.joint
    b <- Wald_test(fit, constraints = constrain_zero(2:p), vcov = "CR2", cluster = id, test = "HTZ")$p_val
    if (is.finite(a) && is.finite(b)) joint <- abs(a - b) else none <- none + 1L
  }
  higher <- higher + (lik - c(logLik(fit)) > 1e-6)
  worst <- pmax(worst, c(c(logLik(fit)) - lik, rel(same$b[1, ], as.numeric(fit$beta)), rel(sqrt(diag(matrix(same$C[1, ], p))), fit$se), rel(vapply(w$out, `[[`, 0, "se") * w$factor, robust(fit, id)$se),
                         rel(r$se, k$SE), rel(r$df, k$df_Satt), max(abs(2 * pt(-abs(k$tstat), r$df) - k$p_Satt)), joint, if (lik - c(logLik(fit)) < 1e-6) max(abs(sqrt(c(best$tau2, best$omega2)) - sqrt(fit$sigma2))) else 0))
}
cat("100 meta-analyses with several effects per study, largest differences from rma.mv(), robust(), coef_test() and Wald_test()\n")
print(signif(cbind(difference = worst), 2))
cat("metafor stopped with a warning or an error in ", stopped, " and ended at a lower peak in ", higher, "; no joint test with so few studies in ", none, "\n", sep = "")

# A study with a very precise and a very imprecise effect: nine others with variances of 0.1.
d <- data.frame(effect = c(1, rep(0, 19)), variance = c(NA, 1, rep(0.1, 18)), id = rep(1:10, each = 2), z = rep(c(1, -1), 10))
X <- cbind(1, d$z)
least <- 10^-(2:7)
se <- vapply(least, function(v) {
  d$variance[1L] <- v
  ours <- arwad:::aw_meta_robust(list(y = d$effect, v = d$variance, X = X, study = d$id, n = 20L, K = 10L, rho = 0), 0, 0, diag(2))
  fit <- rma.mv(effect, diag(variance), mods = ~ z, random = ~ 1 | id, data = d, sigma2 = 0)
  c(aw_meta = ours$se[2L], clubSandwich = coef_test(fit, vcov = "CR2", cluster = d$id)$SE[2L])
}, c(0, 0))
cat("\nStandard error (CR2) of a moderator, when one study has the variances 1 and v\n")
print(signif(cbind(v = least, t(se)), 3))
