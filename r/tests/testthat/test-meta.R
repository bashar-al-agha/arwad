# aw_meta() and aw_effect() (ADR-0023). They must agree with the model written out with full
# matrices (helper-meta.R) and with the package metafor. Only studies with several effects need
# native code.

test_that("one effect per study: the likelihood, its maximum and the estimates are right", {
  set.seed(1)
  worst <- c(same = 0, better = 0)
  for (i in 1:60) {
    k <- sample(c(3:9, 20), 1)
    p <- if (k < 6) 1L else sample(0:3, 1)
    X <- cbind(rep(1, k), matrix(rnorm(2 * k), k) * 10^sample(-3:3, 1))[, seq_len(p), drop = FALSE]
    v <- exp(rnorm(k, -2, runif(1, 0, 1.5)))
    y <- rnorm(k, 0.3, sqrt(v + sample(c(0, 0.02, 0.2, 2), 1)))
    r <- arwad:::aw_meta_run(y, v, X)
    if (!p) {
      f <- function(t) -sum(log(v + t) + y^2 / (v + t)) / 2
      expect_equal(r$loglik, f(r$tau2), tolerance = 1e-9)
    } else {
      # The restricted likelihood belongs to orthogonal regressors.
      Q <- qr.Q(qr(X))
      f <- function(t) meta_plain(y, diag(v + t), Q)$loglik
      want <- meta_plain(y, diag(v + r$tau2), X)
      worst["same"] <- max(worst["same"], abs(r$loglik - f(r$tau2)), abs(r$b / want$b - 1), abs(r$C / as.numeric(want$C) - 1), abs(r$scale / want$scale - 1))
    }
    t <- c(0, exp(seq(-12, 6, length.out = 150)) * mean(v))
    worst["better"] <- max(worst["better"], vapply(t, f, 0) - r$loglik)
  }
  expect_lt(worst[["same"]], 1e-9)
  expect_lt(worst[["better"]], 1e-9)
})

test_that("subsets and left-out studies are analyses of the others", {
  set.seed(2)
  d <- meta_random(9)
  X <- cbind(1, d$x)
  sets <- outer(2^(0:8), c(511, 127, 301), function(a, b) b %/% a %% 2)
  s <- arwad:::aw_meta_run(d$effect, d$variance, X, use = sets)
  l <- arwad:::aw_meta_run(d$effect, d$variance, X, drop = 1:9)
  g <- arwad:::aw_meta_run(d$effect, d$variance, X, tau2 = c(0, 0.3))
  for (i in 1:3) {
    use <- sets[, i] == 1
    one <- arwad:::aw_meta_run(d$effect[use], d$variance[use], X[use, ])
    expect_equal(c(s$b[i, ], s$tau2[i], s$C[i, ]), c(one$b, one$tau2, one$C), tolerance = 1e-9)
  }
  for (i in 1:9) {
    one <- arwad:::aw_meta_run(d$effect[-i], d$variance[-i], X[-i, ])
    expect_equal(c(l$b[i, ], l$tau2[i], l$C[i, ]), c(one$b, one$tau2, one$C), tolerance = 1e-9)
  }
  for (i in 1:2) expect_equal(g$b[i, ], meta_plain(d$effect, diag(d$variance + c(0, 0.3)[i]), X)$b, tolerance = 1e-9)
})

test_that("several effects per study: the likelihood, its maximum and the estimates are right", {
  skip_if_no_toolchain()
  set.seed(3)
  worst <- c(same = 0, better = 0, drop = 0)
  for (i in 1:25) {
    d <- meta_random(sample(4:12, 1), 4L, sample(c(0, 0.05, 0.5), 1), sample(c(0, 0.05), 1))
    rho <- sample(c(0, 0.6, 0.95), 1)
    X <- if (i %% 2) matrix(1, nrow(d), 1) else cbind(1, d$z)
    e <- list(v = d$variance, study = d$id, rho = rho, K = max(d$id), n = nrow(d))
    r <- arwad:::aw_meta_run2(d$effect, e, X)
    Q <- qr.Q(qr(X))
    f <- function(t, o) meta_plain(d$effect, meta_cov(d$variance, d$id, rho, t, o), Q)$loglik
    want <- meta_plain(d$effect, meta_cov(d$variance, d$id, rho, r$tau2, r$omega2), X)
    worst["same"] <- max(worst["same"], abs(r$loglik - f(r$tau2, r$omega2)), abs(r$b - want$b), abs(r$C / as.numeric(want$C) - 1), abs(r$scale / want$scale - 1))
    o <- optim(c(0.05, 0.05), function(x) -f(abs(x[1]), abs(x[2])), control = list(reltol = 1e-12))
    worst["better"] <- max(worst["better"], -o$value - r$loglik)
    use <- d$id != 2
    one <- arwad:::aw_meta_run2(d$effect[use], list(v = d$variance[use], study = match(d$id[use], unique(d$id[use])), rho = rho), X[use, , drop = FALSE])
    out <- arwad:::aw_meta_run2(d$effect, e, X, drop = 2L)
    worst["drop"] <- max(worst["drop"], abs(c(out$b - one$b, out$tau2 - one$tau2, out$omega2 - one$omega2)))
  }
  expect_lt(worst[["same"]], 1e-9)
  expect_lt(worst[["better"]], 1e-9)
  expect_lt(worst[["drop"]], 1e-7)
  # With one effect per study it is the other calculation.
  d <- meta_random(12)
  one <- arwad:::aw_meta_run(d$effect, d$variance, cbind(1, d$x))
  two <- arwad:::aw_meta_run2(d$effect, list(v = d$variance, study = d$id, rho = 0.6), cbind(1, d$x), at = cbind(one$tau2, 0))
  expect_equal(two[c("b", "C", "scale")], one[c("b", "C", "scale")], tolerance = 1e-9)
})

test_that("effects are those of metafor", {
  skip_if_not_installed("metafor")
  set.seed(4)
  k <- 8
  n1 <- sample(10:80, k)
  n2 <- sample(10:80, k)
  m1 <- rnorm(k, 5)
  m2 <- rnorm(k, 4.5)
  s1 <- runif(k, 0.8, 2)
  s2 <- runif(k, 0.8, 2)
  x1 <- c(0, rbinom(k - 1, n1[-1], 0.2))
  x2 <- c(n2[1], rbinom(k - 1, n2[-1], 0.4))
  r <- runif(k, -0.3, 0.7)
  t <- rnorm(k, 2)
  same <- function(got, want) expect_equal(unlist(got[c("effect", "variance")], use.names = FALSE), c(as.numeric(want$yi), as.numeric(want$vi)), tolerance = 1e-9)
  for (m in c("SMD", "MD", "ROM")) same(aw_effect(m, m1, s1, n1, m2, s2, n2), metafor::escalc(m, m1i = m1, sd1i = s1, n1i = n1, m2i = m2, sd2i = s2, n2i = n2))
  for (m in c("OR", "RR", "RD")) same(aw_effect(m, events1 = x1, n1 = n1, events2 = x2, n2 = n2), metafor::escalc(m, ai = x1, n1i = n1, ci = x2, n2i = n2))
  for (m in c("ZCOR", "COR")) same(aw_effect(m, r = r, n = n1), metafor::escalc(m, ri = r, ni = n1))
  for (m in c("PLO", "PR")) same(aw_effect(m, x1, n1), metafor::escalc(m, xi = x1, ni = n1))
  same(aw_effect("SMD", t = t, n1, n2), metafor::escalc("SMD", ti = t, n1i = n1, n2i = n2))
})

test_that("effects: other inputs, columns and mistakes", {
  # A correlation from its t value, and corrected for the reliabilities.
  r <- c(0.2, -0.4)
  n <- c(30, 50)
  expect_equal(aw_effect("ZCOR", t = r * sqrt((n - 2) / (1 - r^2)), n = n)$effect, atanh(r))
  a <- aw_effect("COR", r, n)
  b <- aw_effect("COR", r, n, rel1 = 0.8, rel2 = 0.5)
  expect_equal(b$effect, a$effect / sqrt(0.4))
  expect_equal(b$variance, a$variance / 0.4)
  d <- aw_effect("ZCOR", r, n, data = data.frame(who = c("A", "B"), r = r, n = n))
  expect_named(d, c("who", "r", "n", "effect", "variance", "size"))
  expect_identical(attr(d, "measure"), "ZCOR")
  expect_equal(d$size, 1 / (n - 3))
  # The size does not contain the effect.
  s <- aw_effect("SMD", mean1 = c(5, 9), sd1 = 1, n1 = 20, mean2 = 5, sd2 = 1, n2 = 30)
  expect_equal(s$size, rep(1 / 20 + 1 / 30, 2))
  expect_error(aw_effect("SMD", 1, 2, 3), "needs `mean1`")
  expect_error(aw_effect("ZCOR", r = 1.2, n = 20), "between -1 and 1 \\(row 1\\)")
  expect_error(aw_effect("ZCOR", r = 0.2, n = 3), "at least 4")
  expect_error(aw_effect("OR", 5, 4, 1, 10), "more events than persons")
  expect_error(aw_effect("ROM", 5, 1, 10, -2, 1, 10), "same sign")
  expect_error(aw_effect("MD", 5, 0, 10, 2, 1, 10), "positive")
  expect_error(aw_effect("ZCOR", r = "a", n = 20), "must be numbers")
  expect_error(aw_effect("ZCOR", r = c(0.1, 0.2, 0.3), n = c(20, 30)), "different lengths")
  expect_error(aw_effect("COR", 0.2, 30, rel1 = 1.2), "Reliabilities")
  expect_error(aw_effect("ZCOR", r, n, data = d), "already has a column `effect`")
})

test_that("estimates, heterogeneity and the usual analyses are those of metafor", {
  skip_if_not_installed("metafor")
  tight <- list(threshold = 1e-13, maxiter = 5000)
  d <- meta_trials()
  d$alloc <- rep(c("a", "b", "c"), length.out = 13)
  for (f in list(~ 1, ~ latitude, ~ latitude + alloc)) {
    a <- aw_meta(d, f, B = 199, checks = FALSE)
    m <- metafor::rma(effect, variance, mods = f, data = d, control = tight)
    h <- metafor::rma(effect, variance, mods = f, data = d, control = tight, test = "knha")
    expect_equal(unname(coef(a)), as.numeric(m$beta), tolerance = 1e-9)
    expect_equal(a$estimates$se, unname(h$se) * max(1, 1 / sqrt(h$s2w)), tolerance = 1e-9)
    expect_equal(a$heterogeneity$tau2, m$tau2, tolerance = 1e-9)
    expect_equal(a$heterogeneity$I2, m$I2 / 100, tolerance = 1e-9)
    expect_equal(c(a$heterogeneity$Q, a$heterogeneity$p.value), c(m$QE, m$QEp), tolerance = 1e-9)
    expect_equal(c(logLik(a)), c(logLik(m)), tolerance = 1e-9)
    p <- if (a$single) a$usual$p.value[3:4] else t(a$usual)
    expect_equal(as.numeric(p), unname(c(m$pval, h$pval)), tolerance = 1e-9)
  }
  a <- aw_meta(d, B = 199, checks = FALSE)
  g <- function(...) { m <- metafor::rma(effect, variance, data = d, control = tight, ...); c(m$beta, m$se, m$ci.lb, m$ci.ub, m$pval) }
  want <- rbind(g(method = "EE"), g(method = "DL"), g(), g(test = "knha"))
  expect_equal(unname(as.matrix(a$usual)), want, tolerance = 1e-9)
  # The limits of tau2 (Q-profile).
  lim <- confint(metafor::rma(effect, variance, data = d, control = tight), control = list(tol = 1e-13))$random["tau^2", c("ci.lb", "ci.ub")]
  expect_equal(c(a$heterogeneity$lower, a$heterogeneity$upper), unname(lim), tolerance = 1e-9)
})

test_that("several effects per study: metafor's model at the same variances, and never a lower likelihood", {
  skip_if_no_toolchain()
  skip_if_not_installed("metafor")
  set.seed(5)
  for (i in 1:4) {
    d <- meta_random(12, 4L, c(0, 0.1)[1 + i %% 2], 0.05)
    d$row <- seq_len(nrow(d))
    rho <- c(0, 0.6)[1 + (i > 2)]
    f <- list(~ 1, ~ x)[[1 + i %% 2]]
    m <- metafor::rma.mv(effect, meta_cov(d$variance, d$id, rho), mods = f, random = ~ 1 | id / row, data = d)
    a <- aw_meta(d, f, study = id, rho = rho, B = 199, checks = FALSE)
    expect_gt(c(logLik(a)) - c(logLik(m)), -1e-9)
    # metafor's search stops earlier; at its variances everything is the same.
    e <- a$data
    e$rho <- rho
    r <- arwad:::aw_meta_run2(e$y, e, e$X, at = matrix(m$sigma2, 1))
    expect_equal(r$b[1, ], as.numeric(m$beta), tolerance = 1e-9)
    expect_equal(r$C[1, ], as.numeric(m$vb), tolerance = 1e-9)
    w <- arwad:::aw_meta_wild(e, m$sigma2[1], m$sigma2[2], matrix(1, 1, 12), as.list(seq_along(coef(a))), robust = FALSE)
    expect_equal(vapply(w$out, `[[`, 0, "se") * w$factor, unname(metafor::robust(m, d$id, adjust = TRUE)$se), tolerance = 1e-9)
  }
})

test_that("robust standard errors with few studies are the published formulas", {
  set.seed(33)
  for (i in 1:6) {
    d <- meta_random(9, 4L, 0.05, 0.02)
    # Also with a study that alone decides about a coefficient.
    d$one <- as.numeric(seq_len(nrow(d)) == 1L)
    X <- unname(model.matrix(list(~ 1, ~ x + z, ~ z + one)[[1 + i %% 3]], d))
    p <- ncol(X)
    e <- list(y = d$effect, v = d$variance, X = X, study = d$id, n = nrow(d), K = 9L, rho = 0.6)
    joint <- if (i %% 3 == 1) 2:3 else integer()
    want <- meta_cr2(d$effect, meta_cov(d$variance, d$id, 0.6, 0.04, 0.03), X, d$id, joint)
    got <- arwad:::aw_meta_robust(e, 0.04, 0.03, diag(p))
    expect_equal(got$se, want$se, tolerance = 1e-8)
    expect_equal(got$df, want$df, tolerance = 1e-8)
    if (length(joint)) expect_equal(arwad:::aw_meta_robust(e, 0.04, 0.03, diag(p)[, joint], TRUE)$p.joint, want$p.joint, tolerance = 1e-8)
  }
  # A study with a very precise and a very imprecise effect: both count.
  y <- c(1, numeric(19))
  X <- cbind(1, rep(c(1, -1), 10))
  id <- rep(1:10, each = 2)
  se <- vapply(c(1e-4, 1e-5, 1e-6), function(least) {
    v <- c(least, 1, rep(0.1, 18))
    got <- arwad:::aw_meta_robust(list(y = y, v = v, X = X, study = id, n = 20L, K = 10L, rho = 0), 0, 0, diag(2))
    if (least == 1e-4) expect_equal(got$se, meta_cr2(y, diag(v), X, id)$se, tolerance = 1e-5)
    got$se[2]
  }, 0)
  expect_equal(se[2:3] / se[1:2], rep(sqrt(0.1), 2), tolerance = 0.02)
})

test_that("the signs of the studies give the p-value and the limits", {
  skip_if_no_toolchain()
  set.seed(6)
  d <- meta_random(10, 3L, 0.05, 0.02)
  a <- aw_meta(d, study = id, checks = FALSE)
  # Written out: the variances are estimated for the mean zero, then all 512 combinations.
  e <- a$data
  p <- function(mean) {
    r <- arwad:::aw_meta_run2(e$y - mean, e, matrix(0, e$n, 0))
    s <- rowsum(solve(meta_cov(e$v, e$study, 0.6, r$tau2, r$omega2), e$y - mean), e$study)
    S <- as.matrix(expand.grid(c(list(1), rep(list(c(1, -1)), 9))))
    t <- abs(S %*% s)
    common <- meta_plain(e$y, meta_cov(e$v, e$study, 0.6), matrix(1, e$n))
    max(mean(t >= t[1] * (1 - 1e-10)), 2 * pnorm(-abs(common$b - mean) / sqrt(common$C[1])))
  }
  expect_equal(arwad:::aw_meta_flip(e, a$test$S, c(0, 0.1)), c(p(0), p(0.1)), tolerance = 1e-9)
  expect_gte(a$estimates$p.value, p(0))
  l <- a$estimates$lower
  u <- a$estimates$upper
  expect_gte(min(p(l + 1e-6), p(u - 1e-6)), 0.05 - 1e-9)
  expect_lt(max(p(l - 1e-6), p(u + 1e-6)), 0.05)
})

test_that("the limits exclude zero exactly when p < 0.05", {
  skip_if_no_toolchain()
  set.seed(7)
  for (i in 1:24) {
    K <- c(4, 7, 10, 15)[1 + i %% 4]
    d <- meta_random(K, if (i %% 3) 1L else 3L, 0.03, 0)
    d$effect <- d$effect - 0.2 + 0.05 * (i %% 5)
    a <- if (K < 10 && i %% 2) aw_meta(d, ~ x, study = id, B = 499, checks = FALSE) else aw_meta(d, study = id, B = 499, checks = FALSE)
    e <- a$estimates
    expect_identical(e$lower > 0 | e$upper < 0, e$p.value < 0.05)
    expect_true(all(e$lower <= e$estimate & e$estimate <= e$upper))
  }
})

test_that("few studies: the largest p-value over the heterogeneities that fit", {
  # Equal variances: the t distribution, whatever the heterogeneity.
  a <- aw_meta(data.frame(effect = c(0.3, 0.9, 0.5, 0.2), variance = 0.05), checks = FALSE)
  y <- c(0.3, 0.9, 0.5, 0.2)
  se <- sqrt(max(var(y), 0.05) / 4)
  expect_equal(a$estimates$se, se, tolerance = 1e-9)
  expect_equal(a$estimates$p.value, 2 * pt(-mean(y) / se, 3), tolerance = 1e-9)
  expect_equal(a$estimates$upper, mean(y) + qt(0.975, 3) * se, tolerance = 1e-9)
  # Written out for unequal ones.
  set.seed(8)
  v <- c(0.01, 0.2, 0.1, 0.4, 0.05)
  y <- c(0.3, 0.6, 0.1, -0.2, 0.4)
  X <- matrix(1, 5)
  s <- arwad:::aw_meta_draws(v, X, X[1, , drop = FALSE], B = 499L)
  w <- arwad:::aw_meta_worst(s, y)
  t <- arwad:::aw_meta_t(y, v, X, X[1, , drop = FALSE])
  true <- s$ways$true
  Q <- vapply(seq_len(ncol(true)), function(i) meta_plain(y, diag(true[, i]), X)$scale * 4, 0)
  # Variances up to the next larger ones are too small for the data, or all from these on too large.
  fits <- 2 * pmin(c(pchisq(Q[-1], 4, lower.tail = FALSE), 1), c(1, pchisq(Q[-1], 4)))
  p <- vapply(s$draws, function(d) (1 + sum(d$t >= abs(t$t[1]) * (1 - 1e-10))) / 500, 0)
  expect_equal(w$p(t$t[1]), min(1, max(pmin(fits / 0.02, p / 0.98))), tolerance = 1e-9)
  expect_true(all(true[, 1] == v) && all(diff(true[1, ]) > 0))
  # What does not fit the data at all is not even simulated, with the same result.
  y <- y / 40
  set.seed(8)
  all <- arwad:::aw_meta_worst(arwad:::aw_meta_draws(v, X, X[1, , drop = FALSE], B = 499L), y)
  set.seed(8)
  some <- arwad:::aw_meta_draws(v, X, X[1, , drop = FALSE], B = 499L, y = y)
  expect_true(any(vapply(some$draws, is.null, NA)))
  some <- arwad:::aw_meta_worst(some, y)
  expect_identical(c(some$limit(), some$p(c(1, 2, 3))), c(all$limit(), all$p(c(1, 2, 3))))
})

test_that("few studies: the t values of simulated data are those of single analyses", {
  # Many studies need fewer data sets, a high level needs more.
  expect_equal(vapply(c(0.95, 0.99, 0.999), arwad:::aw_meta_sets, 0L, B = 4999L, enough = 999L), c(999L, 2000L, 4999L))
  for (p in 1:3) {
    set.seed(20 + p)
    v <- exp(rnorm(9))
    X <- cbind(1, matrix(rnorm(18), 9))[, seq_len(p), drop = FALSE]
    joint <- if (p == 3) 2:3 else integer()
    set.seed(5)
    s <- arwad:::aw_meta_draws(v, X, diag(p), joint, B = 999L)
    set.seed(5)
    E <- matrix(rnorm(9 * 999), 9)
    for (w in c(1, 6, 14)) {
      t <- arwad:::aw_meta_t(E * sqrt(s$ways$true[, w]), v, X, diag(p))
      expect_lt(quantile(abs(s$draws[[w]]$t - abs(t$t)), 0.999), 1e-3)
    }
    if (p < 3) next
    r <- meta_plain(E[, 7] * sqrt(s$ways$true[, 14]), diag(v + t$tau2[7]), X)
    expect_equal(s$draws[[14]]$F[7], drop(r$b[2:3] %*% solve(r$C[2:3, 2:3], r$b[2:3])) / max(1, r$scale) / 2, tolerance = 1e-5)
  }
})

test_that("averages of the effects of a study: imprecise ones count less, and all variances are possible", {
  set.seed(34)
  d <- meta_random(7, 4L)
  e <- arwad:::aw_meta_data(d$effect, d$variance, NULL, d$id, NULL, NULL, ~ x, d, NULL, 0.6)
  a <- arwad:::aw_meta_average(e)
  w <- 1 / (d$variance + 1 / mean(1 / d$variance))
  A <- t(vapply(1:7, function(i) ifelse(d$id == i, w, 0) / sum(w[d$id == i]), w))
  expect_equal(a$y, drop(A %*% d$effect), tolerance = 1e-9)
  expect_equal(a$v, diag(A %*% meta_cov(d$variance, d$id, 0.6) %*% t(A)), tolerance = 1e-9)
  # The variances of the averages for each heterogeneity between and within studies, without and
  # with correlated sampling errors; each column stands for all up to the next larger ones.
  s <- arwad:::aw_meta_typical(a$v, a$X)
  at <- expand.grid(tau2 = c(0, 0.4, 1.5, 5, 15, 50, 200) * s, omega2 = c(0, 1, 3, 10, 40, 200) * s, rho = 0:1)
  for (i in c(1, 10, 42, 43, 60, 84)) expect_equal(a$ways$true[, i], diag(A %*% meta_cov(d$variance, d$id, at$rho[i], at$tau2[i], at$omega2[i]) %*% t(A)), tolerance = 1e-9)
  up <- a$ways$up
  expect_identical(which(is.na(up)), which(at$tau2 == max(at$tau2) | at$omega2 == max(at$omega2)))
  expect_true(all(at$tau2[up] > at$tau2 & at$omega2[up] > at$omega2 & at$rho[up] == 1, na.rm = TRUE))
  down <- a$ways$down
  expect_identical(which(is.na(down)), which(at$tau2 == 0 & at$omega2 == 0))
  expect_true(all(at$tau2[down] == at$tau2 & at$omega2[down] == at$omega2 & at$rho[down] == 0, na.rm = TRUE))
})

test_that("several effects per study: the limits of the heterogeneity, also with a tiny part within the studies", {
  skip_if_no_toolchain()
  set.seed(1)
  id <- rep(1:12, each = 4)
  for (size in c(7, 0.3)) {
    d <- data.frame(effect = rnorm(12, 0, size)[id] + rnorm(48, 0, 0.4), variance = 0.01, id = id)
    a <- aw_meta(d, study = id)
    e <- a$data
    # The likelihood with the best division of the total variance is 1.92 lower at the limits.
    best <- function(total) {
      like <- function(x) arwad:::aw_meta_run2(e$y, e, e$X, at = cbind(total * plogis(x), total * plogis(-x)))$loglik
      x <- seq(-14, 14, length.out = 200)
      x <- x[which.max(like(x))]
      optimize(like, x + c(-0.2, 0.2), maximum = TRUE, tol = 1e-8)$objective
    }
    h <- a$heterogeneity
    expect_equal(2 * (a$test$fit$loglik[1] - vapply(c(h$lower, h$upper), best, 0)), rep(qchisq(0.95, 1), 2), tolerance = 0.01)
    expect_true(all(is.finite(unlist(a$repeated[c("estimate", "p.value")]))))
  }
})

test_that("another heterogeneity: the t test that is exact for it, but no more evidence than before", {
  set.seed(18)
  d <- meta_random(7, tau2 = 0.02)
  X <- cbind(1, d$x)
  a <- aw_meta(d, ~ x, B = 199)
  t2 <- seq(a$heterogeneity$lower, a$heterogeneity$upper, length.out = 21)
  p <- vapply(t2, function(t) {
    r <- meta_plain(d$effect, diag(d$variance + t), X)
    c(r$b, 2 * pt(-abs(r$b) / sqrt(r$scale * diag(r$C)), 5))
  }, numeric(4L))
  r <- a$repeated[a$repeated$kind == "tau2", ]
  expect_equal(matrix(r$estimate, 2), p[1:2, ], tolerance = 1e-9)
  expect_equal(matrix(r$p.value, 2), pmax(p[3:4, ], a$estimates$p.value), tolerance = 1e-9)
  # The same for the mean effect of few studies.
  a <- aw_meta(d, B = 199)
  t2 <- seq(a$heterogeneity$lower, a$heterogeneity$upper, length.out = 21)
  p <- vapply(t2, function(t) {
    r <- meta_plain(d$effect, diag(d$variance + t), X[, 1, drop = FALSE])
    c(r$b, 2 * pt(-abs(r$b) / sqrt(r$scale * r$C[1]), 6))
  }, numeric(2L))
  r <- a$repeated[a$repeated$kind == "tau2", ]
  expect_equal(r$estimate, p[1, ], tolerance = 1e-9)
  expect_equal(r$p.value, pmax(p[2, ], a$estimates$p.value), tolerance = 1e-9)
})

test_that("moderators: groups, several effects and the wild bootstrap", {
  skip_if_no_toolchain()
  set.seed(9)
  d <- meta_random(14, 3L, 0.02, 0.02)
  a <- aw_meta(d, ~ x + z, study = id, B = 299, checks = FALSE)
  # The bootstrap written out for the second coefficient.
  e <- a$data
  f <- a$test$fit
  S <- meta_cov(e$v, e$study, 0.6, f$tau2, f$omega2)
  W <- solve(S)
  X <- e$X
  A <- solve(crossprod(X, W %*% X))
  X0 <- X[, -2]
  r0 <- drop(e$y - X0 %*% solve(crossprod(X0, W %*% X0), crossprod(X0, W %*% e$y)))
  t <- function(y) {
    b <- A %*% crossprod(X, W %*% y)
    u <- rowsum(X * drop(W %*% (y - X %*% b)), e$study) %*% A[, 2]
    b[2] / sqrt(sum(u^2))
  }
  set.seed(10)
  for (i in 1:5) {
    signs <- arwad:::aw_meta_signs(14L, 99L)
    got <- arwad:::aw_meta_wild(e, f$tau2, f$omega2, signs, list(2L), robust = FALSE)$out[[1]]
    want <- apply(signs, 1, function(s) t(r0 * s[e$study]))
    expect_equal(sqrt(got$f), abs(want[1]), tolerance = 1e-9)
    expect_equal(got$p, mean(abs(want) >= abs(want[1]) * (1 - 1e-10)))
  }
  # The limits are the values that the test does not reject.
  got <- arwad:::aw_meta_wild(e, f$tau2, f$omega2, signs, list(2L), 0.95, robust = FALSE)$out[[1]]
  p <- vapply(c(got$limits + c(1e-6, -1e-6), got$limits - c(1e-6, -1e-6)), function(value) {
    r <- e$y - value * X[, 2]
    r <- drop(r - X0 %*% solve(crossprod(X0, W %*% X0), crossprod(X0, W %*% r)))
    w <- apply(signs, 1, function(s) t(r * s[e$study]))
    mean(abs(w) >= abs(w[1]) * (1 - 1e-10))
  }, 0)
  expect_true(all(p[1:2] >= 0.05) && all(p[3:4] < 0.05))
  # With robust standard errors as well: the larger p-value and the wider limits.
  both <- arwad:::aw_meta_wild(e, f$tau2, f$omega2, signs, list(2L, 3L, 2:3), 0.95)
  r <- arwad:::aw_meta_robust(e, f$tau2, f$omega2, diag(3))
  one <- arwad:::aw_meta_wild(e, f$tau2, f$omega2, signs, list(2L, 3L, 2:3), 0.95, robust = FALSE)
  for (j in 2:3) {
    now <- both$out[[j - 1]]
    b <- both$b[j]
    expect_equal(now$p, max(one$out[[j - 1]]$p, 2 * pt(-abs(b) / r$se[j], r$df[j])), tolerance = 1e-9)
    half <- qt(0.975, r$df[j]) * r$se[j]
    expect_equal(unname(now$limits), c(min(one$out[[j - 1]]$limits[1], b - half), max(one$out[[j - 1]]$limits[2], b + half)), tolerance = 1e-9)
  }
  expect_equal(both$out[[3]]$p, max(one$out[[3]]$p, arwad:::aw_meta_robust(e, f$tau2, f$omega2, diag(3)[, 2:3], TRUE)$p.joint))
  # A factor: the mean of each group is the same with and without an intercept.
  for (study in list(NULL, d$id)) {
    set.seed(11)
    g <- aw_meta(d, ~ kind, study = study, B = 299, checks = FALSE)
    h <- aw_meta(d, ~ 0 + kind, study = study, B = 299, checks = FALSE)
    expect_equal(g$groups$estimate, unname(coef(h)), tolerance = 1e-9)
    p <- predict(g, data.frame(kind = c("a", "b", "c")))
    expect_equal(unname(as.matrix(p[1:3])), unname(as.matrix(g$groups)), tolerance = 1e-9)
  }
  expect_match(g$verdict[1], "`kind` = b", fixed = TRUE)
  expect_match(h$verdict[1], "`kind` = a", fixed = TRUE)
})

test_that("units and the order of the rows do not matter", {
  skip_if_no_toolchain()
  set.seed(12)
  d <- meta_random(8, 1L, 0.05)
  one <- function(d, ...) {
    set.seed(1)
    aw_meta(d, ..., B = 299)
  }
  a <- one(d)
  b <- one(transform(d, effect = 1000 * effect, variance = 1e6 * variance))
  expect_equal(unlist(b$estimates) / c(1000, 1000, 1000, 1000, 1), unlist(a$estimates), tolerance = 1e-8)
  expect_equal(b$repeated$p.value, a$repeated$p.value, tolerance = 1e-8)
  m <- one(d, ~ x)
  k <- one(transform(d, x = 5 + 0.001 * x), ~ x)
  expect_equal(k$estimates$p.value[2], m$estimates$p.value[2], tolerance = 1e-8)
  expect_equal(k$estimates$estimate[2] / 1000, m$estimates$estimate[2], tolerance = 1e-8)
  e <- meta_random(12, 3L, 0.05)
  s <- sample(nrow(e))
  expect_equal(coef(aw_meta(e[s, ], study = id, checks = FALSE)), coef(aw_meta(e, study = id, checks = FALSE)), tolerance = 1e-8)
  # Without data frame columns of these names: vectors.
  expect_equal(coef(aw_meta(effect = d$effect, se = sqrt(d$variance), checks = FALSE, B = 199)), coef(a), tolerance = 1e-9)
})

test_that("checks of publication bias", {
  d <- meta_trials()
  a <- aw_meta(d)
  # Weighting significant results down by the number found makes the mean effect zero.
  s <- a$selection
  y <- -d$effect
  w <- 1 / (d$variance + a$heterogeneity$tau2)
  yes <- y / sqrt(d$variance) > qnorm(0.975)
  at <- function(eta) {
    u <- w * ifelse(yes, 1 / eta, 1)
    m <- sum(u * y) / sum(u)
    c(m, m - qt(0.975, 12) * sqrt(sum(u^2 * (y - m)^2) * 13 / 12) / sum(u))
  }
  expect_equal(s[["significant"]], sum(yes))
  expect_lt(abs(at(s[["limit"]])[2]), 1e-8)
  if (is.finite(s[["mean"]])) expect_lt(abs(at(s[["mean"]])[1]), 1e-8)
  # Every subset of at least half of the studies.
  expect_true(a$subsets$all)
  expect_length(a$subsets$estimate, sum(choose(13, 7:13)))
  i <- match(2^13 - 1, a$subsets$code)
  expect_equal(a$subsets$estimate[i], a$estimates$estimate, tolerance = 1e-7)
  # Small and large studies: metafor's regression on the standard error.
  skip_if_not_installed("metafor")
  d$size <- d$variance
  b <- arwad:::aw_meta_small(arwad:::aw_meta_data(d$effect, d$variance, NULL, NULL, NULL, NULL, NULL, d, NULL, 0.6), 0.95, 199L)
  m <- metafor::rma(d$effect, d$variance, mods = ~ sqrt(d$variance), control = list(threshold = 1e-13, maxiter = 5000))
  expect_equal(c(b$large[["estimate"]], b$slope), as.numeric(m$beta), tolerance = 1e-9)
  # Trim and fill: the same studies are missing, and the estimate is that of all of them.
  set.seed(13)
  for (i in 1:10) {
    v <- exp(rnorm(15, -2))
    y <- rnorm(15, 0.3 + (i %% 3 - 1) * sqrt(v), sqrt(v + 0.05))
    f <- arwad:::aw_meta_fill(y, v)
    m <- metafor::trimfill(metafor::rma(y, v, control = list(threshold = 1e-13, maxiter = 5000)))
    expect_identical(c(f$missing, f$side), c(as.character(m$k0), m$side))
    expect_equal(f$estimate, as.numeric(metafor::rma(f$effect, f$variance, control = list(threshold = 1e-13, maxiter = 5000))$beta), tolerance = 1e-9)
  }
  # Studies of almost the same size cannot be compared.
  expect_null(arwad:::aw_meta_fill(c(0.1, 0.2, 0.3, 0.4), c(1, rep(1 + 1e-8, 3))))
  expect_null(aw_meta(data.frame(effect = c(0.1, 0.2, 0.3, 0.4), variance = c(1, rep(1 + 1e-8, 3))), B = 199)$filled)
})

test_that("a new study: the limits count the uncertain heterogeneity", {
  set.seed(14)
  d <- meta_random(9)
  a <- aw_meta(d, checks = FALSE, B = 199)
  # tau2 from its confidence distribution, drawn at random instead of at its quantiles.
  q <- function(t) sum((d$effect - weighted.mean(d$effect, 1 / (d$variance + t)))^2 / (d$variance + t))
  t2 <- vapply(rchisq(4000, 8), function(x) if (q(0) <= x) 0 else uniroot(function(t) q(t) - x, c(0, 1e4), tol = 1e-10)$root, 0)
  w <- outer(d$variance, t2, function(v, t) 1 / (v + t))
  new <- colSums(w * d$effect) / colSums(w) + rnorm(4000) * sqrt(1 / colSums(w) + t2)
  expect_lt(max(abs(ecdf(new)(a$new.study) - c(0.025, 0.975))), 0.01)
  expect_equal(unlist(predict(a), use.names = FALSE), unname(c(unlist(a$estimates[c("estimate", "lower", "upper")]), a$new.study)))
  # Where the mean effect can be, the effect in a new study can be too: three very unequal studies.
  b <- aw_meta(data.frame(effect = c(-0.1, 0.2, 0.3), variance = c(1e-4, 1, 2)), checks = FALSE, B = 199)
  expect_identical(unname(b$new.study), c(b$estimates$lower, b$estimates$upper))
  # On the scale of ratios.
  b <- aw_meta(meta_trials(), checks = FALSE)
  expect_equal(unlist(predict(b)), exp(unlist(predict(b, transform = FALSE))))
  # predict() leaves the random numbers of the session as they are.
  m <- aw_meta(d, ~ x, checks = FALSE, B = 199)
  set.seed(15)
  p <- predict(m, data.frame(x = c(0, 1)))
  u <- runif(1)
  set.seed(15)
  expect_identical(runif(1), u)
  expect_equal(p$estimate, coef(m)[[1]] + c(0, 1) * coef(m)[[2]], tolerance = 1e-9)
  expect_true(all(p$new.lower < p$lower & p$upper < p$new.upper))
})

test_that("the verdict says what was found", {
  set.seed(1)
  a <- aw_meta(meta_trials())
  expect_match(a$verdict[1], "^The mean risk ratio is 0.489 \\(95% confidence interval 0.3")
  expect_identical(a$conclusion$holds[["mean"]], "yes")
  expect_match(paste(a$verdict, collapse = " "), "in a new study the risk ratio can lie between 0.12[0-9]* and 1.8")
  expect_output(print(a), "Usual analyses, for comparison")
  expect_output(print(a), "without one study")
  # An effect that is not shown.
  none <- aw_meta(data.frame(effect = c(0.3, -0.4, 0.1, 0.5, -0.2, 0.05), variance = 0.04))
  expect_match(none$verdict[1], "^An effect is not shown")
  # One study decides.
  one <- aw_meta(data.frame(effect = c(rep(c(0.02, -0.02), 6), 0.9), variance = c(rep(0.02, 12), 0.0005)), labels = c(letters[1:12], "the large one"))
  if (one$estimates$p.value < 0.05) expect_match(one$conclusion$holds[["mean"]], "weaker|no")
  m <- aw_meta(meta_trials(), ~ latitude, B = 999)
  expect_match(m$verdict[1], "^`latitude` changes the effect: one unit more multiplies the risk ratio by 0.971")
  expect_match(paste(m$verdict, collapse = " "), "It accounts for 76% of the variance between the studies")
  # Proportions have no test against zero.
  p <- aw_meta(aw_effect("PLO", events = c(3, 6, 2, 9, 5, 7), n = 40), B = 199)
  expect_true(is.na(p$estimates$p.value))
  expect_match(p$verdict[1], "^The mean proportion is 0.1")
})

test_that("small and strange data", {
  skip_if_no_toolchain()
  two <- aw_meta(data.frame(effect = c(0.3, 0.5), variance = c(0.02, 0.03)), B = 199)
  expect_true(all(is.finite(unlist(two$estimates))))
  same <- aw_meta(data.frame(effect = rep(0.2, 12), variance = 0.01))
  expect_equal(same$heterogeneity$tau2, 0)
  # Effects that are alike by chance do not give narrower limits than their sampling errors.
  expect_gte(same$estimates$upper - 0.2, qnorm(0.975) * sqrt(0.01 / 12) * (1 - 1e-9))
  d <- meta_random(12)
  d$effect[3] <- NA
  d$x[5] <- NA
  expect_identical(aw_meta(d, ~ x, B = 199, checks = FALSE)$data$omitted, 2L)
  expect_identical(nobs(aw_meta(d, B = 199, checks = FALSE)), 11L)
  few <- meta_random(5, 4L)
  a <- aw_meta(few, study = id, B = 199)
  expect_output(print(a), "the effects of each study are averaged first")
  expect_identical(a$test$data$n, 5L)
  expect_error(aw_meta(data.frame(a = 1:3)), "Which column has the effects")
  expect_error(aw_meta(data.frame(effect = 1:3)), "Which column has the sampling variances")
  expect_error(aw_meta(data.frame(effect = 1:3, variance = c(1, -1, 1))), "larger than zero \\(row 2\\)")
  expect_error(aw_meta(data.frame(effect = 1, variance = 1)), "at least two")
  expect_error(aw_meta(d, ~ x + I(2 * x)), "cannot be told apart")
  expect_error(aw_meta(meta_random(3), ~ kind), "leave moderators out")
  expect_error(aw_meta(d, x ~ 1), "without a left side")
  expect_error(aw_meta(d, rho = 1), "0 to 0.99")
  expect_error(aw_meta(d, measure = "cohen"), "must be one of")
  expect_error(aw_meta(1:3), "data frame")
  expect_error(aw_meta(d, study = 1:3), "3 values for 12 effects")
  expect_error(aw_meta(d, B = 10), "`B`")
  expect_error(predict(aw_meta(d, ~ x, B = 199, checks = FALSE)), "newdata")
  expect_error(confint(aw_meta(d, B = 199, checks = FALSE), level = 0.9), "repeat it with")
})

test_that("rare data: one study with several effects, no intercept, very few studies", {
  skip_if_no_toolchain()
  # Without the only study with two effects, the variances between and within the studies cannot
  # be told apart; their sum is the variance of the others.
  d <- data.frame(effect = c(0.1, 0.3, seq(-0.5, 0.5, length.out = 9)), variance = 0.05, id = c(1, 1, 2:10))
  a <- aw_meta(d, study = id, B = 199)
  f <- arwad:::aw_meta_fit(a$data, drop = 0:10)
  r <- aw_meta(d[-(1:2), ], B = 199, checks = FALSE)
  expect_equal(f$tau2[2], r$heterogeneity$tau2, tolerance = 1e-9)
  expect_identical(f$omega2[2], 0)
  expect_true(all(is.finite(f$b)) && all(is.finite(a$repeated$p.value)))
  # The averages of few studies keep the names of the studies.
  d <- data.frame(effect = c(0.1, 0.3, 0.2, 0.4, 0.5, 0.25), variance = 0.05, id = c(1, 1, 2:5), lab = c("A", "A", "B", "C", "D", "E"))
  a <- aw_meta(d, study = id, labels = lab, B = 199)
  expect_identical(a$repeated$what[a$repeated$kind == "without"], c("A", "B", "C", "D", "E"))
  # Models without an intercept.
  d <- data.frame(effect = 0.2 * (1:10) - 1, variance = 0.05, x = 1:10, id = c(1, 1, 2:9))
  a <- aw_meta(d, ~ 0 + x, B = 199)
  expect_identical(dim(a$usual), c(2L, 1L))
  expect_null(a$small$large)
  expect_output(print(a), "Usual p-values")
  p <- predict(a, data.frame(x = c(0, 2)))
  expect_identical(c(p$estimate[1], p$lower[1], p$upper[1]), c(0, 0, 0))
  expect_true(all(is.finite(unlist(p))) && p$new.lower[1] < 0 && p$new.upper[1] > 0)
  a <- aw_meta(d, ~ 0 + x, study = id, B = 199)
  expect_match(a$repeated$what[a$repeated$kind == "tau2"], "^[0-9.e-]+ between and [0-9.e-]+ within studies$")
  p <- predict(a, data.frame(x = c(0, 2)))
  expect_identical(c(p$estimate[1], p$lower[1], p$upper[1]), c(0, 0, 0))
  expect_true(all(is.finite(unlist(p))) && p$lower[2] < p$estimate[2])
  # Three studies are too few for trim and fill, two for leaving one out.
  a <- aw_meta(data.frame(effect = c(-0.1, 0.2, 0.3), variance = c(1e-4, 1, 2)), B = 199)
  expect_null(a$filled)
  expect_output(print(a), "without one study")
  d <- data.frame(effect = c(-0.1, 0.1, -0.2, 0.2), variance = 0.05, id = c(1, 1, 2, 2), z = c(1, -1, 1, -1))
  expect_output(print(aw_meta(d, ~ 0 + z, study = id, B = 199)), "Meta-analysis of 4 effects")
  # Not a number is not a result.
  expect_error(aw_effect("COR", t = 0, n = 2), "`n` must be at least 3")
  expect_error(aw_effect("ROM", mean1 = 0, sd1 = 1, n1 = 10, mean2 = 0, sd2 = 1, n2 = 10), "same sign")
})

test_that("effects without any difference are no evidence, and nothing is 0 / 0", {
  skip_if_no_toolchain()
  a <- aw_meta(data.frame(effect = numeric(5), variance = 0.05), B = 199)
  expect_identical(c(a$estimates$estimate, a$estimates$p.value, a$heterogeneity$Q), c(0, 1, 0))
  expect_equal(a$estimates$lower, -a$estimates$upper)
  expect_match(a$verdict, "more alike than chance explains (p < 0.001): are the sampling variances right?", fixed = TRUE, all = FALSE)
  d <- data.frame(effect = 0.2, variance = 0.05, id = rep(1:12, each = 2), kind = rep(c("a", "b"), each = 2))
  for (study in list(NULL, d$id)) {
    a <- aw_meta(d, ~ kind, study = study, B = 199)
    expect_equal(unlist(a$estimates["kindb", c("estimate", "p.value")], use.names = FALSE), c(0, 1))
    expect_false(any(grepl("NaN|NA", capture.output(print(a)))))
  }
  # Effects that lie on a line by chance: the sampling errors alone allow this slope, whatever
  # their correlation within the studies is.
  d$x <- d$id + rep(c(0, 0.5), 12)
  d$effect <- 0.02 * d$x + rep(c(1e-4, -1e-4, 2e-4), 8)
  a <- aw_meta(d, ~ x, study = id, B = 199, checks = FALSE)
  X <- a$data$X
  W <- solve(meta_cov(d$variance, d$id, 0.6))
  M <- (W %*% X %*% solve(crossprod(X, W %*% X)))[, 2] * sqrt(0.05)
  se <- sqrt(min(sum(M^2), sum(rowsum(M, d$id)^2)))
  e <- a$estimates["x", ]
  expect_equal(e$p.value, 2 * pnorm(-e$estimate / se), tolerance = 1e-9)
  expect_equal(e$upper - e$estimate, qnorm(0.975) * se, tolerance = 1e-9)
})

test_that("a coefficient that one study alone decides", {
  skip_if_no_toolchain()
  set.seed(31)
  d <- meta_random(12, 2L)
  # Only the first study has two values: how much the studies differ says nothing about it.
  d$variance[2] <- d$variance[1]
  d$one <- c(1, -1, numeric(nrow(d) - 2L))
  a <- aw_meta(d, ~ x + one, study = id, B = 199)
  expect_identical(unlist(a$estimates["one", c("lower", "upper", "p.value")], use.names = FALSE), c(-Inf, Inf, 1))
  expect_true(all(is.finite(unlist(a$estimates["x", ]))))
  expect_match(a$verdict, "Only one study says something about this: study 1.", fixed = TRUE, all = FALSE)
  # The test of all moderators leaves it out.
  expect_identical(a$joint$which, 2L)
  expect_identical(a$joint$p.value, a$estimates["x", "p.value"])
  # Nearly the same, with other variances: the limits say that nothing is known.
  d$variance[2] <- 2 * d$variance[1]
  e <- aw_meta(d, ~ x + one, study = id, B = 199, checks = FALSE)
  expect_gt(max(e$test$share), 0.9)
  expect_gt(e$estimates["one", "upper"] - e$estimates["one", "lower"], 50 * e$estimates["one", "se"])
  expect_gt(e$estimates["one", "p.value"], 0.5)
  # If it is the same for all effects of the study, one average per study gives an answer.
  d$third <- as.numeric(d$id == 3)
  b <- aw_meta(d, ~ third, study = id, B = 199)
  expect_identical(b$kind, "normal")
  expect_true(all(is.finite(unlist(b$estimates))))
  expect_output(print(b), "The effects of each study are averaged first")
  expect_true(all(is.finite(unlist(predict(b, data.frame(third = 1))))))
  # One effect per study: the share of the study is named, and that it cannot be left out.
  d <- meta_random(12)
  d$third <- as.numeric(d$id == 3)
  d$effect[3] <- mean(d$effect[-3])
  b <- aw_meta(d, ~ third, B = 199)
  w <- 1 / (d$variance + b$heterogeneity$tau2)
  x <- d$third - weighted.mean(d$third, w)
  expect_equal(b$test$share[2], w[3] * x[3]^2 / sum(w * x^2), tolerance = 1e-9)
  expect_match(b$verdict[1], "Nearly only one study says something about this: study 3.", fixed = TRUE)
  expect_match(b$verdict[1], "without any single study that can be left out.", fixed = TRUE)
  d <- data.frame(effect = c(0, 0.45, 0.52, 0.5, 0.55, 0.48, 0.44, 0.53, 0.51, 0.49), variance = 0.05, x = c(1, numeric(9)))
  b <- aw_meta(d, ~ 0 + x, B = 199)
  expect_identical(b$estimates$p.value, 1)
})

test_that("mean proportions have limits but no test, and the header counts the combinations", {
  skip_if_no_toolchain()
  d <- aw_effect("PLO", c(24, 26, 25, 2, 3, 1), 50, data = data.frame(kind = rep(c("a", "b"), each = 3)))
  a <- aw_meta(d, ~ 0 + kind, B = 199)
  expect_true(all(is.na(a$estimates$p.value)) && is.na(a$joint$p.value))
  expect_false(any(grepl("effect is not shown", a$verdict)))
  expect_identical(is.na(aw_meta(d, ~ kind, B = 199)$estimates$p.value), c(TRUE, FALSE))
  set.seed(32)
  d <- meta_random(5, 3L)
  expect_output(print(aw_meta(d, ~ z, study = id, B = 199, checks = FALSE)), "from 16 combinations of the studies' signs")
  # Ten studies have too few combinations of signs for limits of 99.9%.
  d <- meta_random(10)
  a <- aw_meta(d, level = 0.999)
  expect_identical(c(a$estimates$lower, a$estimates$upper), c(-Inf, Inf))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot(a))
  expect_silent(plot(a, "subsets"))
  expect_silent(plot(aw_meta(data.frame(effect = numeric(10), variance = 0.05), level = 0.999), "subsets"))
  d$name <- strrep("a long name of a study ", 6)
  expect_silent(plot(aw_meta(d, labels = name, checks = FALSE)))
})

test_that("random strange data: a result that agrees with itself, or a clear message", {
  skip_if_no_toolchain()
  old <- options(warn = 2)
  grDevices::pdf(NULL)
  on.exit({ grDevices::dev.off(); options(old) })
  clear <- "leave moderators out|cannot be told apart|can be applied only to factors with 2 or more levels"
  ran <- 0L
  for (i in 1:30) {
    z <- meta_strange(i)
    a <- tryCatch(do.call(aw_meta, z), error = function(e) if (!grepl(clear, conditionMessage(e))) stop("data set ", i, ": ", conditionMessage(e)))
    if (is.null(a)) next
    ran <- ran + 1L
    e <- a$estimates
    test <- !is.na(e$p.value)
    expect_true(all(is.finite(e$estimate) & e$lower <= e$estimate & e$estimate <= e$upper), label = i)
    expect_identical((e$lower > 0 | e$upper < 0)[test], (e$p.value < 1 - a$level - 1e-12)[test], label = i)
    expect_false(any(grepl("NaN|\\bNA\\b|00000000", capture.output(print(a)))), label = i)
    for (type in c("forest", "funnel")) plot(a, type)
    p <- predict(a, z$data[1:2, ])
    expect_true(all(p$new.lower <= p$lower & p$lower <= p$estimate & p$estimate <= p$upper & p$upper <= p$new.upper), label = i)
  }
  expect_gt(ran, 20L)
})

test_that("the figures are drawn", {
  skip_if_no_toolchain()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  a <- aw_meta(meta_trials())
  for (type in c("forest", "funnel", "subsets")) expect_silent(plot(a, type))
  set.seed(16)
  b <- aw_meta(meta_random(12, 3L), ~ x, study = id, B = 199, checks = FALSE)
  expect_silent(plot(b, sort = TRUE))
  expect_silent(plot(b, "funnel"))
  expect_error(plot(b, "subsets"), "no results for subsets")
})
