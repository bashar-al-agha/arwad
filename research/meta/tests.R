# How often are the tests and limits wrong? Simulated meta-analyses without a mean effect
# (or without an effect of the moderators): share of p-values below 0.05, in percent, which
# is also how often 95% limits miss the true value. 5 is right.
#
#   Rscript tests.R             all parts, one after the other
#   PARTS=3 Rscript tests.R 2   the second of three shares of the cases, for several processes
#   RESULTS=<dir>               where the results of the cases are kept (a finished case is not repeated)
#   Rscript tests.R 0           print the tables of the results
#
# Each case has SERIES = 1,000 meta-analyses, and ten times as many where the p-values of all
# of them can be calculated together: the largest p-value over all heterogeneities (aw_meta()
# with fewer than ten studies, and for moderators that are the same for all effects of a
# study) and the usual methods beside it. The simulated distribution of this test depends only
# on the sizes of the studies, so it is drawn once per case. The first series of each case are
# also analysed with the package's own functions: the script stops if a p-value differs.
library(arwad)
R <- as.integer(Sys.getenv("SERIES", "1000"))
dir <- Sys.getenv("RESULTS", "results")
dir.create(dir, showWarnings = FALSE)
args <- commandArgs(TRUE)
part <- suppressWarnings(as.integer(c(args[!grepl("[.]R$", args)], NA)[1L]))
parts <- as.integer(Sys.getenv("PARTS", "1"))

sizes <- list("one large" = function(k) c(0.1, rep(1, k - 1)), "half large" = function(k) rep(c(0.1, 1), length.out = k),
              spread = function(k) exp(seq(-2, 2, length.out = k)), "very unequal" = function(k) c(0.01, exp(seq(-1, 1, length.out = k - 1))))
typical <- function(v) { w <- 1 / v; (length(v) - 1) / (sum(w) - sum(w^2) / sum(w)) }
make <- function(y, v, id = NULL, x = NULL, size = v) arwad:::aw_meta_data(y, v, NULL, id, NULL, size, if (!is.null(x)) reformulate(names(x)), if (is.null(x)) data.frame(y) else x, NULL, 0.6)
share <- function(p) 100 * mean(p < 0.05, na.rm = TRUE)
# Many data sets with the variances v and the heterogeneity tau2, in columns.
series <- function(n, v, tau2) matrix(rnorm(n * length(v)), length(v)) * sqrt(v + tau2)

# The p-values of the usual methods for coefficient j of all data sets in the columns of Y.
usual <- function(Y, v, X, j) {
  p <- ncol(X); r <- arwad:::aw_meta_run(Y, v, X); f <- arwad:::aw_meta_run(Y, v, X, tau2 = arwad:::aw_meta_dl(Y, v, X)); at <- (j - 1L) * p + j
  se <- sqrt(r$scale * r$C[, at])
  list(dl = 2 * pnorm(-abs(f$b[, j]) / sqrt(f$C[, at])), reml = 2 * pnorm(-abs(r$b[, j]) / sqrt(r$C[, at])), hk = 2 * pt(-abs(r$b[, j]) / se, length(v) - p), half = qt(0.975, length(v) - p) * se)
}
# The p-values and the half widths of the limits of aw_meta() for coefficient j of all data
# sets in the columns of Y: aw_meta_worst() for all of them at once.
ours <- function(Y, d, j) {
  L <- diag(ncol(d$X))[, j, drop = FALSE]
  s <- arwad:::aw_meta_draws(d$v, d$X, L, ways = d$ways)
  t <- arwad:::aw_meta_t(Y, d$v, d$X, L)
  if (is.null(s$draws)) return(list(p = 2 * pt(-abs(t$t[, 1L]), s$df), half = qt(0.975, s$df) * t$se[, 1L]))
  Q <- t(vapply(seq_len(ncol(s$ways$true)), function(w) { sd <- sqrt(s$ways$true[, w]); colSums(.lm.fit(s$X / sd, Y / sd)$residuals^2) }, numeric(ncol(Y))))
  known <- function(p) ifelse(is.na(p), 1, p)
  fits <- pmin(2 * pmin(known(pchisq(Q, s$df, lower.tail = FALSE)[s$ways$up, ]), known(pchisq(Q, s$df)[s$ways$down, ])), 1)
  own <- t(vapply(s$draws, function(d) (1 + length(d$t) - findInterval(abs(t$t[, 1L]) * (1 - 1e-10), sort(d$t), left.open = TRUE)) / (1 + length(d$t)), numeric(ncol(Y))))
  limit <- vapply(s$draws, function(d) arwad:::aw_its_limit(d$t[, 1L], 1 - 0.98 * 0.05), 0)
  out <- list(p = pmin(1, apply(pmin(fits / 0.02, own / 0.98), 2L, max)), half = apply(ifelse(fits >= 0.02 * 0.05, limit, 0), 2L, max) * t$se[, 1L])
  for (i in 1:5) { w <- arwad:::aw_meta_worst(s, Y[, i]); stopifnot(abs(w$p(t$t[i, 1L]) - out$p[i]) < 1e-12, abs(w$limit() * t$se[i, 1L] - out$half[i]) < 1e-9 * out$half[i]) }
  out
}
# The p-values of aw_meta() itself for the data d: exact with all combinations of signs, else
# with other random numbers.
same <- function(d, p, get, exact) {
  a <- aw_meta(data.frame(effect = d$y, variance = d$v, d$X), if (ncol(d$X) > 1L) reformulate(paste0("X", 2:ncol(d$X))), study = if (!is.null(d$several)) d$study, checks = FALSE)
  if (max(abs(get(a) - p)) > if (exact) 1e-9 else 0.07) stop("aw_meta() gives ", paste(get(a), collapse = " "), ", the simulation ", paste(p, collapse = " "), call. = FALSE)
}
mean.p <- function(a) a$estimates$p.value
# From ten studies on: the test of the mean by signs for the effects y, with limits if asked for.
signs <- function(d, S) function(y, limits = FALSE) {
  d$y <- y; f <- arwad:::aw_meta_fit(d)
  r <- arwad:::aw_meta_invert(function(mean) arwad:::aw_meta_flip(d, S, mean), f$b[1L], sqrt(max(1, f$scale[1L]) * f$C[1L]), limits = limits)
  c(r[["p.value"]], if (limits) c(r[["lower"]], r[["upper"]]))
}

cases <- list()
add <- function(part, name, run) cases[[length(cases) + 1L]] <<- list(part = part, name = name, run = run)

# ---- 1. The mean effect, one effect per study ----------------------------------------------------
for (k in c(3, 5, 8, 10, 20)) for (s in names(sizes)) for (ratio in c(0, 1, 5)) local({
  k <- k; s <- s; ratio <- ratio
  add("mean", sprintf("%2d studies, %s, tau2 %s", k, s, ratio), function() {
    v <- sizes[[s]](k); tau2 <- ratio * typical(v); d <- make(rnorm(k), v); few <- k < 10
    Y <- series(10L * R, v, tau2); u <- usual(Y, v, d$X, 1L); r <- arwad:::aw_meta_run(Y, v, d$X)
    if (few) { o <- ours(Y, d, 1L); p <- o$p; limits <- rbind(r$b[, 1L] - o$half, r$b[, 1L] + o$half) }
    else { test <- signs(d, arwad:::aw_meta_signs(k, 1999L)); o <- vapply(seq_len(R), function(i) test(Y[, i], TRUE), numeric(3)); p <- o[1L, ]; limits <- o[-1L, ] }
    d$y <- Y[, 1L]; same(d, p[1L], mean.p, k == 10)
    # The effect in a new study. The range for it always includes the limits of the mean; how often is it wider for that?
    i <- seq_len(R); new <- rnorm(R) * sqrt(tau2)
    n <- vapply(i, function(i) { d$y <- Y[, i]; arwad:::aw_meta_new(d, NULL, NULL, 1, 0.95) }, numeric(2))
    c("DL, normal" = share(u$dl), "Hartung-Knapp" = share(u$hk), aw_meta = share(p), "width / HK" = median((limits[2L, i] - limits[1L, i]) / (2 * u$half[i])),
      "new study, usual" = 100 * mean(abs(r$b[i, 1L] - new) > qt(0.975, max(1, k - 2)) * sqrt(r$tau2[i] + r$C[i, 1L])),
      "new study, aw_meta" = 100 * mean(pmin(n[1L, ], limits[1L, i]) > new | pmax(n[2L, ], limits[2L, i]) < new), "wider for the mean" = 100 * mean(limits[1L, i] < n[1L, ] | limits[2L, i] > n[2L, ]))
  })
})

# ---- 2. Several effects per study ------------------------------------------------------------------
# The effects in the study `id`, whose sampling errors have the correlation rho, as columns.
effects <- function(k, s, h, rho = 0.5) {
  id <- rep(seq_len(k), rep(c(1, 2, 6, 3, 1), length.out = k)); v <- sizes[[s]](k)[id]; s2 <- typical(sizes[[s]](k)); n <- length(id)
  of <- function(sd, m) matrix(rnorm(m * k, 0, sd), k)[id, , drop = FALSE]
  list(id = id, v = v, draw = function(m) sqrt(v) * (of(sqrt(rho), m) + matrix(rnorm(m * n, 0, sqrt(1 - rho)), n)) + of(sqrt(h[1] * s2), m) + matrix(rnorm(m * n, 0, sqrt(h[2] * s2)), n))
}
# The matrix that turns the effects into the averages of the studies.
averages <- function(d) vapply(seq_len(d$n), function(i) { d$y <- as.numeric(seq_len(d$n) == i); arwad:::aw_meta_average(d)$y }, numeric(d$K))
normal <- function(f, j) 2 * pnorm(-abs(f$b[j]) / sqrt(f$C[(j - 1L) * ncol(f$b) + j]))
for (k in c(5, 10, 20)) for (s in c("half large", "spread")) for (rho in c(0.2, 0.8)) for (h in list(c(0, 0), c(1, 0), c(1, 1))) local({
  k <- k; s <- s; rho <- rho; h <- h
  add("several effects", sprintf("%2d studies, %s, correlation %s, tau2 %s + %s", k, s, rho, h[1], h[2]), function() {
    e <- effects(k, s, h, rho); d <- make(e$v, e$v, e$id); few <- k < 10; Y <- e$draw(if (few) 10L * R else R)
    p <- if (few) ours(averages(d) %*% Y, arwad:::aw_meta_average(d), 1L)$p else apply(Y, 2L, signs(d, arwad:::aw_meta_signs(k, 1999L)))
    d$y <- Y[, 1L]; same(d, p[1L], mean.p, k == 10)
    r <- vapply(seq_len(R), function(i) { d$y <- Y[, i]; f <- arwad:::aw_meta_fit(d); c(normal(f, 1L), 2 * pt(-abs(f$b[1] / f$se[1]), k - 1)) }, numeric(2))
    c("as independent" = share(usual(Y, e$v, d$X, 1L)$hk), "3 levels, normal" = share(r[1, ]), "robust t" = share(r[2, ]), aw_meta = share(p))
  })
})

# ---- 3. Moderators -----------------------------------------------------------------------------------
moderators <- list(number = function(k) seq(-1, 1, length.out = k)[(seq_len(k) * 7) %% k + 1], "two groups" = function(k) rep(c(0, 0, 1, 1), length.out = k), "2 in one group" = function(k) c(1, 1, rep(0, k - 2)))
second.p <- function(a) a$estimates$p.value[2L]
for (k in c(8, 12, 25)) for (s in c("half large", "spread")) for (x in names(moderators)) for (ratio in c(0, 1, 5)) local({
  k <- k; s <- s; x <- x; ratio <- ratio
  add("moderator", sprintf("%2d studies, %s, %s, tau2 %s", k, s, x, ratio), function() {
    v <- sizes[[s]](k); tau2 <- ratio * typical(v); d <- make(rnorm(k), v, x = data.frame(x = moderators[[x]](k))); S <- arwad:::aw_meta_signs(k, 999L)
    Y <- series(10L * R, v, tau2); u <- usual(Y, v, d$X, 2L); o <- ours(Y, d, 2L)
    d$y <- Y[, 1L]; same(d, o$p[1L], second.p, FALSE)
    flipped <- vapply(seq_len(R), function(i) { d$y <- Y[, i]; arwad:::aw_meta_wild(d, arwad:::aw_meta_run(d$y, v, d$X)$tau2, 0, S, list(2L))$out[[1]]$p }, 0)
    c(normal = share(u$reml), "Hartung-Knapp" = share(u$hk), "signs flipped" = share(flipped), aw_meta = share(o$p), "width / HK" = median(o$half / u$half))
  })
})

# Studies with several effects. For the coefficients in `sets`: the p-values of three usual
# tests, of the signs alone, and of aw_meta() for moderators that differ within the studies.
others <- function(d, S, sets) {
  f <- arwad:::aw_meta_fit(d); p <- ncol(d$X); one <- lengths(sets) == 1L; j <- unlist(sets[one]); none <- rep(NA, sum(!one))
  w <- arwad:::aw_meta_wild(d, f$tau2[1], f$omega2[1], S, sets, robust = FALSE); few <- arwad:::aw_meta_robust(d, f$tau2[1], f$omega2[1], diag(p)[, 2:p, drop = FALSE], any(!one))
  t <- vapply(which(one), function(i) w$b[sets[[i]]] / (w$out[[i]]$se * w$factor), 0)
  cr2 <- 2 * pt(-abs(w$b[j]) / few$se[j - 1L], few$df[j - 1L]); flipped <- vapply(w$out, `[[`, 0, "p")
  cbind(normal = c(vapply(j, normal, 0, f = f), none), "robust t" = c(2 * pt(-abs(t), d$K - p), none), "robust CR2" = c(cr2, if (any(!one)) few$p.joint), "signs flipped" = flipped,
        aw_meta = pmax(flipped, c(cr2, if (any(!one)) few$p.joint), na.rm = TRUE))
}
# The same moderator for all effects of a study.
for (k in c(6, 10, 20)) for (s in c("half large", "spread")) for (x in names(moderators)) for (h in list(c(0, 0), c(1, 1), c(3, 0))) local({
  k <- k; s <- s; x <- x; h <- h
  add("moderator, several effects", sprintf("%2d studies, %s, %s, tau2 %s + %s", k, s, x, h[1], h[2]), function() {
    e <- effects(k, s, h); d <- make(e$v, e$v, e$id, data.frame(x = moderators[[x]](k)[e$id])); S <- arwad:::aw_meta_signs(k, 999L)
    Y <- e$draw(10L * R); p <- ours(averages(d) %*% Y, arwad:::aw_meta_average(d), 2L)$p
    d$y <- Y[, 1L]; same(d, p[1L], second.p, FALSE)
    r <- vapply(seq_len(R), function(i) { d$y <- Y[, i]; others(d, S, list(2L))[1:4] }, numeric(4))
    c(normal = share(r[1, ]), "robust t" = share(r[2, ]), "robust CR2" = share(r[3, ]), "signs flipped" = share(r[4, ]), aw_meta = share(p))
  })
})
# A moderator z that differs within the studies, alone and beside one that does not (x).
for (k in c(6, 10, 20)) for (s in c("half large", "spread")) for (z in c("alternates", "number", "in 3 studies")) for (h in list(c(0, 0), c(1, 1), c(3, 0), c(0, 3))) local({
  k <- k; s <- s; z <- z; h <- h
  add("moderators within studies", sprintf("%2d studies, %s, z %s, tau2 %s + %s", k, s, z, h[1], h[2]), function() {
    e <- effects(k, s, h); at <- ave(e$id, e$id, FUN = seq_along); x <- data.frame(x = moderators[["two groups"]](k)[e$id], z = switch(z, alternates = at %% 2, number = rnorm(length(at)), "in 3 studies" = as.numeric(e$id %in% 2:4 & at %% 2 == 0)))
    d1 <- make(e$v, e$v, e$id, x["z"]); d2 <- make(e$v, e$v, e$id, x); S <- arwad:::aw_meta_signs(k, 999L); Y <- e$draw(R)
    r <- vapply(seq_len(R), function(i) {
      d1$y <- d2$y <- Y[, i]; p <- rbind(others(d1, S, list(2L)), others(d2, S, list(2L, 3L, 2:3)))
      if (i <= 3L) { same(d1, p[1L, 5L], second.p, k < 14); same(d2, p[2:4, 5L], function(a) c(a$estimates$p.value[2:3], a$joint$p.value), k < 14) }
      p
    }, matrix(0, 4L, 5L))
    out <- apply(r, 1:2, share)
    dimnames(out) <- list(c("z alone", "x beside z", "z beside x", "x and z"), c("normal", "robust t", "robust CR2", "signs flipped", "aw_meta"))
    out
  })
})

# ---- 4. Effects from data: the sampling variances are estimated, too -----------------------------------
draw <- list(
  SMD = function(k, tau, mean) { n <- round(exp(seq(log(8), log(80), length.out = k))); d <- rnorm(k, mean, tau); s <- vapply(seq_len(k), function(i) { a <- rnorm(n[i], d[i]); b <- rnorm(n[i]); c(mean(a), sd(a), mean(b), sd(b)) }, numeric(4)); aw_effect("SMD", s[1, ], s[2, ], n, s[3, ], s[4, ], n) },
  OR = function(k, tau, mean) { n <- round(exp(seq(log(20), log(300), length.out = k))); p <- seq(0.05, 0.3, length.out = k)[(seq_len(k) * 3) %% k + 1]; q <- plogis(qlogis(p) + rnorm(k, mean, tau)); aw_effect("OR", rbinom(k, n, q), n, rbinom(k, n, p), n) },
  ZCOR = function(k, tau, mean) { n <- round(exp(seq(log(15), log(200), length.out = k))); r <- tanh(rnorm(k, mean, tau)); s <- vapply(seq_len(k), function(i) { a <- rnorm(n[i]); cor(a, r[i] * a + sqrt(1 - r[i]^2) * rnorm(n[i])) }, 0); aw_effect("ZCOR", s, n) })
for (k in c(5, 10, 20)) for (m in names(draw)) for (tau in c(0, 0.3)) for (mean in c(0, 0.8)) local({
  k <- k; m <- m; tau <- tau; mean <- mean
  add("from data", sprintf("%2d studies, %s, tau %s, mean %s", k, m, tau, mean), function() {
    S <- if (k >= 10) arwad:::aw_meta_signs(k, 1999L); one <- matrix(1)
    r <- vapply(seq_len(R), function(i) {
      z <- draw[[m]](k, tau, mean); d <- make(z$effect, z$variance, size = z$size); e <- d; e$y <- d$y - mean; u <- usual(e$y, e$v, e$X, 1L)
      p <- if (k >= 10) signs(e, S)(e$y) else arwad:::aw_meta_worst(arwad:::aw_meta_draws(e$v, e$X, one, y = e$y), e$y)$p(arwad:::aw_meta_t(e$y, e$v, e$X, one)$t[1L])
      # The true mean, and an asymmetric funnel, which is not there.
      s <- if (k >= 10 && i <= R %/% 2L) c(usual(d$y, d$v, cbind(1, sqrt(d$v)), 2L)$reml, arwad:::aw_meta_small(d, 0.95, 499L)$p.value) else c(NA, NA)
      c(u$dl, u$hk, p, s)
    }, numeric(5))
    c("DL, normal" = share(r[1, ]), "Hartung-Knapp" = share(r[2, ]), aw_meta = share(r[3, ]), "Egger" = share(r[4, ]), "aw_meta, small studies" = share(r[5, ]))
  })
})

file <- function(i) file.path(dir, sprintf("%03d.rds", i))
if (is.na(part) || part > 0L) {
  mine <- if (is.na(part)) seq_along(cases) else seq_along(cases)[(seq_along(cases) - 1L) %% parts == part - 1L]
  for (i in mine) if (!file.exists(file(i))) {
    set.seed(1000 + i)
    r <- cases[[i]]$run()
    saveRDS(r, file(i))
    name <- if (is.matrix(r)) outer(row.names(r), colnames(r), paste, sep = ": ") else names(r)
    cat(format(Sys.time(), "%H:%M:%S"), cases[[i]]$part, "|", cases[[i]]$name, "|", paste(name, round(r, 1), collapse = ", "), "\n")
  }
}
if (is.na(part) || part == 0L) {
  options(width = 150)
  cat("False findings at 5% (%)\n")
  for (p in unique(vapply(cases, `[[`, "", "part"))) {
    i <- Filter(function(i) cases[[i]]$part == p && file.exists(file(i)), seq_along(cases))
    if (!length(i)) next
    tab <- do.call(rbind, lapply(i, function(i) {
      r <- readRDS(file(i))
      if (is.matrix(r)) structure(r, dimnames = list(paste(cases[[i]]$name, row.names(r), sep = ": "), colnames(r))) else matrix(r, 1L, dimnames = list(cases[[i]]$name, names(r)))
    }))
    cat("\n", p, "\n", sep = "")
    print(round(tab, 1))
    cat("largest: ", paste(colnames(tab), round(apply(tab, 2, max, na.rm = TRUE), 1), collapse = ", "), "\n", sep = "")
  }
}
