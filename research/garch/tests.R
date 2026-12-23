# How often do the tests of aw_garch() find an effect that is not there, and how often do
# its 95% limits contain the true value?
#
# Series of 500, 1,000 and 2,000 values from GARCH(1,1) models with innovations that are
# normal, Student's t with 5 degrees of freedom, or skewed (chi-squared with 4 degrees of
# freedom, standardised). "usual" compares estimate / robust standard error with 1.96;
# "ours" is the test of aw_garch(): simulated series of the model without the effect.
# With B simulated series for each of 1,000 series this would take days. Instead each
# series gets one, and all of them together give the critical value ("warp speed", Giacomini,
# Politis and White, 2013).
# Run from the repository root, in two parts that can run at the same time:
#   Rscript research/garch/tests.R 1; Rscript research/garch/tests.R 2; Rscript research/garch/tests.R
# The last call prints the tables. (PARTS=3 in the environment: three parts.)
suppressPackageStartupMessages(library(arwad))
if (!exists("aw_garch_boot")) for (f in c("aw_garch_boot", "aw_garch_model", "aw_garch_focus", "aw_garch_se", "aw_garch_size", "aw_garch_metric", "aw_garch_without", "aw_garch_spec", "aw_garch_at", "aw_garch_paths")) assign(f, getFromNamespace(f, "arwad"))
args <- commandArgs(TRUE)
part <- if (length(args)) args[length(args)] else "0"
R <- as.integer(Sys.getenv("SERIES", "1000"))
folder <- Sys.getenv("RESULTS", file.path(tempdir(check = TRUE), "..", "arwad-garch-tests"))
dir.create(folder, showWarnings = FALSE)

# The analyses: model, distribution of the likelihood, lambda, and where the dummy for the
# second half of the series enters. The true values of the second study are effects of a
# common size.
study <- list(
  gjr_n = list("gjr", "normal", "no", "", "asymmetry (GJR, normal likelihood)"),
  gjr_t = list("gjr", "t", "no", "", "asymmetry (GJR, likelihood of Student's t)"),
  egarch = list("egarch", "t", "no", "", "asymmetry (EGARCH, likelihood of Student's t)"),
  variance = list("garch", "normal", "no", "V", "a dummy in the variance"),
  risk = list("garch", "normal", "sd", "", "the volatility in the mean"),
  mean = list("garch", "normal", "no", "X", "a dummy in the mean"))
none <- function(n) matrix(0, n, 0)
innovations <- function(dist, k) matrix(switch(dist, normal = rnorm(k), t5 = rt(k, 5) / sqrt(5 / 3), skewed = (rchisq(k, 4) - 4) / sqrt(8)), ncol = R)

# Series of n values with the effect of the given kind, or without any.
series <- function(n, dist, kind) {
  half <- matrix(as.numeric(seq_len(n + 300L) > 300L + n / 2))
  x <- n + 300L
  Z <- innovations(dist, x * R)
  a <- function(model, inm = "no") aw_garch_spec(model, c(1, 1), c(0, 0), inm, "normal")
  g <- function(theta, spec, X = none(x), V = none(x)) aw_garch_paths(theta, Z, X, V, spec, aw_garch_at(spec, ncol(X), ncol(V)), 1)[-(1:300), ]
  switch(kind,
         none = g(c(0.05, 0.02, 0.08, 0.90), a("garch")),
         gjr = g(c(0.05, 0.02, 0.03, 0.10, 0.90), a("gjr")),
         egarch = g(c(0.05, 0, -0.08, 0.15, 0.97), a("egarch")),
         variance = g(c(0.05, 0.02, 0.5, 0.08, 0.90), a("garch"), V = half),
         risk = g(c(0.05, 0.10, 0.02, 0.08, 0.90), a("garch", "sd")),
         mean = g(c(0.05, 0.10, 0.02, 0.08, 0.90), a("garch"), X = half))
}

# Estimate and standard error of the effect, one t value from a series without the effect,
# one from a series of the estimated model; the same for the persistence, without the
# second; and whether the effect and the persistence are at an edge of the parameter
# space, where there is no standard error and the t values are differences.
one <- function(y, s) {
  n <- length(y)
  half <- matrix(as.numeric(seq_len(n) > n / 2), dimnames = list(NULL, "half"))
  spec <- aw_garch_spec(s[[1L]], c(1, 1), c(0, 0), s[[3L]], s[[2L]])
  tryCatch({
    m <- aw_garch_model(y, if (s[[4L]] == "X") half else none(n), if (s[[4L]] == "V") half else none(n), spec, searches = 2L)
    f <- aw_garch_focus(m$coef, spec, m$at, names(m$coef))
    se <- aw_garch_se(f$G, m$vcov$robust)
    metric <- aw_garch_metric(m)
    i <- length(m$coef) + 1L
    l <- length(f$value)
    edge <- aw_garch_size(m, "robust")$edge
    own <- aw_garch_boot(m, "robust", 1L, metric)
    null <- aw_garch_boot(m, "robust", 1L, metric, aw_garch_without(m, 1L, metric))
    c(f$value[i], se[i], null[1L, i], own[1L, i], m$persistence, se[l], own[1L, l], edge[i], edge[l])
  }, error = function(e) rep(NA_real_, 9L))
}

cases <- expand.grid(dist = c("normal", "t5", "skewed"), n = c(500L, 1000L, 2000L), stringsAsFactors = FALSE)
if (part != "0") {
  # The work in pieces of about equal size: long series take longer.
  jobs <- merge(cases, data.frame(kind = rep(c("none", "effect"), each = 6L), analysis = rep(names(study), 2L)))
  jobs <- jobs[order(-jobs$n, jobs$dist, jobs$kind, jobs$analysis), ]
  for (j in seq(as.integer(part), nrow(jobs), as.integer(Sys.getenv("PARTS", "2")))) {
    w <- jobs[j, ]
    file <- file.path(folder, sprintf("%s_%s_%d_%s_%d.rds", w$kind, w$analysis, w$n, w$dist, R))
    if (file.exists(file)) next
    set.seed(w$n + match(w$dist, c("normal", "t5", "skewed")) + 10L * (w$kind == "effect"))
    Y <- series(w$n, w$dist, if (w$kind == "none") "none" else sub("_.*", "", w$analysis))
    t0 <- proc.time()[[3L]]
    P <- vapply(seq_len(R), function(i) one(Y[, i], study[[w$analysis]]), numeric(9L))
    P[!is.finite(P)] <- NA
    saveRDS(P, file)
    cat(sprintf("%-7s %-9s %5d %-7s %5.0f s, missing %d\n", w$kind, w$analysis, w$n, w$dist, proc.time()[[3L]] - t0, sum(is.na(colSums(P)))))
  }
}

# ---- The tables ----------------------------------------------------------------------
if (part == "0") {
  limit <- getFromNamespace("aw_its_limit", "arwad")
  truth <- c(gjr_n = 0.10, gjr_t = 0.10, egarch = 0.08, variance = 0.5, risk = 0.10, mean = 0.10)
  dists <- c("normal", "t5", "skewed")
  sizes <- c(500L, 1000L, 2000L)
  pct <- function(v) if (is.null(v)) "" else sprintf("%.1f", 100 * mean(v, na.rm = TRUE))
  # The critical values of the absolute t: from series without the effect and from those of
  # the estimated model; and the limits of the effect as aw_garch() sets them.
  q95 <- function(t) if (any(!is.na(t))) limit(abs(t[!is.na(t)]), 0.95) else NA_real_
  ours <- function(P, true) {
    edge <- P[8L, ] == 1
    t <- ifelse(edge, 0, P[1L, ] / P[2L, ])
    zero <- q95(P[3L, !edge])
    crit <- q95(P[4L, !edge])
    near <- ifelse(abs(t) > zero, crit * abs(t) / (abs(t) - zero + crit), zero)
    d <- (P[1L, ] - true) / P[2L, ] * ifelse(t < 0, -1, 1)
    list(t = t, found = abs(t) > zero, outside = ifelse(edge, abs(P[1L, ] - true) > q95(P[4L, edge]), d > near | d < -crit))
  }
  show <- function(title, kind, columns) {
    what <- names(columns(NULL))
    cat("\n", title, "\n", sep = "")
    for (a in names(study)) {
      tab <- t(vapply(sizes, function(n) unlist(lapply(dists, function(d) {
        file <- file.path(folder, sprintf("%s_%s_%d_%s_%d.rds", kind, a, n, d, R))
        columns(if (file.exists(file)) readRDS(file), a, d)
      })), character(3L * length(what))))
      if (all(tab == "")) next
      dimnames(tab) <- list(paste(sizes, "values"), rep(what, 3L))
      cat("\n", study[[a]][[5L]], strrep(" ", max(1L, 46L - nchar(study[[a]][[5L]]))), "|", paste0(" ", format(dists, width = 8L * length(what) + 2L), collapse = "|"), "\n", sep = "")
      cat(format("", width = 46L), "|", rep(c(formatC(what, width = 8L), "   |"), 3L), "\n", sep = "")
      for (i in seq_along(sizes)) cat(format(paste0("  ", rownames(tab)[i]), width = 46L), "|", unlist(lapply(1:3, function(j) c(formatC(tab[i, seq_along(what) + (j - 1L) * length(what)], width = 8L), "   |"))), "\n", sep = "")
    }
  }
  show("Series without the effect: how often is one found at the 5% level, in percent?", "none", function(P, a, d) {
    if (is.null(P)) return(c(usual = "", ours = ""))
    o <- ours(P, 0)
    c(usual = pct(abs(o$t) > qnorm(0.975)), ours = pct(o$found))
  })
  show("Series with the effect: how often do the 95% limits miss the true value, and how often is the effect found by our test, in percent?", "effect", function(P, a, d) {
    if (is.null(P)) return(c(usual = "", ours = "", found = ""))
    o <- ours(P, truth[[a]])
    c(usual = pct(abs(P[1L, ] - truth[[a]]) > qnorm(0.975) * P[2L, ]), ours = pct(o$outside), found = pct(o$found))
  })
  show("The same series: how often do the 95% limits miss the persistence, and how often is it estimated as 1, in percent?", "effect", function(P, a, d) {
    if (is.null(P)) return(c(usual = "", ours = "", one = ""))
    # Falls have 32% of the squares of the skewed shocks.
    true <- if (a == "egarch") 0.97 else if (startsWith(a, "gjr") && d == "skewed") 0.93 + 0.1 * 0.3233 else 0.98
    edge <- P[9L, ] == 1
    miss <- abs(P[5L, ] - true)
    c(usual = pct(miss > qnorm(0.975) * P[6L, ]), ours = pct(miss > ifelse(edge, q95(P[7L, edge]), q95(P[7L, !edge]) * P[6L, ])), one = pct(edge))
  })
}
