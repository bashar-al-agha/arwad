# Two PLS-SEM models compared with CVPAT: does the test see the models or the random folds?
# "Separate": the second model gets folds of its own, as in seminrExtras. "Same": both models
# predict each case from the same training cases (same_folds = TRUE in aw_assess_cvpat_compare()).
# Run from the repository root: Rscript research/cvpat/folds.R > research/cvpat/folds.log
suppressPackageStartupMessages(library(seminr))
library(arwad)
cat(R.version.string, "  seminr", format(packageVersion("seminr")), "\n\n")
cores <- if (.Platform$OS.type == "windows") 1L else parallel::detectCores()
# mclapply() gives an error back as a result; here it ends the run.
each <- function(x, f) {
  r <- suppressWarnings(parallel::mclapply(x, f, mc.cores = cores))
  failed <- vapply(r, function(a) is.null(a) || inherits(a, "try-error"), TRUE)
  if (any(failed)) stop(sum(failed), " of ", length(r), " parts failed, the first with: ", r[[which(failed)[1L]]])
  do.call(rbind, r)
}
fit <- function(...) {
  capture.output(m <- suppressMessages(estimate_pls(...)))
  m
}

# Surveys with four concepts, three questions each, and the models.
block <- function(name, key) composite(name, multi_items(key, 1:3))
with_both <- constructs(block("X1", "a"), block("X2", "b"), block("M", "m"), block("Y", "y"))
with_x1 <- constructs(block("X1", "a"), block("M", "m"), block("Y", "y"))
with_x2 <- constructs(block("X2", "b"), block("M", "m"), block("Y", "y"))
small <- relationships(paths(from = "X1", to = c("M", "Y")), paths(from = "M", to = "Y"))
large <- relationships(paths(from = "X1", to = c("M", "Y")), paths(from = c("M", "X2"), to = "Y"))
chain1 <- relationships(paths(from = "X1", to = "M"), paths(from = "M", to = "Y"))
chain2 <- relationships(paths(from = "X2", to = "M"), paths(from = "M", to = "Y"))
# b is the path from X2 to Y; NA: X1 and X2 are equally good predictors of M.
survey <- function(n, b) {
  x1 <- rnorm(n)
  x2 <- 0.3 * x1 + sqrt(1 - 0.3^2) * rnorm(n)
  if (is.na(b)) {
    m <- 0.35 * x1 + 0.35 * x2 + 0.8 * rnorm(n)
    y <- 0.5 * m + 0.85 * rnorm(n)
  } else {
    m <- 0.5 * x1 + sqrt(1 - 0.5^2) * rnorm(n)
    y <- 0.4 * m + 0.2 * x1 + b * x2 + 0.85 * rnorm(n)
  }
  d <- data.frame(lapply(list(a = x1, b = x2, m = m, y = y), function(f) replicate(3, 0.8 * f + 0.6 * rnorm(n))))
  setNames(d, paste0(rep(c("a", "b", "m", "y"), each = 3), 1:3))
}

losses <- function(m, reps) arwad:::aw_cvpat_native_losses(m, predict_DA, 10L, reps, 1L, need_lm = FALSE)$LP[, "Overall"]
# t and p as the function calculates them, from 1,000 bootstrap resamples; 0 where nothing differs.
test <- function(d) if (all(d == 0)) c(0, 1) else arwad:::aw_cvpat_slot(d, 1000L, "two.sided")

# 1. A model and itself.
cat("1. A model compared with itself, 10 folds: how often is p < 0.05?\n")
cat("     n  repetitions  surveys   separate folds   variance of t   same folds\n")
for (k in list(c(50, 1), c(100, 1), c(250, 1), c(500, 1), c(100, 10), c(250, 10))) {
  n <- k[1L]
  reps <- k[2L]
  N <- if (reps == 1) 2000L else 400L
  r <- each(seq_len(N), function(i) {
    set.seed(1e6 * reps + 1e4 * n + i)
    model <- fit(survey(n, 0), with_x1, small)
    start <- .Random.seed
    first <- losses(model, reps)
    other <- losses(model, reps)
    assign(".Random.seed", start, envir = globalenv())
    again <- losses(model, reps)
    c(test(other - first), any(again != first))
  })
  cat(sprintf("   %3d  %11d  %7d  %14.1f%%  %14.2f  %11s\n", n, reps, N, 100 * mean(r[, 2L] < 0.05), var(r[, 1L]),
              if (any(r[, 3L] != 0)) "different" else "0 always"))
}

# 2. Two models, and two seeds for the same survey.
cat("\n2. Two models: how often is the second one significantly better or worse, and how often does another seed change that?\n")
cat("   Useless: the second model has one more path, which is 0 in truth; it predicts a little worse.\n")
cat("   Useful: one more path, which is 0.25 in truth. Rivals: two models that are equally good in truth.\n")
cat("                                            separate folds                  same folds\n")
cat("   models     n  repetitions  surveys   better   worse  other seed   better   worse  other seed\n")
verdict <- function(x) if (x[2L] < 0.05) sign(x[1L]) else 0
for (reps in c(1, 10)) for (what in c("useless", "useful", "rivals")) for (n in c(100, 250)) {
  N <- if (reps == 1) 1000L else 200L
  b <- c(useless = 0, useful = 0.25, rivals = NA)[[what]]
  r <- each(seq_len(N), function(i) {
    set.seed(2e7 + 1e6 * reps + 1e4 * n + i)
    d <- survey(n, b)
    one <- fit(d, with_x1, if (is.na(b)) chain1 else small)
    two <- if (is.na(b)) fit(d, with_x2, chain2) else fit(d, with_both, large)
    unlist(lapply(1:2, function(seed) {
      start <- .Random.seed
      first <- losses(one, reps)
      separate <- losses(two, reps)
      end <- .Random.seed
      assign(".Random.seed", start, envir = globalenv())
      same <- losses(two, reps)
      assign(".Random.seed", end, envir = globalenv())
      c(verdict(test(separate - first)), verdict(test(same - first)))
    }))
  })
  share <- function(x) 100 * mean(x)
  cat(sprintf("   %-7s  %3d  %11d  %7d  %6.1f%%  %5.1f%%  %9.1f%%  %6.1f%%  %5.1f%%  %9.1f%%\n", what, n, reps, N,
              share(r[, 1L] < 0), share(r[, 1L] > 0), share(r[, 1L] != r[, 3L]),
              share(r[, 2L] < 0), share(r[, 2L] > 0), share(r[, 2L] != r[, 4L])))
}

# 3. The survey that comes with seminr.
cat("\n3. The mobi data of seminr, 250 cases: two models, 10 folds, one repetition, 200 seeds\n")
mm <- constructs(composite("Image", multi_items("IMAG", 1:5)), composite("Expectation", multi_items("CUEX", 1:3)),
                 composite("Value", multi_items("PERV", 1:2)), composite("Satisfaction", multi_items("CUSA", 1:3)))
without <- fit(mobi, mm, relationships(paths(from = "Image", to = c("Value", "Satisfaction")), paths(from = "Value", to = "Satisfaction")))
with <- fit(mobi, mm, relationships(paths(from = c("Image", "Expectation"), to = c("Value", "Satisfaction")), paths(from = "Value", to = "Satisfaction")))
for (same in c(FALSE, TRUE)) {
  r <- each(1:200, function(s) unclass(aw_assess_cvpat_compare(without, with, nboot = 1000, seed = s, noFolds = 10, same_folds = same))["Overall", 3:5])
  cat(sprintf("   %-8s folds: difference %.3f to %.3f (standard deviation %.4f), p from %.2f to %.2f\n", if (same) "same" else "separate",
              min(r[, 1L]), max(r[, 1L]), sd(r[, 1L]), min(r[, 3L]), max(r[, 3L])))
}
