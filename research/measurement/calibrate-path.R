# SIMULATED. Exercise the installed public interface on raw rows in every run.
library(arwad)
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1L] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(67115)
blocks <- list(X = paste0("X", 1:3), M = paste0("M", 1:3), Y = paste0("Y", 1:3))
n <- 1000L
reps <- 100L
a <- 0.5
direct <- 0.2
items <- function(x) {
  sapply(c(0.87, 0.90, 0.92), function(lambda) {
    lambda * x + sqrt(1 - lambda^2) * rnorm(n)
  })
}
cell <- function(b, invalid, label) {
  truth <- c(first = a, mediator = b, direct = direct, indirect = a * b, total = direct + a * b)
  rows <- lapply(seq_len(reps), function(i) {
    x <- rnorm(n)
    m <- a * x + sqrt(1 - a^2) * rnorm(n)
    y <- direct * x + b * m + sqrt(1 - direct^2 - b^2 - 2 * a * b * direct) * rnorm(n)
    d <- as.data.frame(cbind(items(x), items(m), items(y)))
    names(d) <- unlist(blocks, use.names = FALSE)
    if (invalid) d$M3 <- 0.7 * m + 0.3 * y + 0.35 * rnorm(n)
    fit <- aw_path_robustness(d, blocks, "gaussian", max_invalid = 1L)
    intervals <- fit$intervals
    do.call(rbind, lapply(0:1, function(k) {
      z <- intervals[intervals$budget == k, ]
      stopifnot(identical(z$effect, names(truth)))
      ind <- z[z$effect == "indirect", ]
      determinate <- !anyNA(z$lower)
      cover <- determinate && all(z$lower <= truth & z$upper >= truth)
      data.frame(design = label, draw = i, budget = k, truth = a * b,
                 covers_design = k >= as.integer(invalid), determinate = determinate,
                 joint_coverage = cover, indirect_sign = ind$sign,
                 lower = ind$lower, upper = ind$upper)
    }))
  })
  ans <- do.call(rbind, rows)
  cat(label, "completed", reps, "fits\n")
  flush.console()
  ans
}
runs <- rbind(cell(0, FALSE, "null_clean"), cell(0, TRUE, "null_contaminated"),
              cell(0.60, FALSE, "positive_clean"), cell(0.60, TRUE, "positive_contaminated"),
              cell(-0.60, TRUE, "negative_contaminated"))
summary_rows <- lapply(split(runs, list(runs$design, runs$budget)), function(z) {
  stated <- z$indirect_sign %in% c("positive", "negative")
  correct <- (z$indirect_sign == "positive" & z$truth > 0) |
    (z$indirect_sign == "negative" & z$truth < 0)
  wrong <- sum(stated & !correct)
  ci <- binom.test(wrong, nrow(z))$conf.int
  data.frame(design = z$design[1L], n = n, budget = z$budget[1L],
             truth = z$truth[1L], covers_design = z$covers_design[1L],
             draws = nrow(z), joint_coverage = sum(z$joint_coverage),
             indeterminate = sum(!z$determinate), correct_sign = sum(correct),
             wrong_sign = wrong, wrong_lo95 = ci[1L], wrong_hi95 = ci[2L],
             unresolved = sum(z$indirect_sign == "unresolved"),
             unbounded = sum(z$indirect_sign == "unbounded"))
})
result <- do.call(rbind, summary_rows)
stopifnot(all(with(result, indeterminate + correct_sign + wrong_sign + unresolved + unbounded == draws)))
utils::write.csv(result, file.path(out, "SIMULATED_path_calibration.csv"), row.names = FALSE)
utils::write.csv(runs, file.path(out, "SIMULATED_path_draws.csv"), row.names = FALSE)
print(result, row.names = FALSE)
