# REAL. Descriptive projection with arbitrary ordering of concurrent measures.
# Neither the data nor the ordering identifies a causal mechanism.
library(arwad)
stopifnot(requireNamespace("psych", quietly = TRUE), requireNamespace("lavaan", quietly = TRUE))
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1L] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
utils::data("bfi", package = "psych", envir = environment())
blocks <- list(X = paste0("A", 1:5), M = paste0("E", 1:5), Y = paste0("C", 1:5))
raw <- bfi[unlist(blocks)]
d <- raw[stats::complete.cases(raw), ]
reverse <- c("A1", "E1", "E2", "C4", "C5")
d[reverse] <- 7 - d[reverse]
cat("BFI rows", nrow(raw), "complete", nrow(d), "\n")
# Reference points use the same rows. Different measurement assumptions
# mean there is no equality test against these two descriptive estimates.
project <- function(s) {
  beta <- solve(s[1:2, 1:2], s[1:2, 3])
  c(s[1, 2], beta[2], beta[1], s[1, 2] * beta[2], s[1, 3])
}
scores <- sapply(blocks, function(items) rowMeans(d[items]))
score_ref <- project(cor(scores))
syntax <- paste(names(blocks), "=~", vapply(blocks, paste, "", collapse = " + "),
                collapse = "\n")
fit <- lavaan::cfa(syntax, data = d, ordered = names(d), estimator = "WLSMV", std.lv = TRUE)
stopifnot(isTRUE(lavaan::lavInspect(fit, "converged")),
          isTRUE(lavaan::lavInspect(fit, "post.check")))
factors <- lavaan::lavInspect(fit, "cor.lv")[names(blocks), names(blocks)]
factor_ref <- project(factors)
results <- lapply(c(0, 0.02), function(delta) {
  model <- aw_path_robustness(d, blocks, "bounded", max_invalid = 2,
                              error_cor = delta, bounds = c(1, 6))
  tab <- model$intervals
  subset_names <- function(id) {
    if (is.na(id)) NA_character_ else paste(model$candidates$invalid[[id]], collapse = "|")
  }
  data.frame(n = nrow(d), residual_cap = delta, tab,
             score_point = unname(score_ref), ordinal_factor_point = unname(factor_ref),
             lower_omits = vapply(tab$lower_id, subset_names, ""),
             upper_omits = vapply(tab$upper_id, subset_names, ""))
})
result <- do.call(rbind, results)
utils::write.csv(result, file.path(out, "REAL_path.csv"), row.names = FALSE)
print(result[result$effect == "indirect", ], row.names = FALSE)
cat("Signs\n")
print(table(result$effect, result$sign))
cat("psych", as.character(packageVersion("psych")), "lavaan", as.character(packageVersion("lavaan")), "\n")
