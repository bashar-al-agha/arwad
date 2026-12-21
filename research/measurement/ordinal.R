# REAL. Descriptive ordinal CFA comparison on the same cases and all
# admissible subsets of the BFI example. Never select a model by its result.
library(arwad)
stopifnot(requireNamespace("psych", quietly = TRUE), requireNamespace("lavaan", quietly = TRUE))
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1L] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
utils::data("bfi", package = "psych", envir = environment())
blocks <- list(agree = paste0("A", 1:5), conscientious = paste0("C", 1:5))
d <- bfi[unlist(blocks)]
d <- d[stats::complete.cases(d), ]
rev_key <- c("A1", "C4", "C5")
d[rev_key] <- 7 - d[rev_key]
audit <- aw_measurement_robustness(d, blocks, 0.60, 0.20, "bounded", 2, bounds = c(1, 6))
compare <- function(i) {
  row <- audit$scenarios[i, ]
  remove <- row$omitted[[1L]]
  keep <- lapply(blocks, setdiff, y = remove)
  model <- paste(names(keep), "=~", vapply(keep, paste, character(1), collapse = " + "),
                 collapse = "\n")
  use <- unlist(keep, use.names = FALSE)
  warnings <- character()
  ans <- data.frame(id = i, dropped = row$dropped, omitted = paste(remove, collapse = "|"),
                    observed_r = row$directed_r, score_limit = row$lower,
                    converged = FALSE, admissible = FALSE, factor_r = NA_real_,
                    srmr = NA_real_, issue = "")
  tryCatch(withCallingHandlers({
    fit <- lavaan::cfa(model, data = d[use], ordered = use, estimator = "WLSMV",
                       std.lv = TRUE)
    ans$converged <- isTRUE(lavaan::lavInspect(fit, "converged"))
    if (ans$converged) {
      ans$admissible <- isTRUE(lavaan::lavInspect(fit, "post.check"))
      if (ans$admissible) {
        ans$factor_r <- lavaan::lavInspect(fit, "cor.lv")[1L, 2L]
        ans$srmr <- unname(lavaan::fitMeasures(fit, "srmr"))
      }
    }
    ans$issue <- paste(unique(warnings), collapse = " | ")
    ans
  }, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    ans$issue <- paste(c(warnings, conditionMessage(e)), collapse = " | ")
    ans
  })
}
results <- do.call(rbind, lapply(seq_len(nrow(audit$scenarios)), compare))
utils::write.csv(results, file.path(out, "REAL_bfi_ordinal.csv"), row.names = FALSE)
cat("Complete cases", nrow(d), "models", nrow(results), "converged", sum(results$converged),
    "admissible", sum(results$admissible), "issues", sum(nzchar(results$issue)), "\n")
print(results[audit$frontier$weakest, ], row.names = FALSE)
print(summary(results[c("observed_r", "factor_r", "srmr")]))
cat("lavaan", as.character(packageVersion("lavaan")), "\n")
