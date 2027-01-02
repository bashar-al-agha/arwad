# Run from the repository root with Rscript research/verification/pairing-demo.R
# Toy counterexample with six fixed losses in hundredths. No models are fitted.
# These are exact bootstrap calculations for a mean, not CVPAT estimates.
source("r/R/cvpat-pair.R")

i <- 1:6
ids <- paste0("case-", i)
a <- 10 * i
b <- 11 * i
n <- length(i)
draws <- as.matrix(expand.grid(rep(list(i), n), KEEP.OUT.ATTRS = FALSE))
orders <- draws[apply(draws, 1L, anyDuplicated) == 0L, , drop = FALSE]
stopifnot(nrow(draws) == 46656L, nrow(orders) == 720L)

# One draw from the empirical gaps has variance mean((d - mean(d))^2).
# The mean of n independent draws has that variance divided by n.
exact_se <- function(d) sqrt(mean((d - mean(d))^2) / n) / 100
enumerated_se <- function(d) {
  totals <- rowSums(matrix(d[draws], nrow = nrow(draws)))
  sqrt(mean((totals - sum(d))^2)) / (100 * n)
}

positional_se <- apply(orders, 1L, function(p) {
  keys <- list(established = ids, alternative = ids[p])
  check <- tryCatch(aw_cvpat_check_ids(keys), aw_cvpat_pair_error = identity)
  if (all(p == i)) stopifnot(check == n) else stopifnot(identical(check$reason, "case_order"))
  # An explicit join recovers all six gaps. The guard itself never reorders.
  stopifnot(all(a - b[p][match(ids, ids[p])] == a - b))
  d <- a - b[p]
  stopifnot(sum(d) == sum(a - b))
  exact_se(d)
})

aligned <- a - b
reversed <- a - rev(b)
se <- c(exact_se(aligned), exact_se(reversed))
stopifnot(isTRUE(all.equal(se, c(enumerated_se(aligned), enumerated_se(reversed)))),
          isTRUE(all.equal(range(positional_se), se)),
          sum(positional_se > se[1L]) == 719L,
          abs(se[2L] / se[1L] - 21) < 1e-12)
cat(sprintf("Mean A - B in all 720 orders = %.3f. The ID check rejected 719 orders.\n",
            mean(aligned) / 100))
cat(sprintf("Exact SE aligned = %.9f, reversed by position = %.9f (%.0fx).\n",
            se[1L], se[2L], se[2L] / se[1L]))
