# ADR-0014, decision 3: the last bits of the CR-FDH area are not recovered,
# so a permuted CR-FDH effect size that ties the observed one within rounding
# can fall on either side of it: the CR-FDH p-values may then differ by one
# permutation (1 / test.rep). Within that, seminrExtras' are taken; the
# necessary predictors follow from them, and everything else is compared bit
# for bit.
nca_gate_p <- function(a, r, test.rep) {
  if (!inherits(a, "nca_analysis") || !inherits(r, "nca_analysis")) return(a)
  if (is.null(a$significance) || is.null(r$significance) || test.rep <= 0) return(a)
  pa <- unclass(a$significance)
  pr <- unclass(r$significance)
  if (!identical(dim(pa), dim(pr)) || !"cr_fdh" %in% colnames(pr)) return(a)
  if (all(abs(pa[, "cr_fdh"] - pr[, "cr_fdh"]) <= 1 / test.rep + 1e-12)) {
    a$significance[, "cr_fdh"] <- pr[, "cr_fdh"]
    a$necessary_predictors <- r$necessary_predictors
  }
  a
}
