# Ported from r/tests/ordinal-items.R so that every CI job runs it, the
# AddressSanitizer job included; each stopifnot() failure fails this test.
test_that("aw_ordinal_items() passes its base R reference checks", {
  local({
    x <- ordered(c("bad", "bad", "good", "good", NA, NA),
                 levels = c("bad", "fine", "good"))
    y <- ordered(c("Z", "A", "A", NA, "Z", NA), levels = c("Z", "A"))
    z <- aw_ordinal_items(x, y, errors = 1)
    ref <- aw_ordinal_audit(matrix(c(1, 0, 1, 1), 2), missing = 3, errors = 1)
    stopifnot(identical(z[names(ref)], ref), z$n == 6, z$observed == 3,
              identical(colnames(z$counts), c("Z", "A")),
              identical(rownames(z$counts), c("bad", "good")),
              identical(z$missing_by_item, c(x_only = 1L, y_only = 1L, both = 1L)))
    no <- ordered(c(NA, NA))
    stopifnot(aw_ordinal_items(no, no)$missing == 2,
              aw_ordinal_items(x, y)$errors == 0,
              aw_ordinal_items(x[1:2], y[1:2])$observed == 2)
    bad <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
    bad(aw_ordinal_items(factor(as.character(x)), y))
    bad(aw_ordinal_items(x, 1:6))
    bad(aw_ordinal_items(x[-1L], y))
    bad(aw_ordinal_items(addNA(x), y))
    bad(aw_ordinal_audit(table(x, y, useNA = "ifany")))
    bad(aw_ordinal_bounds(table(x, y, useNA = "ifany")))
    bad(aw_ordinal_items(x, y, errors = 4))
    bad(aw_ordinal_items(ordered(1:1001), ordered(1:1001)))
    # Natural data, deliberately masked in this illustration.
    d <- datasets::faithful
    a <- ordered(floor(d$eruptions * 4))
    b <- ordered(floor(d$waiting / 2.5))
    b[d$waiting >= 90] <- NA
    z1 <- aw_ordinal_items(a, b, errors = 1)
    z2 <- aw_ordinal_items(a, b, errors = 2)
    stopifnot(z1$n == 272, z1$missing == 12, z1$certified_errors == 1,
              z1$diagnosis == "above", z2$diagnosis == "inconclusive")
    # Direct GNU R Kendall tau-b recovers the strict pair numerator.
    ab <- stats::cor(d$eruptions, d$waiting, method = "kendall")
    p <- aw_ordinal_bounds(table(d))
    den <- sqrt((p$pairs - p$ties[["row"]]) * (p$pairs - p$ties[["column"]]))
    stopifnot(abs(p$tau_a * p$pairs / den - ab) < 1e-12)
    cat("Ordered items, missing patterns and masked data checks passed.\n")
  })
  expect_true(TRUE)
})
