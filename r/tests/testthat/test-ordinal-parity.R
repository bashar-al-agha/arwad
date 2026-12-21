# aw_ordinal_audit() against 554 reference cases computed by an independent
# Python implementation (fixtures/ordinal-vectors.tsv): the guaranteed pair
# counts, the diagnosis and the certified error tolerance exactly, and the
# sample, outer and inner interval endpoints to 1e-12.
test_that("aw_ordinal_audit() matches the independent reference on 554 cases", {
  v <- utils::read.delim(test_path("fixtures", "ordinal-vectors.tsv"), colClasses = "character", na.strings = "NA")
  expect_identical(nrow(v), 554L)
  max_error <- 0
  for (i in seq_len(nrow(v))) {
    a <- v[i, ]
    mat <- matrix(as.numeric(strsplit(a$counts, ",", fixed = TRUE)[[1L]]),
                  nrow = as.integer(a$rows), ncol = as.integer(a$cols), byrow = TRUE)
    h <- aw_ordinal_audit(mat, as.numeric(a$missing), as.numeric(a$errors),
                          as.numeric(a$threshold), as.numeric(a$confidence))
    expected <- as.numeric(unlist(a[13:18], use.names = FALSE))
    actual <- unname(c(h$sample_bounds, h$diagnostic_outer, h$diagnostic_inner))
    expect_true(isTRUE(all(h$guaranteed == as.numeric(unlist(a[9:12])))), label = paste(a$id, "guaranteed counts"))
    expect_identical(h$diagnosis, a$diagnosis, label = paste(a$id, "diagnosis"))
    expect_identical(as.double(h$certified_errors), as.double(a$certified_errors), label = paste(a$id, "certified errors"))
    expect_identical(is.na(actual), is.na(expected), label = paste(a$id, "undefined endpoints"))
    if (any(!is.na(expected))) max_error <- max(max_error, max(abs(actual - expected), na.rm = TRUE))
  }
  expect_lte(max_error, 1e-12)
})
