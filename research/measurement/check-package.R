# Run at the root of the checkout after installation into a scratch library.
suites <- c("measurement", "latent")
files <- file.path("r/tests/testthat", paste0("test-", suites, ".R"))
stopifnot(all(file.exists(files)))
cat("Testing", find.package("arwad"), "\n")
needed <- c("aw_measurement_robustness", "aw_latent_robustness")
stopifnot(all(needed %in% getNamespaceExports("arwad")))
result <- testthat::test_dir("r/tests/testthat", package = "arwad",
                            filter = "^(measurement|latent)$",
                            load_package = "installed", reporter = "summary",
                            stop_on_failure = TRUE, stop_on_warning = TRUE)
out <- as.data.frame(result)
stopifnot(setequal(unique(out$file), basename(files)), !any(out$skipped))
print(colSums(out[c("failed", "error", "warning", "passed")]))
