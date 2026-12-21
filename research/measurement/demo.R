# SIMULATED. Run from the repository root with Rscript research/measurement/demo.R.
# This example needs only R and the local checkout. No package installation.
local({
  source("r/R/measurement.R", local = TRUE)
  set.seed(61705)
  n <- 350L
  x <- rnorm(n)
  y <- 0.40 * x + sqrt(1 - 0.40^2) * rnorm(n)
  z <- -0.31 * y + sqrt(1 - 0.31^2) * rnorm(n)
  items <- function(f) replicate(4L, 0.80 * f + 0.60 * rnorm(n))
  d <- as.data.frame(cbind(items(x), items(y), items(z)))
  names(d) <- paste0(rep(c("X", "Y", "Z"), each = 4), 1:4)
  d$Z4 <- d$Z4 - 0.80 * y
  blocks <- list(X = paste0("X", 1:4), Y = paste0("Y", 1:4), Z = paste0("Z", 1:4))
  links <- data.frame(x = c("X", "Y"), y = c("Y", "Z"), direction = c(1, -1))
  result <- aw_measurement_robustness(
    d, blocks, reliability = c(X = 0.70, Y = 0.70, Z = 0.65), error_cor = 0.25,
    method = "gaussian", max_drop = 2, links = links, target = 0.10
  )
  cat("SIMULATED example. Two prespecified marginal associations.\n")
  print(result)
  print(result$scenarios[unique(result$frontier$weakest),
                         c("id", "directed_r", "lower", "null_max", "margin")],
        row.names = FALSE)
})
