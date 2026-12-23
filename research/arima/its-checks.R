# What do the checks of aw_its() add? Series of 48 values without a change, with a change
# at the supposed date (value 25) of the size that aw_its() calls detectable, and with a
# change of twice this size that came three values earlier or later. How often does the
# verdict say that the series changed, and what does it say about the other choices, the
# date and the model? (ADR-0021)
#
#   Rscript research/arima/its-checks.R [parts] > research/arima/its-checks.log   (about 30 minutes)
#
# `parts`: the scenarios to run (1 to 4, all by default).
library(arwad)
parts <- as.integer(Filter(function(a) grepl("^[1-4]$", a), commandArgs(TRUE)))
if (!length(parts)) parts <- 1:4
R <- 400L
n <- 48L
at <- 25L
k <- n + 301L
arma <- function(ar, ma = 0) function() {
  e <- rnorm(k)
  as.numeric(filter(e[-1] + ma * e[-k], ar, "recursive"))[-(1:300)]
}
errors <- list("independent" = arma(0), "AR(1), 0.4" = arma(0.4), "AR(1), 0.8" = arma(0.8), "AR(2), 0.5 and 0.3" = arma(c(0.5, 0.3)), "ARMA(1,1), 0.8 and -0.4" = arma(0.8, -0.4),
               "random walk" = function() cumsum(rnorm(n)))
one <- function(y) {
  a <- aw_its(y, at, B = 199)
  found <- a$conclusion[["change"]] != "none"
  c(found, a$conclusion[["holds"]] == c("yes", "weaker", "no"), found && a$conclusion[["date"]] == "other", !is.null(a$stable) && a$stable$p.value < 0.05,
    a$aicc > 4 || a$residuals$p.value < 0.05)
}
title <- c("No change", "A change at the supposed date, of the size that aw_its() calls detectable", "A change of twice this size, three values before the supposed date",
           "A change of twice this size, three values after the supposed date")
cat("Shares in percent of", R, "series of 48 values. The columns after `found` are shares of the series with a change found,\nthe last one of those without.\n")
for (p in parts) {
  set.seed(p)
  cat("\n", p, ". ", title[p], "\n\n", sep = "")
  cat("                                       the same     weaker    another  another   earlier    errors    nothing found:\n")
  cat("errors                   size   found  conclusion  evidence      one      date  no line   doubtful  same conclusion\n")
  for (name in names(errors)[if (p > 2L) 1:3 else 1:6]) {
    size <- if (p == 1L) 0 else min(p - 1, 2) * median(replicate(100, aw_its(errors[[name]](), at, B = 199, checks = FALSE)$detectable))
    from <- at + c(0L, 0L, -3L, 3L)[p]
    z <- replicate(R, one(errors[[name]]() + size * (seq_len(n) >= from)))
    f <- z[1L, ] == 1
    q <- 100 * rowMeans(z[-1L, f, drop = FALSE])
    cat(sprintf("%-23s %5.2f  %6.1f  %10.0f  %8.0f  %7.0f  %8.0f  %7.0f  %9.0f  %15.0f\n", name, size, 100 * mean(f), q[1L], q[2L], q[3L], q[4L], q[5L], q[6L], 100 * mean(z[2L, !f])))
  }
}
