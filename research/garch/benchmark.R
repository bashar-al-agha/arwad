# aw_garch() against the published benchmark for GARCH software and two R packages (ADR-0022).
#
# 1. The benchmark of Fiorentini, Calzolari & Panattoni (1996) for the GARCH(1,1) model of
#    the DEM/GBP returns, which McCullough & Renfro (1999) made the standard for software.
#    The published values are those in table 1 of Wuertz, Chalabi & Luksan; the robust
#    standard errors those in table 8 of Hill & McCullough (2019). "Digits" is minus the
#    logarithm of the relative difference; the published values have six digits.
# 2. The returns of the four indices in EuStockMarkets, three models and two distributions:
#    the maximum of the log-likelihood, by aw_garch() and by tsgarch and rugarch, with the
#    start of the series that each of them uses.
# 3. Forecasts of rugarch for the coefficients of aw_garch().
#
# Needs the packages tsgarch, rugarch, xts and, for the data of part 1, fGarch.
#   Rscript research/garch/benchmark.R > research/garch/benchmark.log
library(arwad)
options(width = 130)
quiet <- function(x) suppressWarnings(suppressMessages(x))
estimate <- function(...) aw_garch(..., B = 0, checks = FALSE)

# ---- 1. The published benchmark ---------------------------------------------------
if (requireNamespace("fGarch", quietly = TRUE)) {
  data("dem2gbp", package = "fGarch")
  a <- estimate(as.numeric(dem2gbp[[1]]))
  digits <- function(a, b) round(-log10(abs(a / b - 1)), 1)
  se <- function(type) sqrt(diag(vcov(a, type)))
  published <- list(estimate = c(-0.00619041, 0.0107614, 0.153134, 0.805974), hessian = c(0.00846212, 0.00285271, 0.0265228, 0.0335527),
                    robust = c(0.00918935, 0.00649319, 0.0535317, 0.0724614))
  cat("DEM/GBP,", nobs(a), "returns: log-likelihood", format(as.numeric(logLik(a)), digits = 13), "\n\n")
  print(data.frame(estimate = format(coef(a), digits = 9), published = published$estimate, digits = digits(coef(a), published$estimate),
                   se.hessian = format(se("hessian"), digits = 7), published = published$hessian, digits = digits(se("hessian"), published$hessian),
                   se.robust = format(se("robust"), digits = 7), published = published$robust, digits = digits(se("robust"), published$robust), check.names = FALSE))
}

# ---- 2. Two packages --------------------------------------------------------------
suppressPackageStartupMessages({
  library(xts)
  library(rugarch)
})
models <- c("garch", "gjr", "egarch")
tsnames <- c(garch = "garch", gjr = "gjrgarch", egarch = "egarch")
runames <- c(garch = "sGARCH", gjr = "gjrGARCH", egarch = "eGARCH")
tab <- NULL
for (name in colnames(EuStockMarkets)) for (model in models) for (dist in c("normal", "t")) {
  y <- 100 * as.numeric(diff(log(EuStockMarkets[, name])))
  a <- estimate(y, model, dist = dist)
  spec <- tsgarch::garch_modelspec(xts(y, as.Date("2000-01-01") + seq_along(y)), model = tsnames[[model]], order = c(1, 1), constant = TRUE,
                                   distribution = if (dist == "t") "std" else "norm", init = "unconditional")
  g <- quiet(tsmethods::estimate(spec))
  k <- seq_along(coef(a))
  sa <- sqrt(diag(vcov(a)))
  # rugarch and aw_garch(presample = FALSE): the first variance is the mean square.
  b <- estimate(y, model, dist = dist, presample = FALSE)
  u <- quiet(ugarchfit(ugarchspec(variance.model = list(model = runames[[model]]), mean.model = list(armaOrder = c(0, 0)),
                                  distribution.model = if (dist == "t") "std" else "norm"), y))
  tab <- rbind(tab, data.frame(series = name, model = model, dist = dist, arwad = a$loglik, tsgarch = as.numeric(logLik(g)),
                               coef = max(abs(as.numeric(coef(g))[k] - coef(a))),
                               se = if (all(sa > 0)) max(abs(sqrt(diag(vcov(g, type = "QMLE")))[k] / sa - 1)) else NA,
                               arwad = b$loglik, rugarch = likelihood(u), coef = max(abs(coef(u)[names(coef(b))] - coef(b))), check.names = FALSE))
}
cat("\n\nLog-likelihood at the maximum; coef: the largest difference between the coefficients; se: the largest relative\n",
    "difference between the robust standard errors (NA: alpha1 is 0 there, at its limit, and tsgarch treats it as free).\n",
    "First with values before the series (tsgarch), then without (rugarch).\n\n", sep = "")
show <- tab
for (k in c(4, 5, 8, 9)) show[[k]] <- sprintf("%.6f", tab[[k]])
for (k in c(6, 7, 10)) show[[k]] <- ifelse(is.na(tab[[k]]), "NA", sprintf("%.0e", tab[[k]]))
print(show, row.names = FALSE)
cat("\nLog-likelihood of aw_garch() minus that of tsgarch:", sprintf("%.1e to %.1e;", min(tab[[4]] - tab[[5]]), max(tab[[4]] - tab[[5]])),
    "minus that of rugarch:", sprintf("%.1e to %.1e", min(tab[[8]] - tab[[9]]), max(tab[[8]] - tab[[9]])), "\n")

# ---- 3. Forecasts -----------------------------------------------------------------
cat("\nForecasts for 10 days, ARMA(1,1) mean with the volatility in it, t distribution (DAX): largest relative difference\n",
    "from rugarch between the standard deviations, largest difference between the means. rugarch takes half of the\n",
    "squared shocks of a GJR model to be falls, aw_garch() their share in the series; the last line uses one half.\n", sep = "")
y <- 100 * as.numeric(diff(log(EuStockMarkets[, "DAX"])))
for (model in c(models, "gjr, 1/2")) {
  half <- model == "gjr, 1/2"
  if (half) model <- "gjr"
  a <- estimate(y, model, dist = "t", mean = c(1, 1), in.mean = "sd", presample = FALSE)
  if (half) a$model$at$falls <- 0.5
  p <- predict(a, 10)$forecasts
  spec <- ugarchspec(variance.model = list(model = runames[[model]]), mean.model = list(armaOrder = c(1, 1), archm = TRUE),
                     distribution.model = "std", fixed.pars = as.list(coef(a)))
  w <- quiet(ugarchforecast(spec, data = matrix(y), n.ahead = 10, out.sample = 0))
  cat(sprintf("%-9s %.0e  %.0e\n", if (half) "gjr, 1/2" else model, max(abs(p$sd / as.numeric(sigma(w)) - 1)), max(abs(p$mean - as.numeric(fitted(w))))))
}
cat("\nR ", paste(R.version$major, R.version$minor, sep = "."), ", tsgarch ", format(packageVersion("tsgarch")), ", rugarch ",
    format(packageVersion("rugarch")), "\n", sep = "")
