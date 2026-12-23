# Does aw_arima_select() find the best model? Against the complete search of
# forecast::auto.arima() (stepwise = FALSE, approximation = FALSE) with the same
# differences, on 12 series that ship with R. The AICc of both models is calculated with
# the exact likelihood of aw_arima(), because the likelihood of arima() is sometimes not
# that of its coefficients (likelihood.R).
# Run from the repository root: Rscript research/arima/select.R
suppressPackageStartupMessages(library(forecast))
library(arwad)
series <- list(lh = lh, LakeHuron = LakeHuron, Nile = Nile, WWWusage = WWWusage, presidents = presidents, `log UKgas` = log(UKgas), nottem = nottem, ldeaths = ldeaths,
               USAccDeaths = USAccDeaths, `log JohnsonJohnson` = log(JohnsonJohnson), `log AirPassengers` = log(AirPassengers), BJsales = BJsales)
aicc <- function(fit) {
  k <- length(coef(fit)) + 1
  n <- fit$nobs
  AIC(fit) + 2 * k * (k + 1) / (n - k - 1)
}
label <- function(o, s, constant) paste0("(", paste(o[c(1, 6, 2)], collapse = ","), ")", if (s > 1) paste0("(", paste(o[c(3, 7, 4)], collapse = ","), ")"), if (constant) " c")
cat(sprintf("%-20s %-22s %-22s %11s %11s %9s %7s %7s\n", "series", "aw_arima_select()", "auto.arima()", "AICc, ours", "AICc, its", "better by", "s, ours", "s, its"))
gap <- numeric()
for (nm in names(series)) {
  y <- series[[nm]]
  t1 <- system.time(a <- aw_arima_select(y))[[3]]
  o <- a$order
  t2 <- system.time(b <- auto.arima(y, d = o$d, D = o$D, stepwise = FALSE, approximation = FALSE))[[3]]
  m <- b$arma
  constant <- any(c("intercept", "drift") %in% names(coef(b)))
  again <- aw_arima(y, m[c(1, 6, 2)], if (m[5] > 1) m[c(3, 7, 4)] else c(0, 0, 0), include.mean = constant && o$d + o$D == 0, include.drift = constant && o$d + o$D > 0)
  gap[nm] <- aicc(again) - aicc(a)
  cat(sprintf("%-20s %-22s %-22s %11.3f %11.3f %9.3f %7.1f %7.1f\n", nm, label(c(o$p, o$q, o$P, o$Q, o$s, o$d, o$D), o$s, any(c("intercept", "drift") %in% names(coef(a)))), label(m, m[5], constant), aicc(a), aicc(again), gap[nm], t1, t2))
}
cat(sprintf("\nThe same model %d times, a better one %d times, a worse one %d times (forecast %s).\n", sum(abs(gap) < 1e-4), sum(gap >= 1e-4), sum(gap <= -1e-4), packageVersion("forecast")))
