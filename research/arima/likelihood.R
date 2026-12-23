# aw_arima() against stats::arima() on the series that ship with R (ADR-0020).
#
# Three questions for each model: does arima() give a result, is the log-likelihood it
# reports the exact one for its coefficients, and how far below the maximum does it stop?
# The exact value comes from the covariance matrix of the whole series, written out here
# and factored by chol(); it shares no code with either function. arima() has two ways to
# start its filter: the default, and the one that ?KalmanLike recommends near unit roots,
# SSinit = "Rossignol2011". Both are compared.
#
#   Rscript research/arima/likelihood.R > research/arima/likelihood.log
library(arwad)
options(width = 130)

# Autocovariances 0 to n - 1 of an ARMA process with innovations of variance 1.
autocov <- function(phi, theta, n) {
  p <- length(phi)
  q <- length(theta)
  th <- c(1, theta)
  psi <- numeric(q + 1)
  for (j in 0:q) psi[j + 1] <- th[j + 1] + sum(vapply(seq_len(min(j, p)), function(i) phi[i] * psi[j - i + 1], 0))
  b <- function(j) if (j <= q) sum(th[(j:q) + 1] * psi[(j:q) - j + 1]) else 0
  A <- diag(p + 1)
  for (j in 0:p) for (i in seq_len(p)) A[j + 1, abs(j - i) + 1] <- A[j + 1, abs(j - i) + 1] - phi[i]
  g <- solve(A, vapply(0:p, b, 0), tol = 0)
  while (length(g) < n) {
    j <- length(g)
    g[j + 1] <- b(j) + sum(phi * g[abs(j - seq_len(p)) + 1])
  }
  g[seq_len(n)]
}

# phi(B) Phi(B^s) and theta(B) Theta(B^s) multiplied out.
expand <- function(cf, o, s) {
  at <- split(cf[seq_len(sum(o))], factor(rep(1:4, o), 1:4))
  one <- function(a, A, sign) {
    season <- c(1, if (length(A)) as.numeric(rbind(matrix(0, s - 1, length(A)), sign * A)))
    out <- numeric(length(season) + length(a))
    for (i in seq_along(season)) out[i + 0:length(a)] <- out[i + 0:length(a)] + season[i] * c(1, sign * a)
    sign * out[-1]
  }
  list(phi = one(at[[1]], at[[3]], -1), theta = one(at[[2]], at[[4]], 1))
}

# The largest exact log-likelihood for these coefficients, over the variance and the mean.
exact <- function(y, cf, o, s, mean) {
  f <- expand(cf, o, s)
  seen <- !is.na(y)
  n <- sum(seen)
  U <- tryCatch(chol(stats::toeplitz(autocov(f$phi, f$theta, length(y)))[seen, seen]), error = function(e) NULL)
  if (is.null(U)) return(NA)
  z <- backsolve(U, y[seen], transpose = TRUE)
  if (mean) {
    one <- backsolve(U, rep(1, n), transpose = TRUE)
    z <- z - one * sum(one * z) / sum(one^2)
  }
  -0.5 * (n * (log(2 * pi * sum(z^2) / n) + 1) + 2 * sum(log(diag(U))))
}

series <- list(AirPassengers = log(AirPassengers), co2 = window(co2, 1975), nottem = nottem, UKgas = log(UKgas), USAccDeaths = USAccDeaths,
               JohnsonJohnson = log(JohnsonJohnson), ldeaths = ldeaths, mdeaths = mdeaths, fdeaths = fdeaths, drivers = log(Seatbelts[, "drivers"]),
               presidents = presidents, austres = austres, BJsales = BJsales, uspop = log(uspop), WWWusage = WWWusage, lh = lh, LakeHuron = LakeHuron,
               Nile = Nile, sunspot.year = sunspot.year, discoveries = discoveries, lynx = log(lynx), nhtemp = nhtemp, treering = window(treering, 1700),
               airmiles = log(airmiles), EuStockMarkets = log(EuStockMarkets[1:200, "DAX"]), precip = as.numeric(precip), rivers = log(rivers))
# p, q, P, Q, differences, seasonal differences
models <- list(c(1, 0, 0, 0, 0, 0), c(3, 0, 0, 0, 0, 0), c(1, 1, 0, 0, 0, 0), c(2, 2, 0, 0, 0, 0), c(4, 1, 0, 0, 0, 0), c(1, 0, 1, 0, 0, 0), c(2, 0, 1, 0, 0, 0),
               c(1, 1, 1, 1, 0, 0), c(0, 1, 0, 0, 1, 0), c(2, 1, 0, 0, 1, 0), c(0, 1, 0, 1, 1, 1), c(2, 1, 0, 1, 1, 1))
tab <- NULL
for (name in names(series)) for (m in models) {
  x <- series[[name]]
  s <- if (is.ts(x)) frequency(x) else 1
  if (s < 2 && sum(m[c(3, 4, 6)])) next
  o <- m[1:4]
  dif <- sum(m[5:6]) > 0
  if (sum(!is.na(x)) - m[5] - s * m[6] < sum(o) + 5) next
  # The check below cannot take differences across missing values.
  if (anyNA(x) && dif) next
  w <- x
  if (m[5]) w <- diff(w)
  if (m[6]) w <- diff(w, s)
  a <- aw_arima(x, c(o[1], m[5], o[2]), c(o[3], m[6], o[4]))
  one <- data.frame(series = name, model = paste0("(", o[1], ",", m[5], ",", o[2], ")", if (s > 1) paste0("(", o[3], ",", m[6], ",", o[4], ")")), n = sum(!is.na(x)),
    maximum = a$loglik, check = exact(as.numeric(w), coef(a), o, s, !dif) - a$loglik, edge = max(a$roots) > 0.9999)
  for (start in c("Gardner1980", "Rossignol2011")) {
    b <- tryCatch(suppressWarnings(stats::arima(x, c(o[1], m[5], o[2]), c(o[3], m[6], o[4]), SSinit = start)), error = function(e) NULL)
    i <- substr(start, 1, 1)
    one[[paste0("reported.", i)]] <- if (is.null(b)) NA else b$loglik
    one[[paste0("exact.", i)]] <- if (is.null(b)) NA else exact(as.numeric(w), coef(b), o, s, !dif)
  }
  tab <- rbind(tab, one)
}
cat(nrow(tab), "models of", length(series), "series, R", as.character(getRversion()), "\n\n")
cat("aw_arima(): largest difference between its log-likelihood and the exact one", signif(max(abs(tab$check[!tab$edge]), na.rm = TRUE), 2), "without a unit root,",
    signif(max(abs(tab$check[tab$edge]), na.rm = TRUE), 2), "with one\n")
cat("\nstats::arima(), SSinit =                             Gardner1980 (default)  Rossignol2011\n")
wrong <- lapply(c(G = "G", R = "R"), function(i) abs(tab[[paste0("reported.", i)]] - tab[[paste0("exact.", i)]]))
short <- lapply(c(G = "G", R = "R"), function(i) tab$maximum - tab[[paste0("exact.", i)]])
count <- function(what, f) cat(sprintf("  %-50s %12d %21d\n", what, f("G"), f("R")))
count("stops with an error", function(i) sum(is.na(wrong[[i]])))
count("reported log-likelihood wrong by more than 0.01", function(i) sum(wrong[[i]] > 0.01, na.rm = TRUE))
count("                                 by more than 1", function(i) sum(wrong[[i]] > 1, na.rm = TRUE))
count("stops more than 0.01 below the maximum", function(i) sum(short[[i]] > 0.01, na.rm = TRUE))
count("           more than 1 below", function(i) sum(short[[i]] > 1, na.rm = TRUE))
count("finds more than aw_arima(), by more than 1e-6", function(i) sum(short[[i]] < -1e-6, na.rm = TRUE))
good <- lapply(c(G = "G", R = "R"), function(i) !is.na(wrong[[i]]) & wrong[[i]] <= 0.01 & short[[i]] <= 0.01)
count("the same as aw_arima() within 0.01", function(i) sum(good[[i]]))
cat("\nAll models where they differ (maximum: the largest exact log-likelihood; reported: what arima()\nsays; exact: the true value for its coefficients; G and R: the two starts)\n\n")
show <- tab[!(good$G & good$R), c("series", "model", "n", "maximum", "reported.G", "exact.G", "reported.R", "exact.R")]
show[4:8] <- lapply(show[4:8], function(v) ifelse(is.na(v), "error", sprintf("%.3f", v)))
print(show, row.names = FALSE, right = FALSE)
