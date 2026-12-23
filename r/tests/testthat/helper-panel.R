# Panels and brute-force versions of the wild cluster bootstrap for
# test-panel-wild.R and test-panel-robustness.R.

wild_data <- function() {
  set.seed(11)
  d <- expand.grid(yr = 1:6, unit = sprintf("H%02d", 1:9))
  u <- as.integer(d$unit)
  a <- stats::rnorm(9)
  d$x1 <- stats::rnorm(54) + a[u]
  d$x2 <- 0.6 * d$x1 + stats::rnorm(54) + stats::rnorm(9)[u]
  d$reform <- as.numeric(u <= 3 & d$yr >= 4)
  d$y <- 0.4 * d$x1 - 0.2 * d$x2 + 0.5 * d$reform + a[u] + stats::rnorm(9)[u] * d$x1 + stats::rnorm(54) * (1 + (u > 6))
  d$state <- c("a", "a", "b", "b", "c", "c", "d", "e", "e")[u]
  d$first <- as.numeric(u == 1 & d$yr >= 4)
  d <- d[-c(2, 9, 10, 27, 40, 41, 42, 54), ]
  d[sample(nrow(d)), ]
}

# The regression behind a model of aw_panel(), written out from its definition:
# the response and the regressors as deviations from the units' means, or less a
# share of them, and the periods as dummy variables. d has the rows of the model.
wild_plain <- function(x, d) {
  u <- as.character(d$unit)
  dev <- function(v, share = 1) v - share * stats::ave(v, u)
  own <- intersect(names(coef(x)), names(d))
  X <- as.matrix(d[own])
  P <- stats::model.matrix(~ factor(yr), d)[, -1L]
  if (x$effect != "individual" || any(grepl("factor", names(coef(x))))) X <- cbind(X, P)
  y <- d$y
  if (x$model == "random") {
    X <- apply(cbind(1, X), 2L, dev, unname(x$theta[u]))
    y <- dev(y, unname(x$theta[u]))
  } else if (x$model == "within" && x$effect != "time") {
    X <- apply(X, 2L, dev)
    y <- dev(y)
  } else {
    X <- cbind(1, X)
    if (x$model == "between") {
      f <- !duplicated(u)
      X <- apply(X, 2L, stats::ave, u)[f, ]
      y <- stats::ave(y, u)[f]
      u <- u[f]
    }
  }
  list(X = unname(X), y = y, u = u, names = c(if (x$model != "within" || x$effect == "time") "(Intercept)", own))
}

# The clustered t value of coefficient j, for the hypothesis h.
wild_t <- function(X, y, j, h, g) {
  f <- stats::lm.fit(X, y)
  A <- solve(crossprod(X))
  s <- rowsum(X * f$residuals, g)
  (f$coefficients[[j]] - h) / sqrt((A %*% crossprod(s) %*% A)[j, j])
}

# The absolute t values of the draws with the weights W, each refitted, relative
# to the sample's. Clusters are numbered in the order of g's first appearance.
wild_slow <- function(m, j, h, g, W, type) {
  k <- match(g, unique(g))
  X1 <- m$X[, -j, drop = FALSE]
  y1 <- m$y - h * m$X[, j]
  f <- stats::lm.fit(X1, y1)
  e <- f$residuals
  if (type == "WCR-S") {
    for (i in unique(k)) {
      b <- stats::lm.fit(X1[k != i, , drop = FALSE], y1[k != i])$coefficients
      e[k == i] <- y1[k == i] - X1[k == i, , drop = FALSE] %*% ifelse(is.na(b), 0, b)
    }
  }
  apply(W, 1L, function(w) abs(wild_t(m$X, f$fitted.values + h * m$X[, j] + w[k] * e, j, h, k))) / abs(wild_t(m$X, m$y, j, h, k))
}
