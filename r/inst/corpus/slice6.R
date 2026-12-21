# Equivalence corpus, part 6: densities. dnorm() takes each value from GNU R's
# own C function (Rf_dnorm4), so compiled densities are R's bit for bit; x and
# mean may be vectors (recycled), sd a single value. Same rules as slice1.R.

set.seed(20261221)
xd <- stats::rnorm(500, 0, 3)
md <- stats::rnorm(500)

list(
  dnorm_log = list(
    f = function(x, mu, s) dnorm(x, mu, s, log = TRUE),
    inputs = list(list(xd, md, 1.7), list(xd, 0.25, 10 * 2^-26), list(c(-40, 0, 1e-300, 8.5, 1e10), 0, 1),
                  list(xd, c(0, 1), 2), list(0.5, c(-1, 0, 1), 2), list(xd[1:4], numeric(0), 1))),
  dnorm_density = list(
    f = function(x) dnorm(x),
    inputs = list(list(xd), list(1:5), list(numeric(0)), list(c(-38.5, 38.5)))),
  dnorm_named_args = list(
    f = function(x, s) dnorm(x, sd = s, mean = -1, log = FALSE),
    inputs = list(list(xd, 0.5), list(2.5, 3))),
  dnorm_loglik = list(
    f = function(y, mu, s) {
      ll <- 0
      for (i in seq_along(y)) ll <- ll + dnorm(y[i], mu[i], s, TRUE)
      ll
    },
    inputs = list(list(xd, md, 0.6), list(c(1, 2), c(0.5, 0.5), 3))),
  dnorm_mixture = list(
    f = function(y, m1, m2, s) {
      ll <- 0
      for (i in seq_along(y)) ll <- ll + log(0.3 * dnorm(y[i], m1, s) + 0.7 * dnorm(y[i], m2, s))
      ll
    },
    inputs = list(list(xd, -1, 2, 1.5), list(c(0, 10), 0, 10, 0.25)))
)
