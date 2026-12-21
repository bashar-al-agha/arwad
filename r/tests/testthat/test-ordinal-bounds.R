# Ported from r/tests/ordinal-bounds.R so that every CI job runs it, the
# AddressSanitizer job included; each stopifnot() failure fails this test.
test_that("aw_ordinal_bounds() passes its base R reference checks", {
  f <- aw_ordinal_bounds
  near <- function(x, y, tol = 1e-11) {
      stopifnot(length(x) == length(y), all(is.finite(x)),
                max(abs(as.numeric(x) - as.numeric(y))) <= tol)
  }
  reject <- function(expr) {
      failed <- tryCatch({force(expr); FALSE}, error = function(e) TRUE)
      stopifnot(failed)
  }

  # Known counts and tie overlap. The empirical-probability endpoints differ
  # from the distinct-record sample endpoints.
  a <- matrix(c(2, 1, 1, 2), nrow = 2)
  z <- f(a)
  near(z$pair_counts, c(4, 1, 4, 4, 2))
  near(z$ties, c(6, 6, 2, 10))
  near(z$sample_bounds, c(-7, 13) / 15)
  near(z$empirical_iid_bounds, c(16 / 36 - 1, 1 - 4 / 36))
  near(z$tau_a, 0.2)
  near(z$tie_share, 2 / 3)
  stopifnot(z$status == "unresolved")
  near(f(as.table(a))$kl_interval, z$kl_interval)
  near(f(rbind(c(0, 0), a))$sample_bounds, z$sample_bounds)

  # Endpoints q=0, q=1. Strict comparison at an interval endpoint.
  same <- f(matrix(6, 1, 1))
  near(same$kl_lower_probabilities, c(0, 0))
  near(same$kl_interval, c(-1, 1))
  near(same$sample_bounds, c(-1, 1))
  near(same$ties, rep(15, 4))
  near(f(matrix(c(1, 1, 1), 3, 1))$sample_bounds, c(-1, 1))
  perfect <- diag(1, 20)
  b <- f(perfect)
  expected <- exp(-log(40) / 10)
  near(b$kl_lower_probabilities, c(expected, 0))
  near(b$kl_interval, c(2 * expected - 1, 1))
  near(b$hoeffding_interval, c(1 - sqrt(2 * log(40) / 10), 1))
  stopifnot(b$status == "above",
            f(perfect, b$kl_interval[1])$status == "unresolved")
  reverse <- f(perfect[20:1, ])
  near(reverse$kl_interval, -rev(b$kl_interval))
  stopifnot(reverse$status == "below")
  near(f(diag(1, 2))$kl_interval, c(-0.95, 1))

  # Four-limit diagnostic. A reversed inner range supplies no sign evidence.
  stopifnot(b$diagnosis == "above", reverse$diagnosis == "below",
            all(is.na(b$diagnostic_inner)), same$diagnosis == "inconclusive",
            all(is.na(same$diagnostic_inner)))
  near(b$diagnostic_outer, c(2 * exp(-log(80) / 10) - 1, 1))
  mix <- matrix(28, 5, 5)
  diag(mix) <- 88
  ambiguous <- f(mix)
  stopifnot(ambiguous$n == 1000, ambiguous$diagnosis == "ambiguous",
            ambiguous$diagnostic_inner[1] < 0, ambiguous$diagnostic_inner[2] > 0,
            f(mix, ambiguous$diagnostic_inner[1])$diagnosis == "inconclusive")
  near(f(mix[5:1, ])$diagnostic_inner, -rev(ambiguous$diagnostic_inner))
  near(f(mix[5:1, ])$diagnostic_outer, -rev(ambiguous$diagnostic_outer))
  # A half-success rate has an analytic binary KL inverse.
  half <- f(diag(c(1, 3)), confidence = 0.5)
  near(half$kl_lower_probabilities[1], (1 - sqrt(1 - 1 / 4)) / 2)
  near(half$kl_interval, c(-sqrt(3 / 4), 1))

  # Large frequencies must not overflow the integer pair count.
  big <- f(matrix(c(2^26, 0, 0, 2^26), 2, 2))
  stopifnot(big$pairs == 2^53 - 2^26, big$pair_counts[1] == 2^52)
  near(f(matrix(2^27, 1, 1))$tie_share, 1)

  # Exhaustively compare a 2 by 3 table to explicitly enumerated record pairs.
  cases <- 0L
  for (i in 0:728) {
      x <- matrix(floor(i / 3^(0:5)) %% 3, nrow = 2)
      n <- sum(x)
      if (n < 2) next
      cases <- cases + 1L
      idx <- rep(seq_along(x), times = as.vector(x))
      obs <- arrayInd(idx, dim(x))
      u <- utils::combn(seq_len(n), 2)
      sx <- sign(obs[u[1, ], 1] - obs[u[2, ], 1])
      sy <- sign(obs[u[1, ], 2] - obs[u[2, ], 2])
      s <- sx * sy
      obj <- f(x)
      near(obj$pair_counts, c(sum(s > 0), sum(s < 0), sum(sx == 0 & sy != 0),
                              sum(sx != 0 & sy == 0), sum(sx == 0 & sy == 0)))
      near(obj$sample_bounds, mean(s) + c(-1, 1) * mean(s == 0))
      near(obj$empirical_iid_bounds, ((n - 1) * obj$sample_bounds + c(-1, 1)) / n)
      near(f(t(x))$kl_interval, obj$kl_interval)
      flipped <- f(x[2:1, ])
      near(flipped$kl_interval, -rev(obj$kl_interval))
      near(flipped$diagnostic_outer, -rev(obj$diagnostic_outer))
      stopifnot(obj$diagnostic_outer[1] <= obj$kl_interval[1] + 1e-12,
                obj$diagnostic_outer[2] >= obj$kl_interval[2] - 1e-12)
      if (anyNA(obj$diagnostic_inner)) {
          stopifnot(all(is.na(flipped$diagnostic_inner)))
      } else {
          near(flipped$diagnostic_inner, -rev(obj$diagnostic_inner))
          stopifnot(obj$diagnostic_inner[1] <= obj$diagnostic_inner[2],
                    obj$diagnostic_inner[1] >= obj$sample_bounds[1] - 1e-12,
                    obj$diagnostic_inner[2] <= obj$sample_bounds[2] + 1e-12)
      }
      wide <- f(x, confidence = 0.99)$kl_interval
      stopifnot(obj$kl_interval[1] <= obj$sample_bounds[1] + 1e-12,
                obj$kl_interval[2] >= obj$sample_bounds[2] - 1e-12,
                obj$kl_interval[1] >= obj$hoeffding_interval[1] - 1e-12,
                obj$kl_interval[2] <= obj$hoeffding_interval[2] + 1e-12,
                wide[1] <= obj$kl_interval[1] + 1e-12,
                wide[2] >= obj$kl_interval[2] - 1e-12)
  }
  stopifnot(cases == 722L)

  # Reject malformed inputs and out-of-domain choices.
  for (v in list(2, c(1, 2), matrix(FALSE, 2, 2), matrix("1", 2, 2),
                 matrix(1+1i, 2, 2), matrix(0, 0, 2), matrix(0, 1, 1),
                 matrix(1, 1, 1), matrix(2^27 + 1, 1, 1),
                 matrix(c(3, -1), 2), matrix(c(0.5, 1.5), 2),
                 matrix(c(NA_real_, 2), 2), matrix(c(Inf, 2), 2))) reject(f(v))
  for (v in list(NA_real_, NaN, Inf, TRUE, "0", c(0, 1), 1.1, -2)) reject(f(a, v))
  for (v in list(NA_real_, NaN, Inf, FALSE, 0, 1, "0.9", c(0.9, 0.8))) {
      reject(f(a, confidence = v))
  }
  cat("Ordinal bounds passed hand checks, input checks and", cases,
      "exhaustive contingency tables.\n")
  expect_true(TRUE)
})
