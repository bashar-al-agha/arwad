# Ported from r/tests/ordinal-audit.R so that every CI job runs it, the
# AddressSanitizer job included; each stopifnot() failure fails this test.
test_that("aw_ordinal_audit() passes its base R reference checks", {
  # Run after loading aw_ordinal_bounds and aw_ordinal_audit.
  local({
      f <- aw_ordinal_audit
      near <- function(x, y) {
          stopifnot(isTRUE(all.equal(as.numeric(x), as.numeric(y),
                                     tolerance = 1e-12)))
      }
      reject <- function(expr) {
          stopifnot(tryCatch({ force(expr); FALSE }, error = function(e) TRUE))
      }
      keys <- c("concordant", "discordant", "nonconcordant", "nondiscordant")

      # One or no complete records must not manufacture evidence of ties.
      for (r in 0:1) {
          x <- f(matrix(r), missing = 100 - r, errors = r)
          stopifnot(x$n == 100, x$observed == r, x$pairs == 4950,
                    x$observed_pairs == 0, all(x$guaranteed == 0),
                    all(is.na(x$diagnostic_inner)), is.na(x$certified_errors),
                    x$diagnosis == "inconclusive")
          near(x$sample_bounds, c(-1, 1))
          near(x$diagnostic_outer, c(-1, 1))
      }

      # Counts from the complete table use the eligible denominator.
      a <- matrix(c(2, 1, 1, 2), 2)
      u <- f(as.table(a), missing = 2)
      stopifnot(u$pairs == 28, u$observed_pairs == 15,
                identical(names(u$guaranteed), keys))
      near(u$guaranteed, c(4, 1, 11, 14))
      near(u$sample_bounds, c(-20, 26) / 28)
      near(f(a, 2, 1)$guaranteed, c(2, 0, 6, 9))

      # Four mutually concordant records and a fifth unrelated to that
      # clique. At k=1 the degree bound guarantees 3, the pair cap alone 2.
      clique <- diag(1, 5)[, c(5, 1:4)]
      stopifnot(f(clique, errors = 1)$guaranteed[1] == 3,
                f(clique, errors = 2)$guaranteed[1] == 0)

      # Exhaustively enumerate 2x2 tables with 0..2 observations per cell,
      # and one rectangular table. Explicit complete-record graphs give
      # independent pair counts and degrees. Every set of unchanged records
      # must retain at least the claimed guaranteed count for each event.
      cases <- subsets <- 0L
      for (i in 0:81) {
          a <- if (i == 81) matrix(c(1,0,1,0,2,0,0,2,0,1,0,1), 3) else
              matrix(floor(i / 3^(0:3)) %% 3, 2)
          r <- sum(a)
          if (r >= 2) {
              old <- aw_ordinal_bounds(a)
              fresh <- f(a)
              near(old$sample_bounds, fresh$sample_bounds)
              near(old$diagnostic_outer, fresh$diagnostic_outer)
              near(old$diagnostic_inner, fresh$diagnostic_inner)
              stopifnot(old$diagnosis == fresh$diagnosis)
          }
          which_cell <- rep(seq_along(a), times = as.vector(a))
          obs <- arrayInd(which_cell, dim(a))
          z <- outer(obs[, 1], obs[, 1], "-") * outer(obs[, 2], obs[, 2], "-")
          graphs <- lapply(list(z > 0, z < 0, z <= 0, z >= 0),
                           function(g) { diag(g) <- FALSE; g })
          full <- vapply(graphs, function(g) sum(g) / 2, numeric(1))
          last <- full
          for (k in 0:r) {
              cases <- cases + 1L
              ans <- f(a, missing = 2, errors = k)
              g <- ans$guaranteed
              stopifnot(identical(names(g), keys), all(g >= 0), all(g <= last))
              last <- g
              cap <- choose(r, 2) - choose(r - k, 2)
              degree <- vapply(graphs, function(h) {
                  sum(sort(rowSums(h), decreasing = TRUE)[seq_len(k)])
              }, numeric(1))
              expected <- pmax(0, full - pmin(cap, degree))
              stopifnot(all(g == expected))
              near(ans$sample_bounds, c(2 * g[1] / ans$pairs - 1,
                                        1 - 2 * g[2] / ans$pairs))
              retained <- if (r == k) list(integer()) else
                  utils::combn(seq_len(r), r - k, simplify = FALSE)
              for (ix in retained) {
                  subsets <- subsets + 1L
                  surviving <- vapply(graphs, function(h) {
                      sum(h[ix, ix, drop = FALSE]) / 2
                  }, numeric(1))
                  stopifnot(all(surviving >= g))
              }
          }
      }
      stopifnot(cases == 414L, subsets == 2657L)

      # Binary search must match a scan over all budgets. Include every
      # diagnosis and allow a nonzero missing count.
      fixtures <- list(diag(20, 5), diag(20, 5)[5:1, ], matrix(50), diag(1, 2))
      verdicts <- c("above", "below", "ambiguous", "inconclusive")
      for (i in seq_along(fixtures)) {
          a <- fixtures[[i]]
          base <- f(a, missing = 1)
          stopifnot(base$diagnosis == verdicts[i])
          same <- vapply(0:sum(a), function(k) {
              ans <- f(a, missing = 1, errors = k)
              stopifnot(ans$baseline_diagnosis == base$diagnosis,
                        identical(ans$certified_errors, base$certified_errors),
                        ans$diagnosis %in% c(base$diagnosis, "inconclusive"))
              ans$diagnosis == base$diagnosis
          }, logical(1))
          stopifnot(all(diff(as.integer(same)) <= 0))
          if (base$diagnosis == "inconclusive") {
              stopifnot(is.na(base$certified_errors))
          } else {
              stopifnot(base$certified_errors == sum(same) - 1)
          }
      }

      # Equality never certifies. A tolerance of zero differs from NA.
      perfect <- diag(1, 14)
      pos <- f(perfect)
      amb <- f(matrix(100))
      stopifnot(pos$diagnosis == "above", pos$certified_errors == 0,
                f(perfect, threshold = pos$diagnostic_outer[1])$diagnosis ==
                    "inconclusive",
                f(matrix(100), threshold = amb$diagnostic_inner[1])$diagnosis ==
                    "inconclusive")
      # Completing a very selective subset can leave too little evidence.
      stopifnot(f(diag(100, 5))$diagnosis == "above",
                f(diag(100, 5), missing = 1500)$diagnosis == "inconclusive")

      # Very large counts exercise the prefix saturation and exact pair cap.
      h <- 2^26
      big <- f(diag(c(h, h)), errors = 1)
      stopifnot(big$pairs == 2^53 - h, big$guaranteed[1] == h * h - h,
                big$guaranteed[3] == h * (h - 1) - (h - 1),
                big$guaranteed[4] == big$pairs - (2 * h - 1),
                all(f(matrix(2 * h), errors = 2 * h - 1)$guaranteed == 0))

      for (x in list(TRUE, "1", NA_real_, NaN, Inf, -1, 1.5, c(0, 1),
                     numeric(), matrix(1), factor("1"))) {
          reject(f(perfect, missing = x))
          reject(f(perfect, errors = x))
      }
      for (x in list(NULL, 1, matrix(TRUE), matrix(NA_real_), matrix(Inf),
                     matrix(1+1i), matrix("1"), matrix(-1), matrix(0.5),
                     matrix(0, 0, 1), array(1, c(1, 1, 1)))) {
          reject(f(x, missing = 3))
      }
      reject(f(matrix(0), missing = 1))
      reject(f(perfect, missing = 2^27))
      reject(f(perfect, errors = 15))
      reject(f(matrix(0), missing = 3, errors = 1))
      reject(f(matrix(0), missing = 2, confidence = 1))
      reject(f(matrix(1), missing = 1, threshold = NA_real_))
      reject(f(perfect, confidence = 0))
      reject(f(perfect, threshold = 2))
      cat("Ordinal audit passed", cases, "table and budget combinations,",
          subsets, "retained subsets, tolerances and boundary checks.\n")
  })
  expect_true(TRUE)
})
