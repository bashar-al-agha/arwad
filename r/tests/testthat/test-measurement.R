test_that("worst null handles asymmetric floors and strictly positive targets", {
  # Optimize on angles, independently of the formula in the package.
  oracle <- function(d, a, b, target) {
    loss <- function(x, y) target * cos(x) * cos(y) + d * sin(x) * sin(y)
    inner <- function(x) {
      stats::optimize(function(y) loss(x, y), c(0, acos(sqrt(b))),
                      maximum = TRUE, tol = 1e-12)$objective
    }
    stats::optimize(inner, c(0, acos(sqrt(a))), maximum = TRUE,
                    tol = 1e-12)$objective
  }
  for (d in c(0, 0.1, 0.4, 0.99)) {
    for (target in c(0, 0.1, 0.3, 0.6)) {
      got <- arwad:::aw_mr_envelope(d, 0.93, 0.36, target)
      expect_lt(abs(got - oracle(d, 0.93, 0.36, target)), 3e-8)
      expect_identical(got, arwad:::aw_mr_envelope(d, 0.36, 0.93, target))
    }
  }
  both_floors <- 0.3 * sqrt(0.93 * 0.36) + 0.4 * sqrt(0.07 * 0.64)
  expect_gt(arwad:::aw_mr_envelope(0.4, 0.93, 0.36, 0.3), both_floors)
  expect_identical(arwad:::aw_mr_envelope(1, 1, 0.6, 0.2), 0.2)
  expect_identical(arwad:::aw_mr_boundary(0.2, 0.8, 0.8, 0.2), -Inf)
  expect_identical(arwad:::aw_mr_boundary(0.5, 1, 0.8, 0.2), Inf)
  expect_identical(arwad:::aw_mr_boundary(0.5, 0.5, 0.5, 0), 1)
  d <- arwad:::aw_mr_boundary(0.36, 0.93, 0.36, 0.3)
  expect_lt(abs(arwad:::aw_mr_envelope(d, 0.93, 0.36, 0.3) - 0.36), 1e-11)
})

test_that("common floor inversion distinguishes impossibility from no restriction", {
  expect_true(is.na(arwad:::aw_mr_floor(0.1, 0.3, 0.1)))
  expect_identical(arwad:::aw_mr_floor(0.2, 0.1, 0.1), 0)
  expect_identical(arwad:::aw_mr_floor(0.3, 0.3, 0.1), 0)
  for (f in c(0.05, 0.4, 0.65, 0.95)) {
    threshold <- arwad:::aw_mr_floor(0.17, 0.40, 0.08)
    expect_identical(f > threshold, 0.17 > arwad:::aw_mr_envelope(0.40, f, f, 0.08))
  }
})

test_that("Gaussian inversion agrees with a noncentral t mixture", {
  # A cross-loading pair previously triggered a divergent-integral error.
  # Reference from independent quadrature over a chi-square mixture of
  # noncentral t survival probabilities (research/measurement/check-tail.py).
  tiny <- arwad:::aw_mr_tail(0.66990489357427485, 0.55158571770002207, 1200L)
  # Relative accuracy (the value is about 3e-11; integrate() is told abs.tol = 1e-14).
  expect_lt(abs(tiny / 2.978403374700187e-11 - 1), 1e-6)
  # Conditional on the length of centered X, R has a noncentral t transform.
  ref <- function(x, rho, n) {
    t <- x * sqrt((n - 2) / (1 - x^2))
    f <- function(u) {
      ncp <- rho * sqrt(u / (1 - rho^2))
      stats::pt(t, n - 2, ncp, lower.tail = FALSE) * stats::dchisq(u, n - 1)
    }
    stats::integrate(f, 0, stats::qchisq(1 - 1e-12, n - 1),
                     rel.tol = 1e-9)$value
  }
  for (case in list(c(0.42, 0.15, 14), c(-0.24, -0.4, 22), c(0.1, 0.25, 41))) {
    x <- case[1L]
    rho <- case[2L]
    n <- case[3L]
    expect_lt(abs(arwad:::aw_mr_tail(x, rho, n) - ref(x, rho, n)), 1e-8)
  }
  for (n in c(4, 30, 350, 5000)) {
    crit <- stats::qt(0.975, n - 2)
    r <- crit / sqrt(crit^2 + n - 2)
    expect_lt(abs(arwad:::aw_mr_gaussian(r, n, 0.025)), 1e-8)
  }
  expect_error(arwad:::aw_mr_gaussian(1, 80, 0.05), "nonsingular")
})

test_that("bounded evidence has expectation one at an exact discrete null", {
  # Bernoulli marginals with correlation 1/2. Enumerate all 4^4 samples.
  outcomes <- expand.grid(rep(list(1:4), 4))
  prob <- c(3, 1, 1, 3) / 8
  pairs <- arwad:::aw_mr_matchings(4L)
  total <- 0
  for (i in seq_len(nrow(outcomes))) {
    s <- as.integer(outcomes[i, ])
    x <- c(0, 0, 1, 1)[s]
    y <- c(0, 1, 0, 1)[s]
    dx <- matrix(x[pairs[, 1]] - x[pairs[, 2]], 2)
    dy <- matrix(y[pairs[, 1]] - y[pairs[, 2]], 2)
    log_e <- arwad:::aw_mr_log_e(0.5, dx * dy, (dx^2 + dy^2) / 2)
    total <- total + prod(prob[s]) * exp(log_e)
  }
  expect_lt(abs(total - 1), 1e-12)
  for (n in c(4L, 5L, 18L, 19L)) {
    p <- arwad:::aw_mr_matchings(n)
    group <- rep(seq_len(min(8, n - 1L + n %% 2L)), each = n %/% 2L)
    expect_true(all(p >= 1 & p <= n))
    expect_false(anyDuplicated(data.frame(a = pmin(p[, 1], p[, 2]),
                                          b = pmax(p[, 1], p[, 2]))) > 0)
    for (g in unique(group)) expect_identical(anyDuplicated(c(p[group == g, ])), 0L)
  }
})

mr_fixture <- function() {
  set.seed(817)
  f <- rnorm(161)
  z <- sapply(rep(c(1, 0.65, -0.45), each = 4), function(a) a * f + rnorm(161))
  d <- as.data.frame(z)
  names(d) <- paste0("i", seq_len(12L))
  list(data = d, blocks = list(A = names(d)[1:4], B = names(d)[5:8], C = names(d)[9:12]),
       links = data.frame(x = c("A", "A"), y = c("B", "C"), direction = c(1, -1)))
}

test_that("joint frontier enumerates global omissions on the same cases", {
  m <- mr_fixture()
  before <- get(".Random.seed", envir = globalenv())
  result <- aw_measurement_robustness(m$data, m$blocks, c(B = 0.5, C = 0.7, A = 0.6),
                                      0.25, "gaussian", 1, m$links, target = 0.15)
  expect_identical(get(".Random.seed", envir = globalenv()), before)
  expect_identical(result$frontier$scenarios, c(2L, 18L))
  expect_true(all(is.na(result$frontier$floor_above)))
  expect_identical(result$settings$component_alpha, 0.025)
  # Independent brute-force reconstruction with omissions across ALL blocks.
  for (i in 1:2) {
    all_r <- vapply(c("", names(m$data)), function(item) {
      scores <- lapply(m$blocks, function(z) rowMeans(m$data[setdiff(z, item)]))
      stats::cor(scores$A, scores[[i + 1L]] * m$links$direction[i])
    }, numeric(1))
    selected <- result$scenarios$link == i
    expect_identical(sort(unique(unname(all_r))), sort(result$scenarios$directed_r[selected]))
  }
  expect_true(all(diff(result$frontier$margin) <= 0))
  expect_identical(result$frontier$weakest[2L], which.min(result$scenarios$margin))
  expect_identical(result$frontier$supported, result$frontier$margin > 0)
  expect_output(print(result), "omitted")
})

test_that("bounded data preserve anchors, signs and cumulative budgets", {
  m <- mr_fixture()
  z <- as.data.frame(lapply(m$data, function(v) as.numeric(v > 0)))
  a <- aw_measurement_robustness(z, m$blocks, 0.8, 0.3, "bounded", 2,
                                 m$links, bounds = c(0, 1))
  z[m$blocks$C] <- 1 - z[m$blocks$C]
  m$links$direction <- c(1, 1)
  b <- aw_measurement_robustness(1 + 6 * z, m$blocks, 0.8, 0.3, "bounded",
                                 2, m$links, bounds = c(1, 7))
  expect_identical(a$frontier$scenarios, c(2L, 18L, 74L))
  expect_true(all(diff(a$frontier$margin) <= 0))
  expect_lt(max(abs(a$scenarios$lower - b$scenarios$lower)), 1e-10)
  expect_identical(a$frontier$supported, b$frontier$supported)
  floor_above <- a$frontier$floor_above
  expect_identical(a$frontier$supported, !is.na(floor_above) & 0.8 > floor_above)
  expect_true(any(a$scenarios$lower > 0))
  expect_true(any(a$scenarios$lower == -1))
})

test_that("unsafe or ambiguous designs fail before issuing a conclusion", {
  m <- mr_fixture()
  run <- function(d = m$data, blocks = m$blocks[1:2], rel = 0.8, k = 1,
                  links = NULL, method = "gaussian", ...) {
    aw_measurement_robustness(d, blocks, rel, 0.2, method, k, links, ...)
  }
  expect_error(run(rel = 0), "Reliability")
  expect_error(run(rel = c(A = 0.6, C = 0.4)), "named floor")
  expect_error(run(k = 3), "two items")
  expect_error(run(k = 0.5), "integer")
  expect_error(run(target = 1), "target")
  expect_error(run(method = "bounded"), "bounds")
  expect_error(run(method = "bounded", bounds = c(1, 7)), "bounds")
  expect_error(run(blocks = m$blocks), "links")
  expect_error(run(blocks = list(A = m$blocks$A, B = m$blocks$A)), "only once")
  expect_error(run(links = data.frame(x = c("A", "B"), y = c("B", "A"),
                                      direction = c(1, -1))), "each pair")
  large <- as.data.frame(matrix(1:160, 4))
  expect_error(run(large, list(X = names(large)[1:20], Y = names(large)[21:40]),
                   k = 8), "10000")
  d <- m$data
  d[1L, 1L] <- NA_real_
  expect_error(run(d), "finite")
  d[1:3] <- 1
  expect_error(run(d), "Constant score")
})
