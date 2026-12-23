# aw_panel_robustness() (ADR-0019) against its definition: every model fitted on
# its own, every draw refitted, the adjustment for the choice computed by hand.
# The brute-force versions are in helper-panel.R.

ix <- c("unit", "yr")

test_that("each row is the model on its own, with the bootstrap of aw_panel_wild()", {
  d <- wild_data()
  d <- d[order(d$unit, d$yr), ]
  fe <- aw_panel(y ~ x1 + x2 + factor(yr), d, index = ix)
  re <- aw_panel(y ~ x1 + x2, d, model = "random", index = ix)
  pooled <- aw_panel(y ~ x1, d, model = "pooling", index = ix)
  two <- aw_panel(y ~ x1 + x2, d, "twoways", index = ix)
  time <- aw_panel(y ~ x1 + x2, d, "time", index = ix)
  between <- aw_panel(y ~ x1 + x2, d, model = "between", index = ix)
  # Other rows and one unit less than the main model.
  later <- d[d$yr > 1 & d$unit != "H09", ]
  own <- list("fixed effects" = fe, "fixed effects without x2" = aw_panel(y ~ x1 + factor(yr), d, index = ix),
              "fixed effects without factor(yr)" = aw_panel(y ~ x1 + x2, d, index = ix), "fixed effects without x2, factor(yr)" = aw_panel(y ~ x1, d, index = ix),
              random = re, "random without x2" = aw_panel(y ~ x1, d, model = "random", index = ix), plain = pooled,
              "two-way fixed effects" = two, "two-way fixed effects without x2" = aw_panel(y ~ x1, d, "twoways", index = ix),
              "time effects" = time, "time effects without x2" = aw_panel(y ~ x1, d, "time", index = ix),
              "between units" = between, "between units without x2" = aw_panel(y ~ x1, d, model = "between", index = ix),
              later = aw_panel(y ~ x1 + lag(x1), later, index = ix))
  for (clusters in c("unit", "state")) {
    g <- if (clusters == "state") d$state
    set.seed(1)
    r <- aw_panel_robustness(fe, "x1", c("x2", "factor(yr)"), list(random = re, plain = pooled, two, time, between, later = own$later), cluster = g,
                             B = 499, null = 0.1, level = 0.9)
    expect_identical(rownames(r$models), names(own))
    for (n in names(own)) {
      set.seed(1)
      w <- aw_panel_wild(own[[n]], "x1", 0.1, if (clusters == "state" && n == "later") later$state else g, B = 499, level = 0.9)
      a <- r$models[n, ]
      b <- w$coefficients["x1", ]
      # On its own, a model with fewer clusters draws other weights.
      same <- w$clusters == r$clusters
      what <- c("estimate", "effective", if (same) c("lower", "upper", "p.value"))
      expect_equal(unlist(a[what]), unlist(b[what]), tolerance = 1e-9, label = n)
      expect_identical(same, clusters == "state" || n != "later")
      expect_equal(c(a$without.min, a$without.max), range(w$without), tolerance = 1e-9, label = n)
      expect_identical(c(a$clusters, a$nobs), c(w$clusters, own[[n]]$nobs))
    }
    expect_identical(r$interval, c(lower = min(r$models$lower), upper = max(r$models$upper)))
    expect_true(all(r$models$p.adjusted >= r$models$p.value))
  }
})

test_that("p-values adjusted for the choice of the model are Westfall and Young's, by hand", {
  d <- wild_data()
  fe <- aw_panel(y ~ x1 + x2, d, index = ix)
  re <- aw_panel(y ~ x1 + x2 + reform, d, model = "random", index = ix)
  # The second set of units lacks H04, so its models leave one weight unused.
  part <- d[d$unit != "H04", ]
  less <- aw_panel(y ~ x1, part, index = ix)
  models <- list(fe, aw_panel(y ~ x1, d, index = ix), re, aw_panel(y ~ x1 + reform, d, model = "random", index = ix), less)
  data <- list(d, d, d, d, part)
  labels <- unique(as.character(d$unit))
  points <- arwad:::aw_panel_wild_points("webb")
  for (null in c(0, 0.7)) {
    set.seed(7)
    r <- aw_panel_robustness(fe, "x1", "x2", list(re, "without H04" = less), null, B = 199)
    expect_identical(r$models$clusters, c(9L, 9L, 9L, 9L, 8L))
    set.seed(7)
    W <- matrix(points[sample.int(6L, 199L * 9L, TRUE)], 199L, 9L, byrow = TRUE)
    # Row 1 is the sample: the t values relative to it are 1.
    T <- vapply(seq_along(models), function(k) {
      m <- wild_plain(models[[k]], data[[k]])
      at <- match(unique(m$u), labels)
      c(1, wild_slow(m, match("x1", m$names), null, m$u, W[, at], "WCR-S"))
    }, numeric(200L))
    P <- apply(T, 2L, function(v) vapply(v, function(one) mean(v >= one * (1 - 1e-9)), 0))
    p <- P[1L, ]
    o <- order(p)
    adjusted <- p
    for (i in seq_along(o)) {
      rest <- o[i:length(o)]
      adjusted[o[i]] <- max(mean(apply(P[, rest, drop = FALSE], 1L, min) <= p[o[i]]), if (i > 1L) adjusted[o[i - 1L]])
    }
    expect_equal(r$models$p.value, p, tolerance = 1e-12)
    expect_equal(r$models$p.adjusted, adjusted, tolerance = 1e-12)
  }
})

test_that("draws that differ only by rounding count as equal", {
  expect_identical(arwad:::aw_panel_counts(c(2, 2 + 1e-14, 0.5, 1 + 1e-8, Inf)), c(5L, 3L, 3L, 6L, 4L, 1L))
  # The variance of a draw can be 0, and by rounding slightly below.
  expect_silent(z <- arwad:::aw_panel_wild_ratio(rbind(c(1, 0, -1e-18, 0, 0), c(0, 2, 0, 0, -1e-18)), 2))
  expect_identical(z, c(Inf, Inf))
})

test_that("units, periods and the units that carry the sign are refits of the main model", {
  # Two of nine units carry a positive relation; the others have a weak negative one.
  d <- wild_data()
  d$y <- ifelse(d$unit %in% c("H02", "H08"), 2, -0.3) * d$x1 + 0.2 * d$x2 + d$y / 10
  for (model in c("within", "random")) {
    x <- aw_panel(y ~ x1 + x2, d, model = model, index = ix)
    r <- aw_panel_robustness(x, "x1", B = 99)
    refit <- function(e) coef(aw_panel(y ~ x1 + x2, e, model = model, index = ix))[["x1"]]
    for (p in names(r$periods)) expect_equal(r$periods[[p]], refit(d[d$yr != p, ]), tolerance = 1e-9)
    # (The jackknife keeps the variance components of random effects.)
    if (model == "within") for (u in names(r$units)) expect_equal(r$units[[u]], refit(d[d$unit != u, ]), tolerance = 1e-9)
    k <- length(r$turn$clusters)
    expect_true(k >= 1L && k <= 2L)
    expect_equal(r$turn$estimate, refit(d[!d$unit %in% r$turn$clusters, ]), tolerance = 1e-9)
    expect_true(sign(r$turn$estimate) != sign(coef(x)[["x1"]]))
    # No smaller set of the same units does it, one step before the last.
    if (k > 1L) {
      fewer <- utils::combn(as.character(unique(d$unit)), k - 1L, function(u) sign(refit(d[!d$unit %in% u, ])))
      expect_true(all(fewer == sign(coef(x)[["x1"]])))
    }
  }
  # A result that every unit supports.
  set.seed(1)
  e <- expand.grid(yr = 1:5, unit = 1:70)
  e$x1 <- stats::rnorm(350)
  e$y <- e$x1 + stats::rnorm(350) / 2
  r <- aw_panel_robustness(aw_panel(y ~ x1, e, index = ix), "x1", B = 99)
  expect_null(r$turn$clusters)
  expect_identical(r$turn$tried, 35L)
  expect_output(print(r), "The sign stays without    the 35 of 70 that support it most")
  # A regressor of one unit: no estimate without it.
  r <- aw_panel_robustness(aw_panel(y ~ x1 + first, d, index = ix), "first", B = 99)
  expect_true(is.na(r$units[["H01"]]) && is.na(r$models$without.min))
  expect_output(print(r), "Without one unit          no estimate without H01")
})

test_that("a unit with a dummy variable of its own can carry the sign", {
  d <- wild_data()
  d$x1 <- d$x1 * ifelse(d$unit %in% c("H01", "H02", "H03"), 4, 1)
  d$y <- ifelse(d$unit == "H01", 3, -1) * d$x1 + d$y / 10
  x <- aw_panel(y ~ x1 + first, d, index = ix)
  set.seed(1)
  r <- aw_panel_robustness(x, "x1", B = 99)
  expect_identical(r$turn$clusters, "H01")
  expect_equal(r$turn$estimate, r$units[["H01"]], tolerance = 1e-9)
  expect_true(r$turn$estimate < 0 && coef(x)[["x1"]] > 0)
  # Nor does it stop the search when the sign needs more than this unit.
  d$y <- ifelse(d$unit %in% c("H01", "H02", "H03"), 3, -1) * d$x1 + d$y / 10
  x <- aw_panel(y ~ x1 + first, d, index = ix)
  r <- aw_panel_robustness(x, "x1", B = 99)
  gone <- r$turn$clusters
  expect_true(length(gone) > 1L && "H01" %in% gone)
  expect_equal(r$turn$estimate, coef(aw_panel(y ~ x1, d[!d$unit %in% gone, ], index = ix))[["x1"]], tolerance = 1e-9)
})

test_that("the verdict follows from the intervals", {
  set.seed(4)
  d <- expand.grid(yr = 1:8, unit = sprintf("U%02d", 1:20))
  u <- as.integer(d$unit)
  d$z <- stats::rnorm(160)
  d$w <- stats::rnorm(160)
  d$x <- 2 * d$z + stats::rnorm(160) / 2
  run <- function(y, ...) {
    d$y <- y + stats::rnorm(20)[u] + stats::rnorm(160)
    set.seed(5)
    aw_panel_robustness(aw_panel(y ~ x + z + w, d, index = ix), "x", ..., B = 199)
  }
  r <- run(2 * d$x + d$z, c("z", "w"))
  expect_true(r$holds)
  expect_output(print(r), "Intervals with 0          none")
  expect_output(print(r), "The conclusion holds in all 4 models.")
  expect_output(print(run(2 * d$x + d$z)), "The conclusion holds in the main model.")
  # Without z, whose effect goes the other way, nothing or the opposite is left.
  r <- run(2 * d$x - 4.25 * d$z, "z")
  expect_false(r$holds)
  other <- r
  other$models$estimate[2L] <- -abs(r$models$estimate[2L])
  expect_output(print(other), "The conclusion depends on the model: 1 of 2 intervals contain 0.")
  # The same direction with an interval that contains 0: only the evidence is weaker.
  other$models$estimate[2L] <- abs(r$models$estimate[2L])
  expect_output(print(other), "The direction is the same in both models, but the evidence is not strong in all of them: 1 of 2 intervals contain 0.")
  expect_output(print(r), "The choice that matters   z: 1 of 1 models with it agree, 0 of 1 without")
  # An estimate that equals the hypothesis has no direction.
  none <- r
  none$models$estimate[2L] <- 0
  expect_output(print(none), "0 of 2 models have the opposite one")
  none$models[c("estimate", "lower", "upper")] <- list(c(0, 0), -Inf, Inf)
  expect_output(print(none), "it leaves the direction open")
  # The estimates decide the number of decimals, not one wide interval.
  wide <- r
  wide$models$upper[2L] <- 1e6
  expect_output(print(wide), sprintf("%.2f", r$models$estimate[1L]), fixed = TRUE)
  r <- run(2 * d$x - 8 * d$z, c("z", "w"))
  expect_false(r$holds)
  expect_output(print(r), "2 of 4 models have the opposite one")
  expect_output(print(r), "The conclusion depends on the model: 2 of 4 speak for the opposite.")
  expect_output(print(r), "The choice that matters   z: 2 of 2 models with it agree, 0 of 2 without")
  r <- run(d$z, "z")
  expect_false(r$holds)
  expect_output(print(r), "The main model's interval contains 0: it leaves the direction open.")
  # More than 16 models: the main one and the nine with the largest p-values.
  for (v in c("a", "b", "c")) d[[v]] <- stats::rnorm(160)
  d$y <- d$x + stats::rnorm(160)
  fe <- aw_panel(y ~ x + z + w + a + b + c, d, index = ix)
  r <- aw_panel_robustness(fe, "x", c("z", "w", "a", "b", "c"), B = 99)
  expect_identical(nrow(r$models), 32L)
  expect_output(print(r), "all 32 are in \\$models")
  expect_output(print(r), "More draws are better     at least B = 3200 for 32 models")
  # By default there are enough draws for the number of models.
  r <- aw_panel_robustness(fe, "x", c("z", "w"))
  expect_identical(r$B, 9999L)
  expect_false(any(grepl("More draws", utils::capture.output(print(r)))))
})

test_that("the figure shows every model and what it contains", {
  d <- wild_data()
  f <- y ~ x1 + x2
  fe <- aw_panel(f, d, index = ix)
  r <- aw_panel_robustness(fe, "x1", "x2", aw_panel(f, d, model = "random", index = ix), B = 99)
  expect_identical(colnames(r$choices), c("fixed effects", "random effects", "x2"))
  expect_identical(rownames(r$choices), rownames(r$models))
  expect_identical(unname(r$choices), cbind(c(TRUE, TRUE, FALSE, FALSE), c(FALSE, FALSE, TRUE, TRUE), c(TRUE, FALSE, TRUE, FALSE)))
  one <- aw_panel_robustness(fe, "x1", B = 99)
  expect_null(one$choices)
  # An interval without end stays inside the frame.
  one$models$upper <- Inf
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  before <- graphics::par(no.readonly = TRUE)
  expect_invisible(plot(r))
  expect_invisible(plot(one, xlab = "One model"))
  expect_identical(graphics::par(no.readonly = TRUE)[c("mar", "mfrow", "font.axis")], before[c("mar", "mfrow", "font.axis")])
})

test_that("models that occur twice count once, and wrong input is named", {
  d <- wild_data()
  fe <- aw_panel(y ~ x1 + x2, d, index = ix)
  r <- aw_panel_robustness(fe, "x1", "x2", list(fe, aw_panel(y ~ x1, d, index = ix), aw_panel(y ~ x1 + reform, d, index = ix)), B = 99)
  expect_identical(rownames(r$models), c("fixed effects", "fixed effects without x2", "fixed effects, y ~ x1 + reform"))
  expect_error(aw_panel_robustness(lm(y ~ x1, d), "x1"), "aw_panel")
  expect_error(aw_panel_robustness(fe, "x3"), "x1, x2")
  expect_error(aw_panel_robustness(fe, c("x1", "x2")), "one coefficient")
  expect_error(aw_panel_robustness(fe, "x1", "x1"), "other than x1: x2")
  expect_error(aw_panel_robustness(fe, "x1", also = lm(y ~ x1, d)), "also must be")
  expect_error(aw_panel_robustness(fe, "x1", also = aw_panel(x2 ~ x1, d, index = ix)), "same response")
  expect_error(aw_panel_robustness(fe, "x1", also = aw_panel(y ~ x1, d, "time", "random", ix)), "factor\\(yr\\)")
  expect_error(aw_panel_robustness(fe, "x1", also = aw_panel(y ~ x2, d, index = ix)), "no estimate in the model \"fixed effects, y ~ x2\"")
  expect_error(aw_panel_robustness(fe, "x1", null = NA), "null must be")
  expect_error(aw_panel_robustness(fe, "x1", level = 1), "between 0 and 1")
  expect_error(aw_panel_robustness(fe, "x1", B = 10), "B must be")
  expect_error(aw_panel_robustness(aw_panel(y ~ x1, d, model = "pooling", index = ix), "x1", cluster = d$yr), "one cluster")
  sub <- d[d$unit != "H04", ]
  expect_error(aw_panel_robustness(aw_panel(y ~ x1, sub, index = ix), "x1", also = fe, cluster = sub$state), "unit H04")
  big <- d
  for (i in 1:10) big[[paste0("z", i)]] <- stats::rnorm(nrow(d))
  x <- aw_panel(stats::reformulate(c("x1", paste0("z", 1:10)), "y"), big, index = ix)
  expect_error(aw_panel_robustness(x, "x1", paste0("z", 1:10)), "more than 256")
  # Factors and interactions are terms like any other; several regressors may be a factor's.
  d$size <- factor(rep(c("small", "medium", "large"), length.out = nrow(d)))
  r <- aw_panel_robustness(aw_panel(y ~ x1 + size + x1:x2, d, index = ix), "x1", c("size", "x1:x2"), B = 99)
  expect_identical(nrow(r$models), 4L)
  expect_error(aw_panel_robustness(aw_panel(y ~ x1 + size, d, index = ix), "sizesmall", "size"), "other than size: x1")
})
