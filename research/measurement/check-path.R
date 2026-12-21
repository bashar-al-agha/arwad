# Independent checks of path geometry and optimization in the installed package.
library(arwad)
effects <- getFromNamespace("aw_path_effects", "arwad")
psd <- getFromNamespace("aw_path_psd", "arwad")
pair <- getFromNamespace("aw_path_pair", "arwad")
set.seed(67116)
max_gap <- 0
for (i in 1:200) {
  box <- t(replicate(3, sort(runif(2, -0.96, 0.96))))
  got <- effects(box)[2:4, , drop = FALSE]
  # Optimize the projection itself at each corner. No polynomial roots.
  all_corners <- list()
  for (t in box[2, ]) for (u in box[3, ]) {
    f <- function(a, index) {
      b <- solve(matrix(c(1, a, a, 1), 2), c(t, u))
      c(b[2], b[1], a * b[2])[index]
    }
    all_corners[[length(all_corners) + 1L]] <- vapply(1:3, function(j) {
      range(f(box[1, 1], j), f(box[1, 2], j),
            optimize(f, box[1, ], index = j, tol = 1e-10)$objective,
            optimize(f, box[1, ], index = j, maximum = TRUE, tol = 1e-10)$objective)
    }, numeric(2))
  }
  ref <- t(apply(do.call(rbind, all_corners), 2L, range))
  max_gap <- max(max_gap, abs(got - ref))
}
cat("200 rectangles, maximum endpoint gap", format(max_gap, digits = 10), "\n")
stopifnot(max_gap < 1e-9)

# Check that each feasible triple survives the geometry restriction, and
# that each projected endpoint extends to at least one feasible triple.
# For a fixed first correlation c, maximize the determinant over x,y.
best_det <- function(c, x, y) {
  clamp <- function(a, r) max(r[1], min(r[2], a))
  det3 <- function(a, b) 1 - c^2 - a^2 - b^2 + 2 * a * b * c
  v <- c(vapply(x, function(a) det3(a, clamp(c * a, y)), numeric(1)),
         vapply(y, function(b) det3(clamp(c * b, x), b), numeric(1)))
  if (prod(x) <= 0 && prod(y) <= 0) v <- c(v, det3(0, 0))
  max(v)
}
minimum <- 1
for (i in 1:500) {
  s <- cov2cor(crossprod(matrix(rnorm(12), 4, 3)))
  truth <- s[upper.tri(s)]
  box <- cbind(pmax(truth - runif(3, 0, 0.8), -1), pmin(truth + runif(3, 0, 0.8), 1))
  g <- psd(box)
  stopifnot(!is.null(g), all(g[, 1] <= truth), all(g[, 2] >= truth))
  for (k in 1:3) for (z in g[k, ]) {
    v <- box[-k, , drop = FALSE]
    minimum <- min(minimum, best_det(z, v[1, ], v[2, ]))
  }
}
cat("500 triples, minimum attainable determinant at 3000 endpoints", minimum, "\n")
stopifnot(minimum > -1e-9)

# Unequal loadings, signed correlations, correlated errors and exact
# population moments. Never assume that the sample limits are equalities.
widest <- 0
for (i in 1:120) {
  g <- rep(c("X", "Y"), each = 3)
  rho <- runif(1, -0.90, 0.90)
  a <- runif(6, 0.2, 0.95)
  d <- runif(1, 0.01, 0.25)
  sign_vector <- sample(c(-1, 1), 6, TRUE)
  exact <- outer(a, a) * ifelse(outer(g, g, "=="), 1, rho)
  dimnames(exact) <- list(letters[1:6], letters[1:6])
  estimate <- pair(exact, exact, g)
  widest <- max(widest, diff(estimate))
  e <- sign_vector * sqrt(1 - a^2)
  observed <- exact + d * outer(e, e)
  robust <- pair(observed - d, observed + d, g)
  stopifnot(estimate[1] <= rho, estimate[2] >= rho,
            robust[1] <= rho, robust[2] >= rho)
}
cat("120 signed pairs, maximum exact population width", widest, "\n")
stopifnot(widest < 5e-12)
