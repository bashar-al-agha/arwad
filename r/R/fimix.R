# FIMIX-PLS, finite mixture PLS (Hahn, Johnson, Herrmann and Huber, 2002):
# docs/adr/0010-fimix-pls.md. aw_assess_fimix() and aw_assess_fimix_compare()
# are drop-ins for seminrExtras::assess_fimix() and assess_fimix_compare();
# the rules below are those the black-box probes of ADR-0010 established.

# One EM iteration's compiled part, on the construct scores: the M-step's
# weighted least squares for each structural equation (outer) and segment,
# with the residual variances floored at vfloor (100 * .Machine$double.eps),
# then the E-step's log densities log(pk[k]) + sum_j dnorm(log = TRUE), by
# segment (outer) and equation, and each row's maximum. post is the N x K
# posterior, pk the mixing proportions; XX holds the J equations' designs side
# by side (a column of ones, then the predictors; equation j in columns
# off[j] + 1 to off[j] + wid[j]) and YY the J endogenous scores. Each step is
# the reference's arithmetic, in its order (a column sum is sum(), as
# colSums() adds). The E-step's exponentials stay in R (aw_fimix_native()):
# R's vectorized exp() rounds some arguments near 0 differently from the C
# library's exp(), which native code calls (ADR-0010). A singular system makes
# solve() hand the call to GNU R, where it stops with solve()'s error, as in
# the reference. Returns one vector: the J x K variances, the P x K
# coefficients (each equation's block in XX's order), the N x K log
# densities and the N row maxima, each column-major.
aw_fimix_step <- function(post, pk, XX, YY, off, wid, vfloor) {
  N <- nrow(post)
  K <- ncol(post)
  J <- ncol(YY)
  P <- ncol(XX)
  beta <- matrix(0, P, K)
  vv <- matrix(0, J, K)
  MU <- matrix(0, N, J * K)
  wr <- numeric(N)
  for (j in 1:J) {
    p <- wid[j]
    o <- off[j]
    x <- matrix(0, N, p)
    for (cc in 1:p) {
      for (i in 1:N) x[i, cc] <- XX[i, o + cc]
    }
    y <- YY[, j]
    for (k in 1:K) {
      xw <- matrix(0, N, p)
      for (cc in 1:p) {
        for (i in 1:N) xw[i, cc] <- x[i, cc] * post[i, k]
      }
      b <- solve(crossprod(xw, x), crossprod(xw, y))
      mu <- x %*% b
      cj <- (j - 1L) * K + k
      for (i in 1:N) {
        r <- y[i] - mu[i, 1]
        wr[i] <- post[i, k] * (r * r)
        MU[i, cj] <- mu[i, 1]
      }
      vv[j, k] <- max(sum(wr) / sum(post[, k]), vfloor)
      for (cc in 1:p) beta[o + cc, k] <- b[cc, 1]
    }
  }
  lf <- matrix(0, N, K)
  for (k in 1:K) {
    lp <- log(pk[k])
    for (i in 1:N) lf[i, k] <- lp
    for (j in 1:J) {
      s <- sqrt(vv[j, k])
      cj <- (j - 1L) * K + k
      for (i in 1:N) lf[i, k] <- lf[i, k] + dnorm(YY[i, j], MU[i, cj], s, TRUE)
    }
  }
  mx <- numeric(N)
  for (i in 1:N) {
    m <- lf[i, 1]
    for (k in 1:K) {
      if (lf[i, k] > m) m <- lf[i, k]
    }
    mx[i] <- m
  }
  c(vv, beta, lf, mx)
}

aw_fimix_unit <- function() {
  if (is.null(aw_state$fimix)) aw_state$fimix <- aw_compile(aw_fimix_step, name = "aw_fimix")
  aw_state$fimix
}

# The structural equations as the reference sets them up: one per endogenous
# construct, in the order the targets first appear in smMatrix, each with an
# intercept and its predictors in smMatrix's order.
aw_fimix_setup <- function(seminr_model) {
  S <- seminr_model$construct_scores
  sm <- seminr_model$smMatrix
  targets <- unique(sm[, "target"])
  preds <- lapply(targets, function(t) sm[sm[, "target"] == t, "source"])
  X <- lapply(preds, function(p) {
    x <- cbind(1, S[, p, drop = FALSE])
    colnames(x) <- c("(Intercept)", p)
    x
  })
  wid <- vapply(X, ncol, 1L)
  list(S = S, targets = targets, preds = preds, X = X, Y = lapply(targets, function(t) S[, t]),
       XX = do.call(cbind, unname(X)), YY = S[, targets, drop = FALSE],
       XXn = unname(do.call(cbind, unname(X))), YYn = unname(S[, targets, drop = FALSE]),
       off = as.integer(c(0L, cumsum(wid))[seq_along(wid)]), wid = as.integer(wid),
       N = nrow(S), J = length(targets))
}

# The same EM run in R, vectorized as the reference computes it: the path
# without a compiler, and the plain path of the tests.
aw_fimix_plain <- function(st, M, max_iter, tol) {
  X <- st$X
  Y <- st$Y
  N <- st$N
  J <- st$J
  K <- ncol(M)
  post <- M / rowSums(M)
  nk <- colSums(post)
  ll_old <- -Inf
  conv <- FALSE
  for (it in seq_len(max_iter)) {
    beta <- vector("list", J)
    vv <- matrix(0, J, K)
    for (j in seq_len(J)) {
      beta[[j]] <- vector("list", K)
      for (k in seq_len(K)) {
        w <- post[, k]
        xw <- X[[j]] * w
        b <- solve(crossprod(xw, X[[j]]), crossprod(xw, Y[[j]]))
        beta[[j]][[k]] <- b
        r <- Y[[j]] - as.vector(X[[j]] %*% b)
        vv[j, k] <- max(sum(w * r^2) / sum(w), 100 * .Machine$double.eps)
      }
    }
    pk <- nk / N
    logf <- matrix(0, N, K)
    for (k in seq_len(K)) {
      logf[, k] <- log(pk[k])
      for (j in seq_len(J)) {
        logf[, k] <- logf[, k] + stats::dnorm(Y[[j]], as.vector(X[[j]] %*% beta[[j]][[k]]), sqrt(vv[j, k]), log = TRUE)
      }
    }
    lse <- apply(logf, 1L, function(x) {
      mx <- max(x)
      mx + log(sum(exp(x - mx)))
    })
    ll <- sum(lse)
    post <- pmax(exp(logf - lse), .Machine$double.eps)
    post <- post / rowSums(post)
    nk <- colSums(post)
    if (abs(ll - ll_old) < tol) {
      conv <- TRUE
      break
    }
    ll_old <- ll
  }
  list(it = it, conv = conv, ll = ll, pk = pk, vv = vv,
       beta = lapply(seq_len(K), function(k) unlist(lapply(beta, function(bj) bj[[k]][, 1L]), use.names = FALSE)),
       post = post)
}

# The same EM run with each iteration's regressions and log densities
# compiled (aw_fimix_step()); the rest is the plain run's vectorized R code.
aw_fimix_native <- function(st, M, max_iter, tol) {
  N <- st$N
  J <- st$J
  K <- ncol(M)
  P <- ncol(st$XX)
  XX <- st$XXn
  YY <- st$YYn
  vfloor <- 100 * .Machine$double.eps
  i_b <- J * K + seq_len(P * K)
  i_lf <- J * K + P * K + seq_len(N * K)
  i_mx <- J * K + P * K + N * K + seq_len(N)
  step <- aw_fimix_unit()
  post <- M / rowSums(M)
  nk <- colSums(post)
  ll_old <- -Inf
  conv <- FALSE
  for (it in seq_len(max_iter)) {
    pk <- nk / N
    o <- step(post, pk, XX, YY, st$off, st$wid, vfloor)
    lf <- matrix(o[i_lf], N, K)
    mx <- o[i_mx]
    lse <- mx + log(rowSums(exp(lf - mx)))
    ll <- sum(lse)
    post <- pmax(exp(lf - lse), .Machine$double.eps)
    post <- post / rowSums(post)
    nk <- colSums(post)
    if (abs(ll - ll_old) < tol) {
      conv <- TRUE
      break
    }
    ll_old <- ll
  }
  B <- matrix(o[i_b], P, K)
  list(it = it, conv = conv, ll = ll, pk = pk, vv = matrix(o[seq_len(J * K)], J, K),
       beta = lapply(seq_len(K), function(k) B[, k]), post = post)
}

# One start: the reference wraps solve() in tryCatch() and gives up a start
# whose system is singular; any other error stops the analysis, as there.
aw_fimix_start <- function(st, M, max_iter, tol, native) {
  tryCatch(if (native) aw_fimix_native(st, M, max_iter, tol) else aw_fimix_plain(st, M, max_iter, tol),
           error = function(e) {
             if (!aw_fimix_solve_error(e)) stop(e)
             list(conv = FALSE, failed = conditionMessage(e))
           })
}

aw_fimix_solve_error <- function(e) {
  cl <- conditionCall(e)
  !is.null(cl) && is.call(cl) && is.name(cl[[1L]]) && as.character(cl[[1L]]) %in% c("solve", "solve.default")
}

aw_fimix_check_model <- function(seminr_model, fun) {
  if (!inherits(seminr_model, "seminr_model") || is.null(seminr_model$construct_scores) || is.null(seminr_model$smMatrix)) {
    stop(sprintf("%s() needs a model estimated by seminr::estimate_pls().", fun), call. = FALSE)
  }
}

aw_fimix_check_args <- function(nstart, max_iter, stop_criterion) {
  if (!is.numeric(nstart) || length(nstart) != 1L || !is.finite(nstart) || nstart < 1) {
    stop("nstart must be an integer >= 1.", call. = FALSE)
  }
  if (!is.numeric(max_iter) || length(max_iter) != 1L || !is.finite(max_iter) || max_iter < 1) {
    stop("max_iter must be a number >= 1.", call. = FALSE)
  }
  if (!is.numeric(stop_criterion) || length(stop_criterion) != 1L || is.na(stop_criterion)) {
    stop("stop_criterion must be a number.", call. = FALSE)
  }
}

aw_fimix_k_ok <- function(K) is.numeric(K) && length(K) == 1L && is.finite(K) && K >= 2 && K == round(K)

aw_fimix_impl <- function(seminr_model, K, nstart, max_iter, stop_criterion, seed, native) {
  st <- aw_fimix_setup(seminr_model)
  N <- st$N
  J <- st$J
  if (N < 10 * K) {
    warning(sprintf("Sample size (%d) may be too small for K = %d segments. Minimum ~10 observations per segment recommended.",
                    N, K), call. = FALSE)
  }
  mi <- length(seq_len(max_iter))
  native <- native && aw_can_run("aw_fimix")
  set.seed(seed)
  done <- 0L
  runs <- vector("list", length(seq_len(nstart)))
  for (s in seq_len(nstart)) {
    done <- done + 1L
    M <- matrix(stats::rexp(N * K), N, K)
    runs[[s]] <- aw_fimix_start(st, M, mi, stop_criterion, native)
  }
  conv <- vapply(runs, function(r) isTRUE(r$conv), logical(1))
  if (!any(conv)) {
    warning(sprintf("FIMIX-PLS did not converge for K = %d in any of %d random starts. Consider reducing K or increasing max_iter.",
                    K, length(runs)), call. = FALSE)
    return(NULL)
  }
  best <- NULL
  for (r in runs[conv]) if (is.null(best) || r$ll > best$ll) best <- r
  segn <- paste0("Segment_", seq_len(K))
  post <- best$post
  dimnames(post) <- list(NULL, segn)
  assign <- apply(post, 1L, which.max)
  cn <- colnames(st$S)
  off <- st$off
  paths <- lapply(seq_len(K), function(k) {
    P <- matrix(0, length(cn), length(cn), dimnames = list(cn, cn))
    for (j in seq_len(J)) P[st$preds[[j]], st$targets[j]] <- best$beta[[k]][off[j] + seq_len(st$wid[j])[-1L]]
    P
  })
  ints <- lapply(seq_len(K), function(k) {
    stats::setNames(vapply(seq_len(J), function(j) best$beta[[k]][off[j] + 1L], 0), st$targets)
  })
  vv <- best$vv
  dimnames(vv) <- list(st$targets, segn)
  npar <- K * (sum(lengths(st$preds) + 1L) + J) + (K - 1)
  ll <- best$ll
  pp <- pmax(post, .Machine$double.eps)
  EN <- 1 - (-sum(pp * log(pp))) / (N * log(K))
  ic <- c(lnL = ll, AIC = -2 * ll + 2 * npar, AIC3 = -2 * ll + 3 * npar, AIC4 = -2 * ll + 4 * npar,
          BIC = -2 * ll + log(N) * npar, CAIC = -2 * ll + (log(N) + 1) * npar,
          HQ = -2 * ll + 2 * log(log(N)) * npar, MDL5 = -2 * ll + 5 * npar * log(N), EN = EN)
  out <- list(K = K, segment_proportions = stats::setNames(best$pk, segn),
              segment_sizes = stats::setNames(tabulate(assign, K), segn), posterior = post,
              segment_assignment = assign, segment_paths = paths, segment_intercepts = ints,
              segment_variances = vv, log_likelihood = ll, n_parameters = npar, info_criteria = ic,
              converged = best$conv, iterations = best$it, n_starts_completed = done,
              pls_model = seminr_model, n_obs = N)
  class(out) <- c("fimix_analysis", "list")
  out
}

#' FIMIX-PLS: unobserved heterogeneity in a PLS-SEM structural model
#'
#' Runs FIMIX-PLS (finite mixture partial least squares; Hahn, Johnson,
#' Herrmann and Huber, 2002) on a model estimated by `seminr`, as
#' `seminrExtras::assess_fimix()` 1.0.4 does, with the same arguments,
#' defaults and result, bit for bit (class `fimix_analysis`), except the MDL5
#' criterion (see Details). Each EM iteration's regressions and densities run
#' as compiled native code.
#'
#' The structural model's construct scores are treated as a mixture of `K`
#' segments, each with its own intercepts, path coefficients and residual
#' variances; the EM algorithm assigns each case a probability of belonging
#' to each segment. Following `seminrExtras` 1.0.4: `set.seed(seed)`, then
#' `nstart` starts, each from exponential draws normalized by row; a residual
#' variance is never below `100 * .Machine$double.eps` and a posterior
#' probability never below `.Machine$double.eps` before the rows are
#' renormalized; a start stops when the log-likelihood changes by less than
#' `stop_criterion`. The solution with the highest log-likelihood among the
#' starts that converged is returned; a start whose weighted regression is
#' singular is given up. `info_criteria` holds lnL, AIC, AIC3, AIC4, BIC,
#' CAIC, HQ, MDL5 and the normed entropy EN. MDL5 is the minimum description
#' length with factor 5 of the FIMIX-PLS literature,
#' `-2 * lnL + 5 * n_parameters * log(N)`, matching published SmartPLS 4 output;
#' `seminrExtras` 1.0.4 penalises each parameter by `log(N) / 2` instead, a
#' tenth of that, which is the only value in which the results differ
#' (ADR-0010, decision 6).
#'
#' Load `seminrExtras` for its `print()`, `summary()` and `plot()` methods.
#'
#' @param seminr_model A model estimated by [seminr::estimate_pls()].
#' @param K The number of segments, a whole number of at least 2.
#' @param nstart The number of random starts.
#' @param max_iter The maximum number of EM iterations per start.
#' @param stop_criterion The change in log-likelihood below which a start has
#'   converged.
#' @param seed The seed given to [set.seed()] before the first start.
#' @return An object of class `fimix_analysis`, as `seminrExtras::assess_fimix()`
#'   returns it; `NULL`, with a warning, when no start converged.
#' @references Hahn, C., Johnson, M. D., Herrmann, A., & Huber, F. (2002).
#'   Capturing customer heterogeneity using a finite mixture PLS approach.
#'   *Schmalenbach Business Review*, 54, 243-269.
#'
#'   Sarstedt, M., Becker, J.-M., Ringle, C. M., & Schwaiger, M. (2011).
#'   Uncovering and treating unobserved heterogeneity with FIMIX-PLS: Which
#'   model selection criterion provides an appropriate number of segments?
#'   *Schmalenbach Business Review*, 63, 34-62.
#' @seealso [aw_assess_fimix_compare()] to compare several numbers of segments.
#' @examples
#' \donttest{
#' if (requireNamespace("seminr", quietly = TRUE)) {
#'   mm <- seminr::constructs(
#'     seminr::composite("Image", seminr::multi_items("IMAG", 1:5)),
#'     seminr::composite("Expectation", seminr::multi_items("CUEX", 1:3)),
#'     seminr::composite("Value", seminr::multi_items("PERV", 1:2)),
#'     seminr::composite("Satisfaction", seminr::multi_items("CUSA", 1:3)),
#'     seminr::composite("Loyalty", seminr::multi_items("CUSL", 1:3)))
#'   sm <- seminr::relationships(
#'     seminr::paths(from = "Image", to = c("Expectation", "Satisfaction", "Loyalty")),
#'     seminr::paths(from = "Expectation", to = c("Value", "Satisfaction")),
#'     seminr::paths(from = "Value", to = "Satisfaction"),
#'     seminr::paths(from = "Satisfaction", to = "Loyalty"))
#'   pls <- seminr::estimate_pls(seminr::mobi, mm, sm)
#'   fit <- aw_assess_fimix(pls, K = 2, nstart = 5)
#'   fit$segment_proportions
#'   fit$info_criteria
#' }
#' }
#' @export
aw_assess_fimix <- function(seminr_model, K = 2, nstart = 10, max_iter = 5000, stop_criterion = 1e-6, seed = 123) {
  aw_fimix_check_model(seminr_model, "aw_assess_fimix")
  if (!aw_fimix_k_ok(K)) stop("K must be an integer >= 2.", call. = FALSE)
  aw_fimix_check_args(nstart, max_iter, stop_criterion)
  aw_fimix_impl(seminr_model, K, nstart, max_iter, stop_criterion, seed, native = TRUE)
}

#' FIMIX-PLS for several numbers of segments
#'
#' Runs [aw_assess_fimix()] for each number of segments in `K_range`, as
#' `seminrExtras::assess_fimix_compare()` 1.0.4 does, and returns the same
#' object bit for bit (class `fimix_comparison`), except MDL5 (see
#' [aw_assess_fimix()]): the solutions that converged and a table of the
#' information criteria, one row per K (`NA` where no start converged). Each
#' K starts from `set.seed(seed)`. Sarstedt, Becker, Ringle and Schwaiger
#' (2011) recommend considering AIC3 and CAIC jointly; EN shows how clearly
#' the segments separate, not how many there are.
#'
#' @inheritParams aw_assess_fimix
#' @param K_range The numbers of segments to compare, whole numbers of at
#'   least 2.
#' @return An object of class `fimix_comparison` with `solutions` (named
#'   `"K2"`, `"K3"`, ...), `fit_table`, `K_range` and `pls_model`.
#' @references Sarstedt, M., Becker, J.-M., Ringle, C. M., & Schwaiger, M.
#'   (2011). Uncovering and treating unobserved heterogeneity with FIMIX-PLS:
#'   Which model selection criterion provides an appropriate number of
#'   segments? *Schmalenbach Business Review*, 63, 34-62.
#' @seealso [aw_assess_fimix()].
#' @export
aw_assess_fimix_compare <- function(seminr_model, K_range = 2:5, nstart = 10, max_iter = 5000,
                                    stop_criterion = 1e-6, seed = 123) {
  aw_fimix_check_model(seminr_model, "aw_assess_fimix_compare")
  if (!is.numeric(K_range) || length(K_range) == 0L || !all(is.finite(K_range)) || any(K_range < 2) ||
      any(K_range != round(K_range))) {
    stop("K_range must be a vector of integers >= 2.", call. = FALSE)
  }
  aw_fimix_check_args(nstart, max_iter, stop_criterion)
  aw_fimix_compare_impl(seminr_model, K_range, nstart, max_iter, stop_criterion, seed, native = TRUE)
}

aw_fimix_compare_impl <- function(seminr_model, K_range, nstart, max_iter, stop_criterion, seed, native) {
  crit <- c("lnL", "AIC", "AIC3", "AIC4", "BIC", "CAIC", "HQ", "MDL5", "EN")
  sols <- list()
  rows <- matrix(NA_real_, length(K_range), length(crit) + 1L, dimnames = list(NULL, c("K", crit)))
  for (i in seq_along(K_range)) {
    k <- K_range[i]
    f <- aw_fimix_impl(seminr_model, k, nstart, max_iter, stop_criterion, seed, native)
    rows[i, "K"] <- k
    if (!is.null(f)) {
      sols[[paste0("K", k)]] <- f
      rows[i, crit] <- f$info_criteria[crit]
    }
  }
  out <- list(solutions = sols, fit_table = as.data.frame(rows), K_range = K_range, pls_model = seminr_model)
  class(out) <- c("fimix_comparison", "list")
  out
}
