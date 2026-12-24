# The Gaussian copula approach to endogeneity in PLS-SEM (Park & Gupta, 2012;
# Hult et al., 2018), with the adjusted ECDF estimator and the general
# framework of Liengaard, Becker, Bennedsen, Heiler, Taylor and Ringle (2025),
# which the project lead's PLS-SEM protocol (rule 84) prescribes. ADR-0012.

# The adjusted ECDF (Liengaard et al., 2025, Eq. 9): 1 / (2n) + (n - 1) / n
# times the empirical CDF, so that its largest value is (n - 0.5) / n.
aw_copula_ecdf <- function(x) {
  n <- length(x)
  1 / (2 * n) + (n - 1) / n * (rank(x, ties.method = "max") / n)
}

# The copula control functions of the endogenous regressors P given the
# continuous exogenous regressors W (Eq. 17): with C = qnorm(F4(.)) of every
# column of (P, W) and S their covariance matrix, C %*% solve(S)[, P columns].
# Computed within each category of the discrete regressors Z (Eq. 21): one
# block of columns per category, zero outside it.
aw_copula_terms <- function(P, W, groups, levs) {
  dP <- ncol(P)
  out <- matrix(0, nrow(P), dP * length(levs))
  for (g in seq_along(levs)) {
    r <- which(groups == levs[g])
    C <- apply(cbind(P[r, , drop = FALSE], W[r, , drop = FALSE]), 2L, function(x) stats::qnorm(aw_copula_ecdf(x)))
    C <- matrix(C, length(r))
    out[r, (g - 1L) * dP + seq_len(dP)] <- C %*% solve(stats::cov(C))[, seq_len(dP), drop = FALSE]
  }
  out
}

# The categories of an equation's discrete regressors in a sample: each
# regressor's values numbered in increasing order (standardized scores move
# between resamples), combined.
aw_copula_groups <- function(S, disc) {
  if (!length(disc)) return(rep("", nrow(S)))
  key <- vapply(disc, function(v) match(S[, v], sort(unique(S[, v]))), integer(nrow(S)))
  do.call(paste, c(as.data.frame(matrix(key, nrow(S))), sep = ":"))
}

# One structural equation with its copula terms: OLS with an intercept of the
# target's scores on its predictors' scores and the copula terms (Eq. 19/20).
# Returns the coefficients without the intercept, predictors first; NA when
# a resample lacks a category of the discrete regressors, a category's
# copula transforms have no covariance matrix (fewer than two distinct cases)
# or a singular one, or the regression is rank deficient.
aw_copula_fit <- function(S, eq) {
  na <- rep(NA_real_, length(eq$preds) + length(eq$endo) * length(eq$levels))
  groups <- aw_copula_groups(S, eq$disc)
  if (!identical(sort(unique(groups)), eq$levels)) return(na)
  C <- tryCatch(aw_copula_terms(S[, eq$endo, drop = FALSE], S[, eq$exo, drop = FALSE], groups, eq$levels),
                error = function(e) NULL)
  if (is.null(C) || !all(is.finite(C))) return(na)
  X <- cbind(1, S[, eq$preds, drop = FALSE], C)
  fit <- tryCatch(stats::.lm.fit(X, S[, eq$target]), error = function(e) NULL)
  if (is.null(fit) || fit$rank < ncol(X)) return(na)
  fit$coefficients[-1L]
}

# Normality tests with estimated mean and variance (composite hypothesis):
# Cramer-von Mises W2 and Anderson-Darling A2, with p-values from the
# approximations of D'Agostino and Stephens (1986, Table 4.9) applied to the
# modified statistics W2 (1 + 0.5 / n) and A2 (1 + 0.75 / n + 2.25 / n^2);
# the statistics are reported unmodified, as nortest reports them.
aw_normality <- function(x) {
  x <- sort(x[!is.na(x)])
  n <- length(x)
  if (n < 3L || stats::sd(x) == 0) return(c(CvM = NA_real_, CvM_p = NA_real_, AD = NA_real_, AD_p = NA_real_))
  p <- stats::pnorm((x - mean(x)) / stats::sd(x))
  i <- seq_len(n)
  w2 <- 1 / (12 * n) + sum((p - (2 * i - 1) / (2 * n))^2)
  w <- w2 * (1 + 0.5 / n)
  pw <- if (w < 0.0275) 1 - exp(-13.953 + 775.5 * w - 12542.61 * w^2)
        else if (w < 0.051) 1 - exp(-5.903 + 179.546 * w - 1515.29 * w^2)
        else if (w < 0.092) exp(0.886 - 31.62 * w + 10.897 * w^2)
        else exp(1.111 - 34.242 * w + 12.832 * w^2)
  # The logs of the normal probabilities on the log scale, as nortest takes
  # them (finite for far outliers, where log(1 - p) is -Inf).
  z <- (x - mean(x)) / stats::sd(x)
  a2 <- -n - mean((2 * i - 1) * (stats::pnorm(z, log.p = TRUE) + rev(stats::pnorm(-z, log.p = TRUE))))
  a <- a2 * (1 + 0.75 / n + 2.25 / n^2)
  pa <- if (a < 0.2) 1 - exp(-13.436 + 101.14 * a - 223.73 * a^2)
        else if (a < 0.34) 1 - exp(-8.318 + 42.796 * a - 59.938 * a^2)
        else if (a < 0.6) exp(0.9177 - 4.279 * a - 1.38 * a^2)
        else exp(1.2937 - 5.709 * a + 0.0186 * a^2)
  # Far in the tails the p-values are held at nortest's floors: 7.37e-10 for
  # W* above 1.1 (where the approximation turns upwards beyond 1.334) and
  # 3.7e-24 for A* above 10.
  if (w > 1.1) pw <- 7.37e-10
  if (!is.finite(a) || a > 10) pa <- 3.7e-24
  c(CvM = w2, CvM_p = min(max(pw, 0), 1), AD = a2, AD_p = min(max(pa, 0), 1))
}

# The equations to correct: endogenous given as "source -> target" strings or
# as a seminr relationships() matrix; every source must be a predictor of its
# target, and no interaction term may be endogenous.
aw_copula_equations <- function(model, endogenous, discrete) {
  sm <- model$smMatrix
  if (is.character(endogenous) && is.null(dim(endogenous))) {
    parts <- strsplit(endogenous, "->", fixed = TRUE)
    if (!all(lengths(parts) == 2L)) stop("endogenous must hold paths written \"source -> target\".", call. = FALSE)
    src <- trimws(vapply(parts, `[`, "", 1L))
    tgt <- trimws(vapply(parts, `[`, "", 2L))
  } else if (is.matrix(endogenous) && all(c("source", "target") %in% colnames(endogenous))) {
    src <- unname(endogenous[, "source"])
    tgt <- unname(endogenous[, "target"])
  } else {
    stop("endogenous must be paths written \"source -> target\" or a seminr::relationships() object.", call. = FALSE)
  }
  if (!length(src)) stop("endogenous names no path.", call. = FALSE)
  bad <- !paste(src, tgt) %in% paste(sm[, "source"], sm[, "target"])
  if (any(bad)) stop("Not a path of the structural model: ", paste(src[bad], "->", tgt[bad], collapse = ", "), call. = FALSE)
  if (any(grepl("*", src, fixed = TRUE))) stop("An interaction term cannot be an endogenous regressor.", call. = FALSE)
  if (any(discrete %in% src)) stop("A discrete regressor cannot be endogenous.", call. = FALSE)
  lapply(unique(tgt), function(t) {
    preds <- unname(sm[sm[, "target"] == t, "source"])
    endo <- preds[preds %in% src[tgt == t]]
    other <- setdiff(preds, endo)
    list(target = t, preds = preds, endo = endo, disc = intersect(other, discrete),
         exo = other[!grepl("*", other, fixed = TRUE) & !other %in% discrete])
  })
}

# Each resample's construct scores from the compiled engine's weights: the
# resample's indicators standardized, one matrix-vector product per construct
# (as MICOM computes them). NULL rows mark resamples the engine could not
# estimate.
aw_copula_scores <- function(spec, blocks, cons, rows, w) {
  Z <- scale(spec$X[rows, , drop = FALSE])
  S <- matrix(0, length(rows), length(cons), dimnames = list(NULL, cons))
  for (j in seq_along(cons)) S[, j] <- drop(Z[, blocks[[j]], drop = FALSE] %*% w[blocks[[j]]])
  S
}

aw_copula_impl <- function(model, endogenous, discrete, nboot, seed, alpha, native) {
  eqs <- aw_copula_equations(model, endogenous, discrete)
  S0 <- model$construct_scores
  eqs <- lapply(eqs, function(e) {
    e$levels <- sort(unique(aw_copula_groups(S0, e$disc)))
    e
  })
  labels <- unlist(lapply(eqs, function(e) {
    ng <- length(e$levels)
    cp <- if (ng == 1L) paste0("copula(", e$endo, ")") else
      paste0("copula(", rep(e$endo, ng), ")[group ", rep(seq_len(ng), each = length(e$endo)), "]")
    paste(e$target, "<-", c(e$preds, cp))
  }))
  est <- unlist(lapply(eqs, function(e) aw_copula_fit(S0, e)))
  if (anyNA(est)) {
    stop("The corrected equations cannot be estimated on the model's scores: a copula transform's covariance matrix is ",
         "singular or the regression is rank deficient.", call. = FALSE)
  }
  # The same equations without copula terms (the PLS path coefficients).
  unc <- unlist(lapply(eqs, function(e) {
    f <- stats::.lm.fit(cbind(1, S0[, e$preds, drop = FALSE]), S0[, e$target])$coefficients[-1L]
    c(f, rep(NA_real_, length(e$endo) * length(e$levels)))
  }))
  n <- nrow(S0)
  if (is.null(seed)) seed <- sample.int(100000, 1)
  # The resamples of aw_boot_pls(); the caller's random-number state is kept.
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  idx <- matrix(0L, n, nboot)
  for (b in seq_len(nboot)) {
    set.seed(seed + b)
    idx[, b] <- sample.int(n, replace = TRUE)
  }
  if (had) assign(".Random.seed", old, envir = globalenv()) else rm(".Random.seed", envir = globalenv())
  boot <- matrix(NA_real_, nboot, length(est))
  # The equations use composite scores, which do not depend on consistent
  # PLS's rho_A, so a resample whose consistent-PLS estimate is undefined or
  # inadmissible is kept (weights only from the engine; seminr's warning is
  # muffled).
  # The PLS-SEM engine's kernel estimates the resamples of the models it
  # takes: compiled when native (and the toolchain is there), else the same
  # kernel in R, so both give the same draws on every platform. A resample
  # with a constant indicator cannot be standardized; it is left out before
  # the kernel sees it. Other models are re-estimated with seminr.
  spec <- tryCatch(aw_pls_spec(model), error = function(e) NULL)
  if (!is.null(spec) && is.null(spec$stage1)) {
    spec$wonly <- 1L
    cons <- model$constructs
    blocks <- lapply(seq_along(cons), function(j) which(spec$blk == j))
    usable <- vapply(seq_len(nboot), function(b) all(apply(spec$X[idx[, b], , drop = FALSE], 2L, stats::var) > 0), NA)
    W <- matrix(NA_real_, nboot, length(spec$items))
    if (any(usable)) {
      run <- if (native && aw_can_run("aw_pls")) {
        aw_micom_kernel(spec, idx[, usable, drop = FALSE], length(spec$items))
      } else {
        aw_pls_call(aw_pls_kernel, spec, idx[, usable, drop = FALSE])
      }
      W[usable, ] <- run
    }
    for (b in which(usable)) {
      if (!all(is.finite(W[b, ]))) next
      S <- aw_copula_scores(spec, blocks, cons, idx[, b], W[b, ])
      boot[b, ] <- unlist(lapply(eqs, function(e) aw_copula_fit(S, e)))
    }
    engine <- if (native && aw_can_run("aw_pls")) "compiled" else "R"
  } else {
    engine <- "seminr"
    st <- model$settings
    for (b in seq_len(nboot)) {
      bm <- tryCatch(withCallingHandlers(suppressMessages(seminr::estimate_pls(
        data = model$rawdata[idx[, b], ], measurement_model = model$measurement_model,
        structural_model = model$structural_model, inner_weights = st$inner_weights, missing = st$missing,
        missing_value = st$missing_value, maxIt = st$maxIt, stopCriterion = st$stopCriterion)),
        warning = function(w) if (grepl("PLSc solution is inadmissible", conditionMessage(w), fixed = TRUE)) {
          invokeRestart("muffleWarning")
        }), error = function(e) NULL)
      if (!is.null(bm)) boot[b, ] <- unlist(lapply(eqs, function(e) aw_copula_fit(bm$construct_scores, e)))
    }
  }
  ok <- stats::complete.cases(boot)
  if (sum(ok) < 2L) stop("Fewer than two bootstrap resamples could be estimated.", call. = FALSE)
  B <- boot[ok, , drop = FALSE]
  se <- apply(B, 2L, stats::sd)
  tv <- est / se
  coef <- data.frame(Path = labels, Uncorrected = unc, Estimate = est, Boot_Mean = colMeans(B), Boot_SD = se, T_Value = tv,
                     P_Value = 2 * stats::pt(-abs(tv), df = n - 1L),
                     lo = apply(B, 2L, stats::quantile, probs = alpha / 2, names = FALSE),
                     hi = apply(B, 2L, stats::quantile, probs = 1 - alpha / 2, names = FALSE),
                     check.names = FALSE)
  names(coef)[8:9] <- c(paste0(alpha / 2 * 100, "% CI"), paste0((1 - alpha / 2) * 100, "% CI"))
  # Per equation: the joint bootstrapped Wald test of its copula terms, and
  # the normality tests of its continuous regressors.
  at <- 0L
  wald <- norm <- list()
  for (e in eqs) {
    k <- sum(startsWith(labels, paste(e$target, "<- ")))
    cp <- at + seq.int(length(e$preds) + 1L, k)
    g <- est[cp]
    V <- stats::cov(B[, cp, drop = FALSE])
    stat <- tryCatch(drop(t(g) %*% solve(V, g)), error = function(err) NA_real_)
    wald[[e$target]] <- c(Wald = stat, df = length(cp), P_Value = stats::pchisq(stat, length(cp), lower.tail = FALSE))
    vars <- c(e$endo, e$exo)
    norm[[e$target]] <- data.frame(Regressor = vars, Role = ifelse(vars %in% e$endo, "endogenous", "exogenous"),
                                   do.call(rbind, lapply(vars, function(v) aw_normality(S0[, v]))), row.names = NULL)
    at <- at + k
  }
  colnames(boot) <- labels
  out <- list(coefficients = coef, wald = do.call(rbind, wald), normality = norm, bootstrap = boot, nboot = nboot, boots = sum(ok),
              seed = seed, alpha = alpha, native = engine == "compiled")
  class(out) <- "aw_copula"
  out
}

#' Gaussian copula test and correction for endogeneity in PLS-SEM
#'
#' Adds Gaussian copula control functions for the structural paths named in
#' `endogenous` and bootstraps the corrected structural equations, as the
#' PLS-SEM Primer (Hair et al., 4th ed., pp. 291-293) prescribes with the
#' adjusted estimator of Liengaard et al. (2025): each regressor's copula
#' transform is `qnorm()` of the adjusted empirical CDF
#' `1 / (2n) + (n - 1) / n * ECDF`; the control functions of the endogenous
#' regressors account for the equation's other continuous regressors through
#' the inverse covariance matrix of all copula transforms (their Eq. 17), and
#' are computed within each category of the regressors named in `discrete`
#' (Eq. 21); each corrected equation is an OLS regression with an intercept
#' on the model's construct scores (Eq. 19 and 20).
#'
#' Every bootstrap resample re-estimates the PLS-SEM model (with the compiled
#' engine where it applies, otherwise with `seminr`) and the corrected
#' equations; resample `b` is `sample.int(n, replace = TRUE)` after
#' `set.seed(seed + b)`, the resamples of [aw_boot_pls()]. The table reports
#' each coefficient's bootstrap standard deviation, its t value with a
#' two-sided p-value from the t distribution with n - 1 degrees of freedom,
#' and the percentile interval. Per equation, `wald` tests the copula terms
#' jointly (bootstrapped Wald test: the bootstrap covariance matrix, a
#' chi-squared reference), and `normality` holds the Cramer-von Mises and
#' Anderson-Darling tests of its continuous regressors: each copula term
#' needs a non-normal endogenous regressor or a non-normal exogenous one.
#' Following Liengaard et al. (2025), keep the copula model for theoretically
#' endogenous regressors even when the copula terms are not significant.
#' The equations use the model's composite scores (also for the common
#' factors of [seminr::reflective()]), so `Uncorrected` is the OLS regression
#' on those scores: the PLS path coefficients of a composite model, not the
#' consistent PLS coefficients of a common-factor model. Resamples are
#' estimated with the model's own settings (`maxIt`, stop criterion).
#'
#' @param seminr_model A model estimated by [seminr::estimate_pls()].
#' @param endogenous The paths whose source is endogenous, as
#'   `"source -> target"` strings or a [seminr::relationships()] object.
#' @param discrete Names of predictor constructs that are discrete (for
#'   example a binary control variable); the copula terms are computed within
#'   each combination of their values.
#' @param nboot The number of bootstrap resamples.
#' @param seed The seed of the resamples (see Details).
#' @param alpha The level of the percentile intervals.
#' @return An object of class `aw_copula`: `coefficients` (one row per
#'   coefficient of each corrected equation, the copula terms last), `wald`,
#'   `normality`, `bootstrap` (each resample's coefficients, `NA` where the
#'   resample could not be used), `nboot`, `boots` (resamples used), `seed`,
#'   `alpha` and `native`.
#' @references Liengaard, B. D., Becker, J.-M., Bennedsen, M., Heiler, P.,
#'   Taylor, L. N., & Ringle, C. M. (2025). Dealing with regression models'
#'   endogeneity by means of an adjusted estimator for the Gaussian copula
#'   approach. *Journal of the Academy of Marketing Science*, 53, 279-299.
#'
#'   Park, S., & Gupta, S. (2012). Handling endogenous regressors by joint
#'   estimation using copulas. *Marketing Science*, 31(4), 567-586.
#' @export
aw_assess_copula <- function(seminr_model, endogenous, discrete = NULL, nboot = 5000, seed = 123, alpha = 0.05) {
  if (!inherits(seminr_model, "seminr_model") || is.null(seminr_model$construct_scores)) {
    stop("aw_assess_copula() needs a model estimated by seminr::estimate_pls().", call. = FALSE)
  }
  if (!is.numeric(nboot) || length(nboot) != 1L || !is.finite(nboot) || nboot < 2) {
    stop("nboot must be a number >= 2.", call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("alpha must be a number between 0 and 1.", call. = FALSE)
  }
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed))) {
    stop("seed must be NULL or a number.", call. = FALSE)
  }
  if (!is.null(discrete) && (!is.character(discrete) || anyNA(discrete) ||
                             !all(discrete %in% seminr_model$smMatrix[, "source"]))) {
    stop("discrete must name predictor constructs of the structural model.", call. = FALSE)
  }
  aw_copula_impl(seminr_model, endogenous, discrete, as.integer(nboot), seed, alpha, native = TRUE)
}

#' @export
print.aw_copula <- function(x, digits = 3L, ...) {
  cat("Gaussian copula approach (Liengaard et al., 2025): ", x$boots, " of ", x$nboot,
      " bootstrap resamples, seed ", x$seed, "\n\n", sep = "")
  cf <- x$coefficients
  num <- vapply(cf, is.numeric, NA)
  cf[num] <- lapply(cf[num], round, digits)
  print(cf, row.names = FALSE)
  cat("\nJoint test of the copula terms (bootstrapped Wald):\n")
  print(round(x$wald, digits))
  cat("\nNon-normality of the regressors (copula terms need non-normal regressors):\n")
  for (t in names(x$normality)) {
    cat(" ", t, "\n")
    d <- x$normality[[t]]
    d[3:6] <- lapply(d[3:6], round, digits)
    print(d, row.names = FALSE)
  }
  invisible(x)
}
