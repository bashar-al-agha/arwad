# Importance-performance map analysis (IPMA; Ringle & Sarstedt, 2016), as
# seminrExtras::assess_ipma() 1.0.4 computes it, rebuilt from its help page
# and outputs (ADR-0013); its source was not read.

# The total effects of a path matrix: solve(I - B) - I.
aw_ipma_total <- function(B) {
  n <- nrow(B)
  solve(diag(n) - B) - diag(1, n)
}

aw_ipma_impl <- function(model, target, scale_min, scale_max) {
  cons <- model$constructs
  if (!target %in% cons) {
    stop(sprintf("target '%s' not found in model constructs: %s", target, paste(cons, collapse = ", ")), call. = FALSE)
  }
  if (scale_min >= scale_max) stop("scale_min must be less than scale_max.", call. = FALSE)
  inter <- cons[grepl("*", cons, fixed = TRUE)]
  if (length(inter)) message("Excluding interaction term(s) from IPMA: ", paste(inter, collapse = ", "))
  keep <- setdiff(cons, inter)
  mm <- model$mmMatrix
  W <- model$outer_weights
  X <- model$data
  items <- function(j) unname(mm[mm[, "construct"] == j, "measurement"])
  # Every construct but the target and interaction terms, antecedent or not.
  neg <- keep[keep != target & vapply(keep, function(j) any(W[items(j), j] < 0), NA)]
  if (length(neg)) {
    warning("Negative outer weights detected for: ", paste(neg, collapse = ", "), ". IPMA performance rescaling may be ",
            "unreliable for these constructs. Consider reverse-coding indicators or checking the model specification ",
            "(Ringle & Sarstedt, 2016).", call. = FALSE)
  }
  B <- model$path_coef[keep, keep, drop = FALSE]
  Tstd <- aw_ipma_total(B)
  dimnames(Tstd) <- dimnames(B)
  te <- Tstd[, target]
  preds <- keep[keep != target & te != 0]
  if (!length(preds)) stop(sprintf("No constructs have a non-zero total effect on '%s'.", target), call. = FALSE)
  rng <- scale_max - scale_min
  perf <- vapply(preds, function(j) {
    it <- items(j)
    w <- W[it, j]
    cm <- (colMeans(X[, it, drop = FALSE]) - scale_min) / rng * 100
    sum(w * cm) / sum(w)
  }, 1)
  # Each construct's scores from its 0-100 rescaled indicators, and the
  # path coefficients unstandardized with their standard deviations.
  S <- matrix(0, nrow(X), length(keep), dimnames = list(NULL, keep))
  for (j in keep) {
    it <- items(j)
    w <- W[it, j]
    R <- (as.matrix(X[, it, drop = FALSE]) - scale_min) / rng * 100
    S[, j] <- drop(R %*% w) / sum(w)
  }
  sds <- apply(S, 2L, stats::sd)
  Bu <- B
  for (i in seq_along(keep)) for (j in seq_along(keep)) Bu[i, j] <- B[i, j] * sds[j] / sds[i]
  Tu <- aw_ipma_total(Bu)
  dimnames(Tu) <- dimnames(B)
  iu <- stats::setNames(Tu[preds, target], preds)
  is <- stats::setNames(Tstd[preds, target], preds)
  high <- iu >= mean(iu)
  cls <- data.frame(Construct = preds, Importance = round(unname(iu), 4), Performance = round(unname(perf), 2),
                    High_Importance = unname(high), Necessary = rep(FALSE, length(preds)),
                    Priority = ifelse(unname(high), "Important driver", "Low priority"))
  out <- list(importance_unstd = iu, importance_std = is, performance = perf, nca = NULL, classification = cls,
              target = target, constructs = preds, scale_range = c(scale_min, scale_max),
              negative_weight_constructs = neg, excluded_interactions = inter, pls_model = model)
  class(out) <- c("cipma_analysis", "list")
  out
}

#' Importance-performance map analysis (IPMA)
#'
#' Computes each construct's importance (its unstandardized total effect on
#' `target`) and performance (its 0-100 rescaled mean), as
#' `seminrExtras::assess_ipma()` 1.0.4 does, with the same arguments,
#' defaults and result (class `cipma_analysis`), bit for bit.
#'
#' Following `seminrExtras`: performance is the outer-weighted mean of each
#' indicator's mean rescaled from `[scale_min, scale_max]` to 0-100;
#' importance is the total effect of the path coefficients unstandardized
#' with the standard deviations of the 0-100 rescaled construct scores; a
#' construct is of high importance at or above the mean importance.
#' Interaction terms are excluded. Where only two constructs remain,
#' `seminrExtras` 1.0.4 stops with an internal error and Arwad returns the
#' analysis (ADR-0013). Load `seminrExtras` for its `print()`, `summary()`
#' and `plot()` methods.
#'
#' @param seminr_model A model estimated by [seminr::estimate_pls()].
#' @param target The target (endogenous) construct.
#' @param scale_min,scale_max The ends of the indicators' measurement scale.
#' @param seed Kept for `seminrExtras`' signature (IPMA draws no random numbers).
#' @return An object of class `cipma_analysis`, as `seminrExtras::assess_ipma()`
#'   returns it.
#' @references Ringle, C. M., & Sarstedt, M. (2016). Gain more insight from
#'   your PLS-SEM results: The importance-performance map analysis.
#'   *Industrial Management & Data Systems*, 116(9), 1865-1886.
#' @export
aw_assess_ipma <- function(seminr_model, target, scale_min = 1, scale_max = 7, seed = 123) {
  if (!inherits(seminr_model, "seminr_model") || is.null(seminr_model$path_coef)) {
    stop("aw_assess_ipma() needs a model estimated by seminr::estimate_pls().", call. = FALSE)
  }
  if (!is.character(target) || length(target) != 1L || is.na(target)) stop("target must be one construct name.", call. = FALSE)
  if (grepl("*", target, fixed = TRUE)) stop("target cannot be an interaction term.", call. = FALSE)
  for (v in list(scale_min, scale_max)) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v)) stop("scale_min and scale_max must be numbers.", call. = FALSE)
  }
  aw_ipma_impl(seminr_model, target, scale_min, scale_max)
}
