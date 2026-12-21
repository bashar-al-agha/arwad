#' Audit latent Kendall tau with incomplete or potentially miscoded ratings
#'
#' Assess the target of \code{\link{aw_ordinal_bounds}} under bounded
#' record errors and a known number of incomplete records. This is a
#' research diagnostic.
#'
#' @param counts Two-dimensional numeric matrix or table of nonnegative
#'   integer frequencies for complete records. Order each margin low to high.
#'   Do not include missing answers as an ordered category.
#' @param missing Number of eligible records with one or both ratings
#'   unavailable. Exclude these records from counts.
#' @param errors Upper bound on the number of complete records with either
#'   or both ratings potentially replaced. Each record counts once.
#' @param threshold Predeclared comparison value in [-1, 1] on the Kendall
#'   tau scale.
#' @param confidence Confidence level strictly between zero and one.
#'
#' @details The clean eligible sample must be iid with continuous latent
#'   margins and fixed nondecreasing coarsening of each rating. Its size,
#'   including incomplete records, must be between 2 and 2^27. Missingness
#'   and replacements may depend arbitrarily on the clean sample. The audit
#'   allows any categories for both ratings of each affected record. It
#'   requires a known eligible sample size and does not address clustering,
#'   weighting, unknown selection, or post hoc selection of the variables.
#'
#'   For each of four pair events, subtract the smaller of the number of
#'   complete pairs touching the error budget and the sum of the largest
#'   incident event counts for that many records. Clamp at zero. Divide
#'   these guaranteed counts by all eligible pairs. Monotonicity of the
#'   lower KL limits preserves the four-limit coverage of aw_ordinal_bounds
#'   for the identified set of the clean population.
#'
#' @return A list with n, observed, missing, errors, pairs, observed_pairs,
#'   threshold, confidence, guaranteed (lower counts for strict concordance,
#'   strict discordance and the respective complements), sample_bounds
#'   (conservative sample envelope), diagnostic_outer and diagnostic_inner
#'   (simultaneous confidence ranges), and diagnosis. An empty inner range
#'   has two missing endpoints. Diagnosis is "above" or "below" for strict
#'   outer exclusion, "ambiguous" for strict inner straddling, and otherwise
#'   "inconclusive". baseline_diagnosis fixes errors at zero and keeps
#'   missing unchanged. certified_errors gives the largest budget preserving
#'   that baseline verdict, or NA when the baseline is inconclusive. This
#'   conservative tolerance neither estimates the error count nor locates
#'   the exact number of changes required to overturn a conclusion.
#' @examples
#' z <- aw_ordinal_audit(diag(100, 5), missing = 10, errors = 5)
#' z$diagnosis
#' z$certified_errors
#' @export
aw_ordinal_audit <- function(counts, missing = 0, errors = 0, threshold = 0,
                             confidence = 0.95) {
    scalar <- function(x) {
        is.null(dim(x)) && !is.object(x) && length(x) == 1L &&
            typeof(x) %in% c("integer", "double") && is.finite(x)
    }
    is_count <- function(x) scalar(x) && x >= 0 && x == floor(x)
    if (!is_count(missing) || !is_count(errors)) {
        stop("missing and errors must be finite nonnegative integers.")
    }
    if (!scalar(threshold) || abs(threshold) > 1) {
        stop("threshold must be a finite number in [-1, 1].")
    }
    if (!scalar(confidence) || confidence <= 0 || confidence >= 1) {
        stop("confidence must be a finite number strictly between 0 and 1.")
    }
    if (!is.matrix(counts) || any(dim(counts) == 0L) ||
        !typeof(counts) %in% c("integer", "double") ||
        (is.object(counts) && !inherits(counts, "table"))) {
        stop("counts must be a nonempty two-dimensional numeric matrix or table.")
    }
    if (anyNA(dimnames(counts), recursive = TRUE)) {
        stop("A missing answer is not an ordered level. Use aw_ordinal_items or supply complete counts.")
    }
    a <- matrix(as.double(unclass(counts)), nrow = nrow(counts))
    if (any(!is.finite(a)) || any(a < 0) || any(a != floor(a))) {
        stop("Counts must be finite nonnegative integers.")
    }
    missing <- as.double(missing)
    errors <- as.double(errors)
    threshold <- as.double(threshold)
    confidence <- as.double(confidence)
    observed <- sum(a)
    n <- observed + missing
    if (n < 2 || n > 2^27) {
        stop("The eligible sample size must be between 2 and 2^27.")
    }
    if (errors > observed) stop("errors cannot exceed the complete record count.")
    pairs <- function(x) x * (x - 1) / 2
    total <- pairs(n)
    complete <- pairs(observed)

    # Use the complete-table implementation for the observed pair counts.
    # Transposing both coordinate roles preserves the four events.
    if (nrow(a) > ncol(a)) a <- t(a)
    strict <- if (observed >= 2) {
        aw_ordinal_bounds(a, threshold, confidence)$pair_counts[1:2]
    } else {
        c(concordant = 0, discordant = 0)
    }
    events <- c(strict, nonconcordant = complete - strict[[1L]],
                nondiscordant = complete - strict[[2L]])

    # One record in each occupied cell sees the same set of counts in
    # strict quadrants. Exclude its own row and column from strict pairs.
    occupied <- a > 0
    weights <- a[occupied]
    cols <- ncol(a)
    upper <- numeric(cols)
    lower <- colSums(a)
    dc <- dd <- matrix(0, nrow(a), cols)
    for (i in seq_len(nrow(a))) {
        lower <- lower - a[i, ]
        u <- cumsum(upper)
        v <- cumsum(lower)
        dc[i, ] <- c(0, u[-cols]) + (v[cols] - v)
        dd[i, ] <- c(0, v[-cols]) + (u[cols] - u)
        upper <- upper + a[i, ]
    }
    dc <- dc[occupied]
    dd <- dd[occupied]

    # A sorted, frequency-weighted prefix represents the top k degrees
    # for every possible k, without materializing individual records.
    # No useful loss exceeds complete < 2^53, even if a degree sum does.
    profile <- function(degree, index) {
        w <- weights[index]
        d <- degree[index]
        list(cut = c(0, cumsum(w)), slope = c(d, 0),
             value = c(0, pmin(complete, cumsum(w * d))))
    }
    ic <- order(dc, decreasing = TRUE, method = "radix")
    id <- order(dd, decreasing = TRUE, method = "radix")
    profiles <- list(profile(dc, ic), profile(dd, id),
                     profile(observed - 1 - dc, rev(ic)),
                     profile(observed - 1 - dd, rev(id)))
    top_sum <- function(p, k) {
        left <- 1
        right <- length(p$cut)
        while (left < right) {
            mid <- floor((left + right + 1) / 2)
            if (p$cut[mid] <= k) left <- mid else right <- mid - 1
        }
        p$value[left] + (k - p$cut[left]) * p$slope[left]
    }
    guarantee <- function(k) {
        if (k == 0) return(events)
        touched <- complete - pairs(observed - k)
        degrees <- vapply(profiles, top_sum, numeric(1L), k = k)
        pmax(events - pmin(touched, degrees), 0)
    }

    # Same conservative inversion as aw_ordinal_bounds. The denominator
    # and effective pair sample size both use the full eligible sample.
    cutoff <- (log(4) - log1p(-confidence)) / floor(n / 2)
    lower_limit <- function(q) .aw_ordinal_lower(q, cutoff)
    audit_at <- function(k) {
        g <- guarantee(k)
        signed <- g[[1L]] - g[[2L]]
        unknown <- total - g[[1L]] - g[[2L]]
        bounds <- c(lower = (signed - unknown) / total,
                    upper = (signed + unknown) / total)
        l <- vapply(g / total, lower_limit, numeric(1L))
        outer <- c(lower = 2 * l[[1L]] - 1, upper = 1 - 2 * l[[2L]])
        inner <- c(lower = 1 - 2 * l[[3L]], upper = 2 * l[[4L]] - 1)
        if (inner[[1L]] > inner[[2L]]) inner[] <- NA_real_
        diagnosis <- if (outer[[1L]] > threshold) {
            "above"
        } else if (outer[[2L]] < threshold) {
            "below"
        } else if (!is.na(inner[[1L]]) && inner[[1L]] < threshold &&
                   inner[[2L]] > threshold) {
            "ambiguous"
        } else {
            "inconclusive"
        }
        list(guaranteed = g, sample_bounds = bounds, diagnostic_outer = outer,
             diagnostic_inner = inner, diagnosis = diagnosis)
    }

    # As the budget increases, every guaranteed count can only decrease.
    # The outer range expands and the inner range shrinks. At k = observed
    # no pair is guaranteed, so a strict baseline decision cannot survive.
    base <- audit_at(0)
    result <- if (errors == 0) base else audit_at(errors)
    certified <- NA_real_
    if (base$diagnosis != "inconclusive") {
        lo <- 0
        hi <- observed
        while (hi - lo > 1) {
            mid <- floor((lo + hi) / 2)
            if (audit_at(mid)$diagnosis == base$diagnosis) {
                lo <- mid
            } else {
                hi <- mid
            }
        }
        certified <- lo
    }
    c(list(n = n, observed = observed, missing = missing, errors = errors,
           pairs = total, observed_pairs = complete, threshold = threshold,
           confidence = confidence), result,
      list(baseline_diagnosis = base$diagnosis, certified_errors = certified))
}
