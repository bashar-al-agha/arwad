# Experimental ordinal association diagnostic.
#
#' Bounds on latent Kendall tau from two ordered ratings
#'
#' Analyze a two-way table whose rows and columns run from low to high.
#' Each observation is a pair of ordered responses obtained by separately
#' applying fixed, nondecreasing category thresholds to two variables with
#' continuous margins. No particular copula or distribution is specified.
#'
#' @param counts Two-dimensional numeric matrix or table of nonnegative
#'   integer frequencies. Supply at least two independent observations.
#'   Do not include missing answers as an ordered category.
#' @param threshold Predeclared comparison value in [-1, 1], on the
#'   Kendall tau scale.
#' @param confidence Confidence level, strictly between zero and one.
#'
#' @details For two distinct records, strict concordance contributes +1 and
#'   strict discordance contributes -1. If either rating ties, the latent
#'   contribution could be either sign. The sample endpoints are the sharp
#'   extrema across continuous within-category orderings. They are unbiased
#'   U-statistics for the endpoints under iid sampling. The separately
#'   reported empirical iid bounds use sampling with replacement.
#'
#'   Population inference uses m = floor(n/2). For each strict pair fraction
#'   q, invert the binary KL upper-tail bound at alpha/2 to get a lower
#'   confidence limit l for its population probability. The lower endpoint
#'   uses 2*l_concordant - 1 and the upper uses 1 - 2*l_discordant.
#'   The two limits simultaneously cover the population identified set
#'   with probability at least confidence under the stated assumptions.
#'   A Hoeffding interval is also returned. Ties do not reveal their latent
#'   ordering. The method does not estimate Pearson or polychoric correlation.
#'   It does not address clustering, weighting, missingness, misclassification
#'   or comparisons selected after examining the data. See [aw_ordinal_audit()]
#'   for bounded missing and potentially miscoded records.
#'
#' @return A list with exact pair counts, tie counts, tau_a, tie_share,
#'   sample_bounds, empirical_iid_bounds, kl_interval, hoeffding_interval,
#'   and status. The diagnostic_outer and diagnostic_inner ranges use
#'   four simultaneous one-sided limits and a separate diagnosis. A reversed
#'   inner range is returned as two missing values. The diagnosis is
#'   "ambiguous" only if the guaranteed inner range strictly straddles
#'   threshold. Otherwise it reports "above" or "below" for strict outer
#'   exclusion, and "inconclusive" if neither conclusion is supported.
#'   The separate two-limit status is "above" or "below" only when the KL interval
#'   strictly excludes the threshold on that side. Otherwise it is
#'   "unresolved". The two intervals use the same observations.
#'
#' @examples
#' aw_ordinal_bounds(matrix(c(2, 1, 1, 2), nrow = 2))
#' aw_ordinal_bounds(diag(1, 20), threshold = 0.2)$status
#' @export
aw_ordinal_bounds <- function(counts, threshold = 0, confidence = 0.95) {
    scalar_number <- function(x) {
        is.null(dim(x)) && !is.object(x) && length(x) == 1L &&
            typeof(x) %in% c("integer", "double") && is.finite(x)
    }
    if (!scalar_number(threshold) || abs(threshold) > 1) {
        stop("threshold must be a finite number in [-1, 1].")
    }
    if (!scalar_number(confidence) || confidence <= 0 || confidence >= 1) {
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
    n <- sum(a)
    # All unordered pair counts stay below 2^53, including the total.
    if (n < 2 || n > 2^27) {
        stop("The number of observations must be between 2 and 2^27.")
    }
    threshold <- unname(threshold)
    confidence <- unname(confidence)
    pairs <- function(x) x * (x - 1) / 2
    total <- pairs(n)
    both <- sum(pairs(a))
    row_ties <- sum(pairs(rowSums(a)))
    col_ties <- sum(pairs(colSums(a)))
    tied <- (row_ties - both) + col_ties

    # Each cross-row pair is visited once, from the later row.
    k <- ncol(a)
    earlier <- numeric(k)
    concordant <- discordant <- 0
    for (i in seq_len(nrow(a))) {
        prefix <- cumsum(earlier)
        here <- a[i, ]
        concordant <- concordant + sum(here * c(0, prefix[-k]))
        discordant <- discordant + sum(here * (prefix[k] - prefix))
        earlier <- earlier + here
    }
    if (concordant + discordant + tied != total) {
        stop("Pair-count invariant failed.")
    }

    m <- floor(n / 2)
    cutoff <- (log(2) - log1p(-confidence)) / m
    lower_limit <- function(q, tail_cutoff = cutoff) .aw_ordinal_lower(q, tail_cutoff)
    lc <- lower_limit(concordant / total)
    ld <- lower_limit(discordant / total)
    kl_interval <- c(lower = 2 * lc - 1, upper = 1 - 2 * ld)
    radius <- sqrt(2 * cutoff)
    signed <- concordant - discordant
    sample_bounds <- c(lower = (signed - tied) / total,
                       upper = (signed + tied) / total)
    # Pairing a record with its own empirical cell contributes another tie.
    empirical <- c(lower = 4 * concordant / (n * n) - 1,
                   upper = 1 - 4 * discordant / (n * n))
    hoeffding <- c(lower = max(-1, sample_bounds[[1L]] - radius),
                   upper = min(1, sample_bounds[[2L]] + radius))
    status <- if (kl_interval[[1L]] > threshold) {
        "above"
    } else if (kl_interval[[2L]] < threshold) {
        "below"
    } else {
        "unresolved"
    }
    # Four simultaneous lower limits also bound both endpoints from
    # inside. This can separate structural ambiguity from sampling noise.
    diagnostic_cutoff <- (log(4) - log1p(-confidence)) / m
    lc4 <- lower_limit(concordant / total, diagnostic_cutoff)
    ld4 <- lower_limit(discordant / total, diagnostic_cutoff)
    lnc4 <- lower_limit((total - concordant) / total, diagnostic_cutoff)
    lnd4 <- lower_limit((total - discordant) / total, diagnostic_cutoff)
    diagnostic_outer <- c(lower = 2 * lc4 - 1, upper = 1 - 2 * ld4)
    diagnostic_inner <- c(lower = 1 - 2 * lnc4, upper = 2 * lnd4 - 1)
    if (diagnostic_inner[[1L]] > diagnostic_inner[[2L]]) {
        diagnostic_inner[] <- NA_real_
    }
    diagnosis <- if (diagnostic_outer[[1L]] > threshold) {
        "above"
    } else if (diagnostic_outer[[2L]] < threshold) {
        "below"
    } else if (!is.na(diagnostic_inner[[1L]]) &&
               diagnostic_inner[[1L]] < threshold &&
               diagnostic_inner[[2L]] > threshold) {
        "ambiguous"
    } else {
        "inconclusive"
    }
    list(
        n = n, pairs = total, m = m,
        pair_counts = c(concordant = concordant, discordant = discordant,
                        row_only = row_ties - both, column_only = col_ties - both,
                        both = both),
        ties = c(row = row_ties, column = col_ties, both = both, any = tied),
        tau_a = signed / total, tie_share = tied / total,
        sample_bounds = sample_bounds, empirical_iid_bounds = empirical,
        confidence = confidence, threshold = threshold,
        kl_lower_probabilities = c(concordant = lc, discordant = ld),
        kl_interval = kl_interval, hoeffding_interval = hoeffding,
        status = status,
        diagnostic_outer = diagnostic_outer,
        diagnostic_inner = diagnostic_inner,
        diagnosis = diagnosis
    )
}

# KL(q || p) decreases on 0 < p < q. Return the conservative side
# of the bracket, including zero for an extremely small solution.
.aw_ordinal_lower <- function(q, tail_cutoff) {
    if (q == 0) return(0)
    if (q == 1) return(exp(-tail_cutoff))
    lo <- 0
    hi <- q
    for (i in seq_len(100L)) {
        mid <- lo + (hi - lo) / 2
        if (mid == lo || mid == hi) break
        kl <- q * (log(q) - log(mid)) +
            (1 - q) * (log1p(-q) - log1p(-mid))
        if (kl >= tail_cutoff) lo <- mid else hi <- mid
    }
    lo
}
