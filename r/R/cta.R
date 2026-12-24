# CTA-PLS, confirmatory tetrad analysis in PLS-SEM (Gudergan, Ringle, Wende and
# Will, 2008), as seminrExtras::assess_cta() 1.0.4 computes it. Rebuilt from
# its help page and its outputs (ADR-0011); its source was not read. The
# bootstrap of the indicator covariances runs as compiled native code.

# The compiled bootstrap. Each of R replicates draws N rows with replacement
# (sample.int(N, N, TRUE), the draws of the reference's sample(N, N, replace =
# TRUE)), takes the covariance matrix of each construct's columns of X on
# those rows, and writes the construct's tetrads S[a, b] * S[c, d] - S[e, f] *
# S[g, h] (the rows of tix, indices within the construct's columns) to its
# columns of the result. Construct s uses columns cols[off[s] + 1:wid[s]] and
# tetrads toff[s] + 1:tn[s].
aw_cta_boot <- function(X, R, cols, off, wid, tix, toff, tn) {
  N <- nrow(X)
  ns <- length(off)
  out <- matrix(0, R, nrow(tix))
  for (b in 1:R) {
    rows <- sample.int(N, N, TRUE)
    for (s in 1:ns) {
      k <- wid[s]
      o <- off[s]
      xs <- matrix(0, N, k)
      for (j in 1:k) {
        cj <- cols[o + j]
        for (i in 1:N) xs[i, j] <- X[rows[i], cj]
      }
      S <- cov(xs)
      q <- toff[s]
      for (t in 1:tn[s]) {
        r <- q + t
        out[b, r] <- S[tix[r, 1], tix[r, 2]] * S[tix[r, 3], tix[r, 4]] - S[tix[r, 5], tix[r, 6]] * S[tix[r, 7], tix[r, 8]]
      }
    }
  }
  out
}

aw_cta_unit <- function() {
  if (is.null(aw_state$cta)) aw_state$cta <- aw_compile(aw_cta_boot, name = "aw_cta")
  aw_state$cta
}

# The tetrads of S at the rows of tix.
aw_cta_tetrads <- function(S, tix) {
  S[tix[, 1:2, drop = FALSE]] * S[tix[, 3:4, drop = FALSE]] - S[tix[, 5:6, drop = FALSE]] * S[tix[, 7:8, drop = FALSE]]
}

# The tetrads tested for one item set, as the reference chooses and labels
# them. Four items or more ("all"): for every four of them in combn() order,
# g, h, i, j, the tetrads s(g,h)s(i,j) - s(g,i)s(h,j) and s(g,h)s(i,j) -
# s(g,j)s(h,i). Two own items with two borrowed ("tau_1342"): only
# s(1,3)s(2,4) - s(1,4)s(2,3) vanishes under the null hypothesis.
aw_cta_tetrad_set <- function(items, pattern) {
  if (pattern == "tau_1342") {
    return(list(tix = matrix(c(1L, 3L, 2L, 4L, 1L, 4L, 2L, 3L), 1L),
                lab = sprintf("s(%s,%s)s(%s,%s) - s(%s,%s)s(%s,%s)", items[1], items[3], items[2], items[4],
                              items[1], items[4], items[2], items[3])))
  }
  sub <- utils::combn(seq_along(items), 4L)
  tix <- matrix(0L, 2L * ncol(sub), 8L)
  lab <- character(2L * ncol(sub))
  for (q in seq_len(ncol(sub))) {
    v <- sub[, q]
    n <- items[v]
    tix[2L * q - 1L, ] <- v[c(1L, 2L, 3L, 4L, 1L, 3L, 2L, 4L)]
    tix[2L * q, ] <- v[c(1L, 2L, 3L, 4L, 1L, 4L, 2L, 3L)]
    lab[2L * q - 1L] <- sprintf("s(%s,%s)s(%s,%s) - s(%s,%s)s(%s,%s)", n[1], n[2], n[3], n[4], n[1], n[3], n[2], n[4])
    lab[2L * q] <- sprintf("s(%s,%s)s(%s,%s) - s(%s,%s)s(%s,%s)", n[1], n[2], n[3], n[4], n[1], n[4], n[2], n[3])
  }
  list(tix = tix, lab = lab)
}

# The construct's specification as the result reports it. With compat = TRUE,
# seminrExtras 1.0.4's labels: "Mode A (reflective)" for type "A" and "Mode B
# (formative)" for every other type. Arwad labels reflective (common-factor)
# constructs and Mode A higher-order constructs as reflective (ADR-0011,
# decision 6).
aw_cta_mode <- function(type, compat) {
  base <- if (compat) {
    if (type == "A") "Mode A (reflective)" else "Mode B (formative)"
  } else {
    switch(type, A = , HOCA = "Mode A (reflective)", C = "Reflective (common factor)", "Mode B (formative)")
  }
  paste0(base, if (type %in% c("HOCA", "HOCB")) " [HOC]" else "")
}

# Whether a construct of this type counts as reflective for borrowing: it may
# borrow, and it may give one indicator to a construct with three.
# seminrExtras 1.0.4 counts type "A" only; Arwad also the common factors of
# seminr::reflective() (type "C").
aw_cta_reflective <- function(type, compat) if (compat) type == "A" else type %in% c("A", "C")

# Which constructs are tested, on which items, and which are skipped, with
# the reference's messages and warnings. NULL when no construct is valid.
aw_cta_plan <- function(model, constructs, borrow, compat) {
  mm <- model$mmMatrix
  sm <- model$smMatrix
  all_c <- unique(mm[, "construct"])
  N <- nrow(model$data)
  if (N < 200) {
    message(sprintf("Note: CTA-PLS has limited power with N < 200 (current N = %d). Interpret results with caution.", N))
  }
  if (!is.null(constructs)) {
    miss <- constructs[!constructs %in% all_c]
    if (length(miss)) warning("Constructs not found in model: ", paste(miss, collapse = ", "), call. = FALSE)
    constructs <- constructs[constructs %in% all_c]
  } else {
    constructs <- all_c
  }
  if (!length(constructs)) {
    warning("No valid constructs to test.", call. = FALSE)
    return(NULL)
  }
  skipped <- character(0)
  inter <- grepl("*", constructs, fixed = TRUE)
  excluded <- constructs[inter]
  if (any(inter)) {
    message("Excluding interaction constructs (measurement determined by method): ",
            paste(constructs[inter], collapse = ", "))
    constructs <- constructs[!inter]
  }
  items_of <- function(cn) unname(mm[mm[, "construct"] == cn, "measurement"])
  type_of <- function(cn) unname(mm[mm[, "construct"] == cn, "type"][1L])
  # Candidate donors: the constructs the focal one points to, then those that
  # point to it, in the order of the structural model's rows; never an
  # interaction term or a higher-order construct.
  donors <- function(cn) {
    nb <- unname(c(sm[sm[, "source"] == cn, "target"], sm[sm[, "target"] == cn, "source"]))
    nb <- nb[!grepl("*", nb, fixed = TRUE)]
    nb[!vapply(nb, type_of, "") %in% c("HOCA", "HOCB")]
  }
  specs <- list()
  borrowing <- list()
  for (cn in constructs) {
    own <- items_of(cn)
    k <- length(own)
    type <- type_of(cn)
    mode <- aw_cta_mode(type, compat)
    if (k >= 4L) {
      specs[[length(specs) + 1L]] <- list(name = cn, mode = mode, items = own, pattern = "all",
                                          hoc = type %in% c("HOCA", "HOCB"))
      next
    }
    if (!borrow) {
      message(sprintf("Skipping '%s': only %d indicator(s); CTA-PLS requires >= 4. Set borrow = TRUE to test constructs with 2-3 indicators.", cn, k))
      skipped <- c(skipped, cn)
      next
    }
    if (k < 2L) {
      message(sprintf("Skipping '%s': only %d indicator(s); CTA-PLS requires >= 2 for borrowing.", cn, k))
      skipped <- c(skipped, cn)
      next
    }
    # The donor: the candidate with the most indicators (the first of equals);
    # with three own indicators it must be reflective, with two any construct.
    donor <- NULL
    if (aw_cta_reflective(type, compat)) {
      nb <- donors(cn)
      if (k == 3L) nb <- nb[vapply(nb, function(d) aw_cta_reflective(type_of(d), compat), NA)]
      if (length(nb)) {
        size <- vapply(nb, function(d) length(items_of(d)), 1L)
        best <- which.max(size)
        if (size[best] >= 4L - k) donor <- nb[best]
      }
    }
    if (is.null(donor)) {
      message(sprintf("Skipping '%s': %d indicator(s), no suitable donor found for borrowing.", cn, k))
      skipped <- c(skipped, cn)
      next
    }
    message(sprintf("Borrowing %d indicator(s) from '%s' for '%s'.", 4L - k, donor, cn))
    pattern <- if (k == 3L) "all" else "tau_1342"
    borrowing[[cn]] <- list(donor = donor, donor_mode = type_of(donor), vanishing_pattern = pattern,
                            n_vanishing = if (k == 3L) 2L else 1L)
    specs[[length(specs) + 1L]] <- list(name = cn, mode = paste0(mode, " [borrowed from ", donor, "]"),
                                        items = c(own, items_of(donor)[seq_len(4L - k)]), pattern = pattern,
                                        hoc = FALSE)
  }
  if (!length(specs)) {
    message(if (borrow) "No constructs testable. All constructs have too few indicators or no suitable donors."
            else "No constructs testable. Set borrow = TRUE to test constructs with 2-3 indicators.")
  }
  # The interaction terms come last in the list of skipped constructs.
  list(specs = specs, skipped = c(skipped, excluded), borrowing = borrowing)
}

# The bootstrap in R: the reference's loop, which re-estimates the model with
# seminr in every replicate when a higher-order construct is tested (its
# lower-order scores are its indicators), with the model's settings, on the
# raw data's resampled rows; a replicate whose estimation fails is missing.
aw_cta_boot_r <- function(model, X, R, sets) {
  N <- nrow(X)
  out <- matrix(NA_real_, R, sum(vapply(sets, function(z) nrow(z$tix), 1L)))
  hoc <- vapply(sets, function(z) z$hoc, NA)
  st <- model$settings
  for (b in seq_len(R)) {
    rows <- sample(N, N, replace = TRUE)
    if (any(hoc)) {
      bm <- tryCatch(suppressMessages(seminr::estimate_pls(
        data = model$rawdata[rows, ], measurement_model = model$measurement_model,
        structural_model = model$structural_model, inner_weights = st$inner_weights, missing = st$missing,
        missing_value = st$missing_value, maxIt = st$maxIt, stopCriterion = st$stopCriterion)),
        error = function(e) NULL)
    }
    for (z in sets) {
      if (z$hoc) {
        if (is.null(bm)) next
        S <- cov(bm$data[, z$items])
      } else {
        S <- cov(X[rows, z$cols, drop = FALSE])
      }
      out[b, z$at] <- aw_cta_tetrads(S, z$tix)
    }
  }
  out
}

# The compiled bootstrap for item sets without a higher-order construct.
aw_cta_boot_native <- function(X, R, sets) {
  cols <- unlist(lapply(sets, function(z) z$cols), use.names = FALSE)
  wid <- vapply(sets, function(z) length(z$cols), 1L)
  tn <- vapply(sets, function(z) nrow(z$tix), 1L)
  tix <- do.call(rbind, lapply(sets, function(z) z$tix))
  storage.mode(tix) <- "integer"
  aw_cta_unit()(X, as.integer(R), as.integer(cols), as.integer(c(0L, cumsum(wid)[-length(wid)])), wid, tix,
                as.integer(c(0L, cumsum(tn)[-length(tn)])), tn)
}

# One construct's table: the bootstrap's mean, standard deviation, percentile
# interval (quantile type 7) and two-sided p-value 2 * min(P(t >= 0), P(t <=
# 0)) over the replicates that are not missing (none below 10; a tetrad that
# is 0 in every replicate has p = 2), the estimate over the standard
# deviation (NA when that is 0), the p-values adjusted within the construct,
# significance at Adj_P <= alpha.
aw_cta_table <- function(lab, est, boot, alpha, correction) {
  nt <- length(est)
  tv <- bm <- bs <- lo <- hi <- pv <- rep(NA_real_, nt)
  for (t in seq_len(nt)) {
    v <- boot[, t]
    v <- v[!is.na(v)]
    if (length(v) < 10L) next
    bm[t] <- mean(v)
    bs[t] <- stats::sd(v)
    if (bs[t] > 0) tv[t] <- est[t] / bs[t]
    lo[t] <- unname(stats::quantile(v, alpha / 2))
    hi[t] <- unname(stats::quantile(v, 1 - alpha / 2))
    pv[t] <- 2 * min(mean(v >= 0), mean(v <= 0))
  }
  adj <- if (all(is.na(pv))) pv else stats::p.adjust(pv, method = correction, n = length(pv))
  sig <- !is.na(adj) & adj <= alpha
  d <- data.frame(Tetrad = lab, Estimate = est, T_Value = tv, Boot_Mean = bm, Boot_SD = bs, lo = lo,
                  hi = hi, P_Value = pv, Adj_P = adj, Significant = sig)
  names(d)[6:7] <- c(paste0(alpha / 2 * 100, "% CI"), paste0((1 - alpha / 2) * 100, "% CI"))
  d
}

aw_cta_check_model <- function(seminr_model, fun) {
  if (!inherits(seminr_model, "seminr_model") || !is.matrix(seminr_model$mmMatrix) ||
      !is.matrix(seminr_model$smMatrix) || !is.data.frame(seminr_model$data)) {
    stop(sprintf("%s() needs a model estimated by seminr::estimate_pls().", fun), call. = FALSE)
  }
}

aw_cta_check_args <- function(nboot, alpha, borrow) {
  if (!is.numeric(nboot) || length(nboot) != 1L || !is.finite(nboot) || nboot < 0) {
    stop("nboot must be a number >= 0.", call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("alpha must be a number between 0 and 1.", call. = FALSE)
  }
  if (!(is.logical(borrow) || is.numeric(borrow)) || length(borrow) != 1L || is.na(borrow)) {
    stop("borrow must be TRUE or FALSE.", call. = FALSE)
  }
}

aw_cta_impl <- function(seminr_model, constructs, nboot, seed, alpha, correction, borrow, native,
                        compat = FALSE) {
  correction <- match.arg(correction, c("BH", "bonferroni", "none"))
  plan <- aw_cta_plan(seminr_model, constructs, as.logical(borrow), compat)
  if (is.null(plan)) return(NULL)
  empty <- data.frame(Construct = character(0), Mode = character(0), Indicators = integer(0),
                      Tetrads = integer(0), Significant = integer(0), Verdict = character(0))
  out <- list(construct_results = empty, tetrad_details = list(), nboot = nboot, alpha = alpha,
              correction = correction, skipped = plan$skipped, borrowing = list())
  class(out) <- c("cta_analysis", "list")
  if (!length(plan$specs)) return(out)
  set.seed(seed)
  data <- seminr_model$data
  used <- unique(unlist(lapply(plan$specs, function(z) z$items), use.names = FALSE))
  X <- as.matrix(data[, used, drop = FALSE])
  dimnames(X) <- NULL
  storage.mode(X) <- "double"
  at <- 0L
  sets <- lapply(plan$specs, function(z) {
    ts <- aw_cta_tetrad_set(z$items, z$pattern)
    cols <- match(z$items, used)
    S <- cov(X[, cols, drop = FALSE])
    r <- list(items = z$items, cols = cols, tix = ts$tix, lab = ts$lab, hoc = z$hoc,
              est = aw_cta_tetrads(S, ts$tix), at = at + seq_len(nrow(ts$tix)))
    at <<- at + nrow(ts$tix)
    r
  })
  R <- length(seq_len(nboot))
  hoc <- any(vapply(sets, function(z) z$hoc, NA))
  native <- native && !hoc && aw_can_run("aw_cta")
  boot <- if (R == 0L) {
    matrix(NA_real_, 0L, at)
  } else if (native) {
    aw_cta_boot_native(X, R, sets)
  } else {
    aw_cta_boot_r(seminr_model, X, R, sets)
  }
  details <- list()
  res <- vector("list", length(sets))
  for (s in seq_along(sets)) {
    z <- sets[[s]]
    d <- aw_cta_table(z$lab, z$est, boot[, z$at, drop = FALSE], alpha, correction)
    details[[plan$specs[[s]]$name]] <- d
    nsig <- sum(d$Significant)
    res[[s]] <- data.frame(Construct = plan$specs[[s]]$name, Mode = plan$specs[[s]]$mode,
                           Indicators = length(z$items), Tetrads = nrow(d), Significant = nsig,
                           Verdict = if (nsig > 0) "Reflective rejected" else "Reflective supported")
  }
  out$construct_results <- do.call(rbind, c(list(empty), res))
  out$tetrad_details <- details
  out$borrowing <- plan$borrowing
  out
}

#' CTA-PLS: are a construct's indicators consistent with a reflective model?
#'
#' Runs confirmatory tetrad analysis (CTA-PLS; Gudergan, Ringle, Wende and
#' Will, 2008) on a model estimated by `seminr`, as
#' `seminrExtras::assess_cta()` 1.0.4 does, with the same arguments, defaults
#' and result, bit for bit (class `cta_analysis`), except how reflective
#' common-factor constructs and Mode A higher-order constructs are classified
#' (see Details). The bootstrap of the indicator covariances runs as compiled
#' native code.
#'
#' A reflective measurement model implies that every tetrad of its indicator
#' covariances, \eqn{\sigma_{gh}\sigma_{ij} - \sigma_{gi}\sigma_{hj}}, vanishes.
#' For each construct with four or more indicators the analysis tests two
#' tetrads of every four indicators; a significant tetrad rejects the
#' reflective specification. With `borrow = TRUE`, a construct with three
#' indicators borrows the first indicator of an adjacent reflective construct
#' (all tetrads vanish), and one with two indicators the first two of any
#' adjacent construct (only one tetrad vanishes); the donor is the adjacent
#' construct with the most indicators, successors before predecessors, never
#' an interaction term or a higher-order construct. A higher-order
#' construct's lower-order construct scores are its indicators; it needs
#' four, and every bootstrap replicate then re-estimates the model with
#' `seminr` (in R, as the reference does). Interaction terms are not tested.
#'
#' Following `seminrExtras` 1.0.4: `set.seed(seed)`, then `nboot` replicates,
#' each resampling the cases with replacement; the percentile interval at
#' `alpha` (quantile type 7); the p-value `2 * min(P(t >= 0), P(t <= 0))`
#' over the replicates, adjusted within each construct by `correction`; a
#' tetrad is significant when its adjusted p-value is at most `alpha`. Fewer
#' than 10 usable replicates leave a tetrad's bootstrap columns `NA`.
#'
#' `seminrExtras` 1.0.4 counts only Mode A composites as reflective: it
#' labels the common-factor constructs of `seminr::reflective()` and Mode A
#' higher-order constructs `"Mode B (formative)"`, lets no common-factor
#' construct with two or three indicators borrow, and lets none give an
#' indicator to a construct with three. Arwad labels them
#' `"Reflective (common factor)"` and `"Mode A (reflective) [HOC]"` and treats
#' common factors as reflective when borrowing (ADR-0011, decision 6). Models
#' without them give `seminrExtras`' result.
#'
#' Load `seminrExtras` for its `print()` and `summary()` methods.
#'
#' @param seminr_model A model estimated by [seminr::estimate_pls()].
#' @param constructs The names of the constructs to test; `NULL` tests all.
#' @param nboot The number of bootstrap replicates.
#' @param seed The seed given to [set.seed()] before the bootstrap.
#' @param alpha The significance level, between 0 and 1.
#' @param correction The adjustment of the p-values within each construct:
#'   `"BH"` (Benjamini-Hochberg), `"bonferroni"` or `"none"`.
#' @param borrow Whether constructs with two or three indicators borrow
#'   indicators from adjacent constructs.
#' @return An object of class `cta_analysis`, as `seminrExtras::assess_cta()`
#'   returns it: `construct_results` (one row per construct tested),
#'   `tetrad_details` (one table per construct), `nboot`, `alpha`,
#'   `correction`, `skipped` and `borrowing`. `NULL`, with a warning, when no
#'   named construct is in the model.
#' @references Gudergan, S. P., Ringle, C. M., Wende, S., & Will, A. (2008).
#'   Confirmatory tetrad analysis in PLS path modeling. *Journal of Business
#'   Research*, 61(12), 1238-1249.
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
#'   cta <- aw_assess_cta(pls, nboot = 1000)
#'   cta$construct_results
#'   cta$tetrad_details$Image
#' }
#' }
#' @export
aw_assess_cta <- function(seminr_model, constructs = NULL, nboot = 5000, seed = 123, alpha = 0.05,
                          correction = "BH", borrow = TRUE) {
  aw_cta_check_model(seminr_model, "aw_assess_cta")
  aw_cta_check_args(nboot, alpha, borrow)
  aw_cta_impl(seminr_model, constructs, nboot, seed, alpha, correction, borrow, native = TRUE)
}
