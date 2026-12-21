#' Audit two ordered survey items with one row per eligible record
#'
#' Preserve the full eligible sample when one or both answers are missing.
#' Ordered factors make the rating direction explicit. Align both vectors
#' by row before calling. Include every eligible record, even if both values
#' are missing, and check unexpected labels before converting to factors.
#'
#' @param x,y Ordered factor vectors of equal length, low to high. Use
#'   ordinary missing values, never an explicit missing factor level.
#' @param errors,threshold,confidence Passed to [aw_ordinal_audit()].
#' @return The result of [aw_ordinal_audit()] with a complete record
#'   frequency table (counts) and a breakdown of incomplete records
#'   (missing_by_item). Unobserved levels are dropped, preserving order.
#' @details This research diagnostic assumes independent identically
#'   distributed eligible observations, continuous latent margins and
#'   fixed ordered measurement. A partially observed pair counts once
#'   as incomplete. No category is inferred from its observed component.
#'   For entirely missing pairs a single zero cell represents the empty
#'   complete table. The dense table is limited to one million cells.
#' @examples
#' x <- ordered(c(1, 1, 2, NA, NA), levels = 1:2)
#' y <- ordered(c(1, 2, NA, 2, NA), levels = 1:2)
#' aw_ordinal_items(x, y)$missing_by_item
#' @export
aw_ordinal_items <- function(x, y, errors = 0, threshold = 0,
                             confidence = 0.95) {
  check_item <- function(z) {
    if (!is.ordered(z) || !is.factor(z) || !is.null(dim(z)) ||
        anyNA(levels(z)) || anyDuplicated(levels(z)) > 0L ||
        typeof(z) != "integer") {
      stop("Use ordered factors with ordinary NA and unique, nonmissing levels.")
    }
    code <- as.integer(z)
    if (any(code < 1L | code > nlevels(z), na.rm = TRUE)) {
      stop("Invalid factor code.")
    }
    code
  }
  if (length(x) != length(y) || length(x) < 2 || length(x) > 2^27) {
    stop("Supply the same 2 to 2^27 eligible records in x and y.")
  }
  a <- check_item(x)
  b <- check_item(y)
  ma <- is.na(a)
  mb <- is.na(b)
  ok <- !(ma | mb)
  if (any(ok)) {
    u <- sort(unique(a[ok]))
    v <- sort(unique(b[ok]))
    if (as.double(length(u)) * length(v) > 1e6) {
      stop("More than one million occupied-level combinations. Check the item scales.")
    }
    counts <- table(x = factor(a[ok], levels = u, labels = levels(x)[u]),
                    y = factor(b[ok], levels = v, labels = levels(y)[v]))
  } else {
    counts <- matrix(0L, 1L, 1L)
  }
  stopifnot(sum(counts) == sum(ok))
  z <- aw_ordinal_audit(counts, sum(!ok), errors, threshold, confidence)
  z$counts <- counts
  z$missing_by_item <- c(x_only = sum(ma & !mb), y_only = sum(!ma & mb),
                         both = sum(ma & mb))
  z
}
