# Input checks only. Do not sort a fitted model, draw random numbers, or
# include case identifiers or observed values in diagnostics.
aw_cvpat_check_ids <- function(case_ids) {
  if (!is.list(case_ids) || is.object(case_ids) || !is.null(dim(case_ids)) ||
      length(case_ids) != 2L || !setequal(names(case_ids), c("established", "alternative"))) {
    stop("case_ids must be a list with entries named established and alternative.", call. = FALSE)
  }
  check <- function(x) {
    if (is.object(x) || !is.null(dim(x)) || !length(x) ||
        !(typeof(x) %in% c("character", "integer", "double")) || anyNA(x)) {
      stop("Case IDs must be nonempty plain vectors without missing values.", call. = FALSE)
    }
    if (is.character(x)) {
      if (any(!nzchar(trimws(x, whitespace = "[\\h\\v]")))) {
        stop("Case IDs cannot be blank.", call. = FALSE)
      }
    } else {
      if (any(!is.finite(x) | x <= 0 | x >= 2^53 | x != trunc(x))) {
        stop("Use positive whole-number case IDs below 2^53 or supply character IDs.", call. = FALSE)
      }
    }
    if (anyDuplicated(x)) stop("Case IDs must be unique in each model.", call. = FALSE)
    x
  }
  a <- check(case_ids[["established"]])
  b <- check(case_ids[["alternative"]])
  if (is.character(a) != is.character(b)) {
    stop("Use the same kind of case IDs for both models.", call. = FALSE)
  }
  if (length(a) != length(b) || !setequal(a, b)) {
    stop("The models have different sets of case IDs.", call. = FALSE)
  }
  if (any(a != b)) {
    stop("Case IDs differ in row order. Align the source data and refit the models.", call. = FALSE)
  }
  length(a)
}

aw_cvpat_check_pair <- function(established, alternative, case_ids) {
  n <- aw_cvpat_check_ids(case_ids)
  targets <- function(model) {
    sm <- model[["smMatrix"]]
    mm <- model[["mmMatrix"]]
    fields <- c("construct", "measurement", "type")
    if (!is.matrix(sm) || !"target" %in% colnames(sm) ||
        !is.matrix(mm) || !all(fields %in% colnames(mm))) {
      stop("Cannot verify CVPAT target definitions.", call. = FALSE)
    }
    endo <- unique(sm[, "target"])
    map <- mm[mm[, "construct"] %in% endo, fields, drop = FALSE]
    if (!length(endo) || anyNA(endo) || any(!nzchar(endo)) || "Overall" %in% endo ||
        !setequal(endo, map[, "construct"]) || anyNA(map) || any(!nzchar(map)) ||
        anyDuplicated(mm[, "measurement"]) || !all(map[, "type"] %in% c("A", "B", "C"))) {
      stop("Missing or ambiguous CVPAT target definitions.", call. = FALSE)
    }
    map
  }
  a <- targets(established)
  b <- targets(alternative)
  items <- a[, "measurement"]
  if (!setequal(items, b[, "measurement"]) ||
      !identical(unname(a), unname(b[match(items, b[, "measurement"]), , drop = FALSE]))) {
    stop("CVPAT target indicators, construct assignments or measurement modes differ.", call. = FALSE)
  }

  # The native and delegated paths can read different representations.
  # Check both, addressed by indicator name, ignoring incidental row names.
  for (field in c("rawdata", "data")) {
    get_values <- function(model) {
      x <- model[[field]]
      if (!(is.data.frame(x) || is.matrix(x)) || nrow(x) != n) {
        stop("Case ID counts must match the rows of both fitted models.", call. = FALSE)
      }
      if (anyDuplicated(colnames(x)) || !all(items %in% colnames(x))) {
        stop("Missing or ambiguous target data columns.", call. = FALSE)
      }
      y <- as.matrix(x[, items, drop = FALSE])
      if (!is.numeric(y) || !all(is.finite(y))) {
        stop("Checked CVPAT requires finite numeric target observations.", call. = FALSE)
      }
      y
    }
    if (any(get_values(established) != get_values(alternative))) {
      stop("Target observations differ between models in ", field, ".", call. = FALSE)
    }
  }
  invisible(n)
}
