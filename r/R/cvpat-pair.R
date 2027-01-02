# Input checks only. Do not sort a fitted model, draw random numbers, or
# include case identifiers or observed values in diagnostics.
aw_cvpat_pair_error <- function(reason, ...) {
  stop(errorCondition(paste0(...), class = "aw_cvpat_pair_error", reason = reason, call = NULL))
}

aw_cvpat_check_ids <- function(case_ids) {
  if (!is.list(case_ids) || is.object(case_ids) || !is.null(dim(case_ids)) ||
      length(case_ids) != 2L || !setequal(names(case_ids), c("established", "alternative"))) {
    aw_cvpat_pair_error("invalid_ids", "case_ids must be a list with entries named established and alternative.")
  }
  check <- function(x) {
    if (is.object(x) || !is.null(dim(x)) || !length(x) ||
        !(typeof(x) %in% c("character", "integer", "double")) || anyNA(x)) {
      aw_cvpat_pair_error("invalid_ids", "Case IDs must be nonempty plain vectors without missing values.")
    }
    if (is.character(x)) {
      if (any(!nzchar(trimws(x, whitespace = "[\\h\\v]")))) {
        aw_cvpat_pair_error("invalid_ids", "Case IDs cannot be blank.")
      }
    } else {
      if (any(!is.finite(x) | x <= 0 | x >= 2^53 | x != trunc(x))) {
        aw_cvpat_pair_error("invalid_ids", "Use positive whole-number case IDs below 2^53 or supply character IDs.")
      }
    }
    if (anyDuplicated(x)) aw_cvpat_pair_error("duplicate_ids", "Case IDs must be unique in each model.")
    x
  }
  a <- check(case_ids[["established"]])
  b <- check(case_ids[["alternative"]])
  if (is.character(a) != is.character(b)) {
    aw_cvpat_pair_error("invalid_ids", "Use the same kind of case IDs for both models.")
  }
  if (length(a) != length(b) || !setequal(a, b)) {
    aw_cvpat_pair_error("case_set", "The models have different sets of case IDs.")
  }
  if (any(a != b)) {
    aw_cvpat_pair_error("case_order", "Case IDs differ in row order. Align the source data and refit the models.")
  }
  length(a)
}

# Without keys the rows can only be compared by what is in them: every indicator that both models use
# has the same values, and the same gaps, in the data that the models were given.
aw_cvpat_check_rows <- function(established, alternative) {
  x <- as.data.frame(established[["rawdata"]])
  y <- as.data.frame(alternative[["rawdata"]])
  if (nrow(x) != nrow(y)) aw_cvpat_pair_error("row_count", "The models have different numbers of cases.")
  both <- Reduce(intersect, list(established[["mmMatrix"]][, "measurement"], alternative[["mmMatrix"]][, "measurement"],
                                 names(x), names(y)))
  same <- function(v) {
    gap <- is.na(x[[v]])
    !any(gap != is.na(y[[v]])) && all(x[[v]][!gap] == y[[v]][!gap])
  }
  if (!all(vapply(both, same, TRUE))) {
    aw_cvpat_pair_error("shared_values", "An indicator that both models use has different values in the same row. ",
                        "If the rows are the same cases, supply case_ids.")
  }
}

aw_cvpat_check_pair <- function(established, alternative, case_ids = NULL) {
  keys <- !is.null(case_ids)
  n <- if (keys) aw_cvpat_check_ids(case_ids) else NROW(established[["data"]])
  targets <- function(model) {
    sm <- model[["smMatrix"]]
    mm <- model[["mmMatrix"]]
    fields <- c("construct", "measurement", "type")
    if (!is.matrix(sm) || anyDuplicated(colnames(sm)) || !"target" %in% colnames(sm) ||
        !is.matrix(mm) || anyDuplicated(colnames(mm)) || !all(fields %in% colnames(mm))) {
      aw_cvpat_pair_error("target_definition", "Cannot verify CVPAT target definitions.")
    }
    endo <- unique(sm[, "target"])
    map <- mm[mm[, "construct"] %in% endo, fields, drop = FALSE]
    if (!length(endo) || anyNA(endo) || any(!nzchar(endo)) || "Overall" %in% endo ||
        !setequal(endo, map[, "construct"]) || anyNA(map) || any(!nzchar(map)) ||
        anyDuplicated(mm[, "measurement"]) || !all(map[, "type"] %in% c("A", "B", "C", "UNIT"))) {
      aw_cvpat_pair_error("target_definition", "Missing or ambiguous CVPAT target definitions.")
    }
    for (target in endo) {
      modes <- map[map[, "construct"] == target, "type"]
      if (length(unique(modes)) != 1L) {
        aw_cvpat_pair_error("target_definition", "Each CVPAT target must have exactly one measurement mode.")
      }
    }
    map
  }
  a <- targets(established)
  b <- targets(alternative)
  items <- a[, "measurement"]
  if (!setequal(items, b[, "measurement"]) ||
      !identical(unname(a), unname(b[match(items, b[, "measurement"]), , drop = FALSE]))) {
    aw_cvpat_pair_error("target_definition",
                        "CVPAT target indicators, construct assignments or measurement modes differ.")
  }

  # The native and delegated paths can read different representations.
  # Check both, addressed by indicator name, ignoring incidental row names.
  for (field in c(if (keys) "rawdata", "data")) {
    get_values <- function(model) {
      x <- model[[field]]
      if (!(is.data.frame(x) || is.matrix(x)) || nrow(x) != n) {
        aw_cvpat_pair_error("row_count", if (keys) "Case ID counts must match the rows of both fitted models."
                                         else "The models have different numbers of cases.")
      }
      if (anyDuplicated(colnames(x)) || !all(items %in% colnames(x))) {
        aw_cvpat_pair_error("target_columns", "Missing or ambiguous target data columns.")
      }
      y <- x[, items, drop = FALSE]
      # A mixed data frame can silently turn logical observations into 0/1.
      if (is.data.frame(y) && !all(vapply(y, function(z) is.numeric(z) && is.null(dim(z)), TRUE))) {
        aw_cvpat_pair_error("target_values", "Checked CVPAT requires numeric target columns.")
      }
      y <- as.matrix(y)
      if (!is.numeric(y) || !all(is.finite(y))) {
        aw_cvpat_pair_error("target_values", "Checked CVPAT requires finite numeric target observations.")
      }
      y
    }
    if (any(get_values(established) != get_values(alternative))) {
      aw_cvpat_pair_error("target_values", "Target observations differ between models in ", field, ".")
    }
  }
  if (!keys) aw_cvpat_check_rows(established, alternative)
  invisible(n)
}
