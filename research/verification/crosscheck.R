# Optional. Run Rscript --vanilla research/verification/crosscheck.R from the repo root.
crosscheck <- function() {
  blood <- Sys.which("blood")
  if (!nzchar(blood))
    stop("Blood compiler missing from PATH. No cross-check ran.", call. = FALSE)
  blood <- normalizePath(blood, mustWork = TRUE)
  source("r/R/cvpat-pair.R", local = TRUE)

  # Fixed synthetic inputs only. Zero is an invalid key in this shared domain.
  top <- 2^53 - 1
  cases <- list(
    list(1, 1), list(c(501, 9, 27), c(501, 9, 27)),
    list(c(top, top - 1), c(top, top - 1)),
    list(numeric(), numeric()), list(numeric(), 1), list(1, numeric()),
    list(1, c(1, 2)), list(c(1, 2), 1),
    list(0, 0), list(c(1, 0), c(1, 9)), list(c(1, 9), c(1, 0)),
    list(c(2, 4, 2), c(2, 4, 2)), list(c(2, 2), c(2, 4)),
    list(c(9, 3, 4), c(9, 4, 3)), list(c(top, 1), c(top - 1, 1))
  )
  literal <- function(x) {
    if (!length(x)) return("[]")
    paste0("[", paste(sprintf("%.0f", x), collapse = ", "), "]")
  }
  tests <- vapply(seq_along(cases), function(i) {
    a <- cases[[i]][[1L]]
    b <- cases[[i]][[2L]]
    count <- tryCatch(aw_cvpat_check_ids(list(established = a, alternative = b)),
                      error = identity)
    accepted <- !inherits(count, "error")
    expected <- length(a) > 0L && identical(a, b) && all(a > 0) && !anyDuplicated(a)
    if (accepted != expected || (accepted && !isTRUE(count == length(a))))
      stop("Unexpected R decision on synthetic case ", i, call. = FALSE)
    call <- sprintf("paired_count(%s, %s)", literal(a), literal(b))
    check <- if (accepted) sprintf("%s? == %d", call, length(a)) else
      sprintf("(try %s) is .Err(_)", call)
    sprintf('test "R pairing case %d" { assert %s }', i, check)
  }, character(1))

  work <- tempfile("arwadrows-")
  stopifnot(dir.create(work))
  old <- getwd()
  on.exit({
    setwd(old)
    unlink(work, recursive = TRUE)
  }, add = TRUE)
  files <- file.path("research/verification/blood", c("package.blood", "rows.blood"))
  stopifnot(all(file.copy(files, work)))
  setwd(work)
  writeLines(c("namespace arwadrows", "", tests), "crosscheck_tests.blood")
  for (engine in c("vm", "native")) {
    if (system2(blood, c("test", "--engine", engine)) != 0L)
      stop("Blood cross-check failed on ", engine, ".", call. = FALSE)
  }
  message("R and both Blood engines agreed on ", length(cases), " synthetic cases.")
}

crosscheck()
