# Runs the R blocks of a guide in order, in one session, and compares what they print with the "#>" lines in the guide,
# so that every number on https://arwad.dev can be checked. Files that the blocks write go to a temporary folder.
# From the repository root: Rscript scripts/check_guide.R r/vignettes/articles/dea.Rmd
path <- commandArgs(TRUE)[1L]
lines <- readLines(path, encoding = "UTF-8")
open <- grep("^```r\\s*$", lines)
close <- vapply(open, function(i) i + which(lines[-seq_len(i)] == "```")[1L], 0)
env <- new.env(parent = globalenv())
options(width = 80)
setwd(tempdir())
trim <- function(x) {
  x <- sub("\\s+$", "", x)
  x[cumsum(nzchar(x)) > 0]
}
wrong <- 0L
shown <- 0L
for (b in seq_along(open)) {
  block <- lines[seq(open[b] + 1L, length.out = close[b] - open[b] - 1L)]
  out <- grepl("^#>", block)
  # Pieces of code, each with the output lines that follow it.
  piece <- cumsum(c(TRUE, out[-length(out)] & !out[-1L]))
  for (p in unique(piece)) {
    code <- block[piece == p & !out]
    want <- trim(sub("^#> ?", "", block[piece == p & out]))
    got <- utils::capture.output(withCallingHandlers(
      for (e in parse(text = code, keep.source = FALSE)) {
        v <- withVisible(eval(e, env))
        if (v$visible) print(v$value)
      },
      message = function(m) {
        cat(conditionMessage(m))
        invokeRestart("muffleMessage")
      }))
    got <- trim(got)
    if (length(want)) {
      shown <- shown + 1L
      if (!identical(want, got[seq_along(want)]) || length(got) > length(want)) {
        wrong <- wrong + 1L
        cat("\n", basename(path), ":", open[b] + 1L, "\n--- in the guide\n", paste0(want, "\n"), "--- printed\n",
            paste0(got, "\n"), sep = "")
      }
    } else if (length(got)) {
      cat("\n", basename(path), ":", open[b] + 1L, " prints this, which the guide does not show\n", paste0(got, "\n"), sep = "")
    }
  }
}
cat("\n", basename(path), ": ", length(open), " blocks run, ", shown, " outputs compared, ", wrong, " different\n", sep = "")
if (wrong) quit(status = 1L)
