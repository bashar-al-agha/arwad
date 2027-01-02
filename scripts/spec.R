# Does every law of the specification have a test, and does every test name a law that exists?
#
#   Rscript scripts/spec.R                 checks the texts
#   Rscript scripts/spec.R laws.txt        also reads the output of the tests in verify/blood and
#                                          writes a table of the laws and what was checked
#
# The laws are the rows of the tables in spec/methods/*/README.md that begin with a number such as
# GLM-1 (ADR-0025). Run from the repository root.
args <- commandArgs(TRUE)
wrong <- character()
say <- function(...) wrong[length(wrong) + 1L] <<- paste0(...)
number <- "[A-Z]{2,}-[0-9]+"
found <- function(x) unlist(regmatches(x, gregexpr(number, x)))
prefix <- function(id) sub("-[0-9]+$", "", id)
read <- function(f) readLines(f, encoding = "UTF-8", warn = FALSE)

# The laws.
laws <- do.call(rbind, lapply(Sys.glob("spec/methods/*/README.md"), function(f) {
  row <- grep(paste0("^\\| ", number, " \\|"), read(f), value = TRUE)
  if (!length(row)) say(f, " has no law")
  cell <- strsplit(row, " *\\| *")
  data.frame(law = vapply(cell, `[`, "", 2L), name = sub("^\\*\\*([^*]+)\\.\\*\\*.*$", "\\1", vapply(cell, `[`, "", 3L)), method = basename(dirname(f)))
}))
if (anyDuplicated(laws$law)) say("two laws have the number ", paste(laws$law[duplicated(laws$law)], collapse = ", "))
for (m in split(laws, laws$method)) {
  want <- paste0(prefix(m$law[1L]), "-", seq_along(m$law))
  if (!identical(m$law, want)) say("the laws of ", m$method[1L], " are numbered ", paste(m$law, collapse = ", "))
  # The front page names the first and the last law of each method.
  row <- grep(paste0("(methods/", m$method[1L], "/)"), read("spec/README.md"), fixed = TRUE, value = TRUE)
  if (length(row) != 1L || !setequal(found(row), m$law[c(1L, nrow(m))])) say("spec/README.md does not list ", m$method[1L], " with ", m$law[1L], " to ", m$law[nrow(m)])
}

# The tests: in Blood each begins with the number of its law; in R those of a law name it.
names_of <- function(files, pattern) unlist(lapply(files, function(f) {
  x <- read(f)
  hit <- regmatches(x, regexec(pattern, x))
  vapply(hit[lengths(hit) > 1L], `[`, "", 2L)
}))
blood <- names_of(Sys.glob("verify/blood/*_tests.blood"), "^test \"([^\"]*)\"")
inr <- names_of(Sys.glob("r/tests/testthat/test-*.R"), "^test_that\\(\"([^\"]*)\"")
inr <- inr[grepl(paste0("\\b(", paste(unique(prefix(laws$law)), collapse = "|"), ")-[0-9]"), inr)]
without <- blood[!grepl(paste0("^", number, " "), blood)]
if (length(without)) say("tests in verify/blood without the number of a law: ", paste(without, collapse = "; "))
unknown <- setdiff(found(c(blood, inr)), laws$law)
if (length(unknown)) say("tests name laws that do not exist: ", paste(unknown, collapse = ", "))
laws$blood <- laws$law %in% found(blood)
laws$r <- laws$law %in% found(inr)
if (any(!laws$blood & !laws$r)) say("laws without a test: ", paste(laws$law[!laws$blood & !laws$r], collapse = ", "))

# What the tests in Blood said.
if (length(args)) {
  out <- read(args[1L])
  held <- regmatches(out, regexec(paste0("law (", number, "): ([0-9]+) data sets"), out))
  held <- do.call(rbind, held[lengths(held) > 0L])
  noticed <- unlist(regmatches(out, gregexpr(paste0("law ", number, " notices a falsified result"), out)))
  laws$sets <- vapply(laws$law, function(l) sum(as.numeric(held[held[, 2L] == l, 3L])), 0)
  laws$falsified <- vapply(laws$law, function(l) sum(found(noticed) == l), 0)
  if (any(laws$blood & laws$sets < 1000)) say("laws checked on fewer than 1,000 data sets: ", paste(laws$law[laws$blood & laws$sets < 1000], collapse = ", "))
  if (any(laws$blood & laws$falsified == 0)) say("laws whose test was not shown a falsified result: ", paste(laws$law[laws$blood & laws$falsified == 0], collapse = ", "))
  cat("## The laws of the specification\n\n")
  cat("| Law | What it says | Random data sets | Falsified results noticed | Tests |\n|---|---|---:|---:|---|\n")
  cat(sprintf("| %s | %s | %s | %s | %s |\n", laws$law, laws$name, ifelse(laws$blood, format(laws$sets, big.mark = ",", trim = TRUE), ""),
              ifelse(laws$blood, laws$falsified, ""), ifelse(laws$blood & laws$r, "Blood, R", ifelse(laws$blood, "Blood", "R"))), sep = "")
} else {
  cat(nrow(laws), "laws of", length(unique(laws$method)), "methods;", sum(laws$blood), "with a test in Blood,", sum(laws$r), "with one in R\n")
}
if (length(wrong)) {
  cat("\n", paste0("WRONG: ", wrong, "\n"), sep = "")
  quit(status = 1L)
}
