# Adds the native code of arwad's own engines to a copy of the package, so that its users need
# neither Goose nor, for binary packages, a C compiler (docs/adr/0024-ready-made-engines.md).
#
#   Rscript scripts/engines.R <folder of the copy>
#
# Needs Goose (ARWAD_GOOSE or the PATH) and arwad installed from the same source. Writes into
# the copy: src/ (the runtime of Goose once, three files for each engine, the registration and
# Makevars), R/sysdata.rda (the table `aw_ready`) and a line in NAMESPACE.
library(arwad)
to <- commandArgs(TRUE)
to <- to[!grepl("[.]R$", to)][1L]
if (is.na(to) || !file.exists(file.path(to, "DESCRIPTION"))) stop("which folder has the copy of the package?")
goose <- aw_toolchain()
if (!goose$ok) stop(goose$reason)
src <- file.path(to, "src")
if (dir.exists(src)) stop(src, " is there already")
dir.create(src)
write <- function(text, file) {
  con <- file(file.path(src, file), "wb")
  on.exit(close(con))
  writeLines(text, con, useBytes = TRUE)
}

here <- asNamespace("arwad")
engines <- here$aw_engines
stopifnot(identical(read.dcf(file.path(to, "DESCRIPTION"), "Version")[[1L]], as.character(packageVersion("arwad"))))
ready <- list()
made <- list()
work <- tempfile("engines")
dir.create(work)
file.copy(system.file("runtime", "aw_rt.h", package = "arwad", mustWork = TRUE), work)
for (name in names(engines)) {
  id <- sub("^aw_", "", name)
  kernel <- get(engines[[name]][1L], envir = here, inherits = FALSE)
  key <- engines[[name]][2L]
  code <- here$aw_codegen(here$aw_check(kernel), kernel, here$aw_parse_key(key), name)
  unit <- gsub("@H@", id, code$goose, fixed = TRUE)
  writeLines(unit, file.path(work, paste0(id, ".goose")), useBytes = TRUE)
  out <- here$aw_run(goose$goose, c("-O2", "--standalone", "--header", paste0(id, ".h"), "--include", "aw_rt.h", "-o", paste0(id, ".c"), paste0(id, ".goose")), work)
  if (!out$ok) stop(name, ": ", paste(out$out, collapse = "\n"))
  made[[id]] <- list(c = readLines(file.path(work, paste0(id, ".c"))), h = readLines(file.path(work, paste0(id, ".h"))), shim = gsub("unit.h", paste0(id, ".h"), gsub("@H@", id, code$shim, fixed = TRUE), fixed = TRUE))
  # The first line of the generated code has the version of arwad.
  ready[[name]] <- list(key = key, signature = code$signature, bails = code$bails, hash = here$aw_hash(sub("^[^\n]*\n", "", unit)))
  cat(sprintf("%-16s %7.0f KB of C\n", name, sum(nchar(made[[id]]$c, "bytes") + 1) / 1000))
}

# Every program starts with the same runtime: once is enough. Spaces at the start of lines
# are a third of the text.
short <- function(x) sub("^[ \t]+", "", x)
n <- min(lengths(lapply(made, `[[`, "c")))
first <- vapply(made, function(m) m$c[2:n], character(n - 1L))
same <- which(rowSums(first != first[, 1L]) > 0)[1L] - 1L
stopifnot(same > 1000L)
write(c("/* The runtime of the Goose compiler (https://github.com/aardappel/goose, Apache License 2.0),", " * version 2026.3, as it writes it into every program. */", "/*", short(first[seq_len(same), 1L])), "goose_rt.h")
# Each engine has its own copy of the runtime (all of it static), so that they do not share
# any state; the few names that are not static get the engine's name.
own <- c("goose_init", "aw_jump", "aw_start", "aw_stopped", "aw_res_take")
for (id in names(made)) {
  names <- sprintf("#define %s %s_%s", own, own, id)
  write(c(sprintf("/* arwad's engine %s: written by scripts/engines.R with Goose from r/R. Do not edit. */", id), names, "#include \"goose_rt.h\"", short(made[[id]]$c[-seq_len(same + 1L)])), paste0(id, ".c"))
  write(made[[id]]$h, paste0(id, ".h"))
  write(c(names, made[[id]]$shim), paste0(id, "_call.c"))
}
routines <- paste0("aw_call_", names(made))
write(c("/* The routines of arwad's engines. Written by scripts/engines.R. */", "#include <R.h>", "#include <Rinternals.h>", "#include <R_ext/Rdynload.h>", "#include <R_ext/Visibility.h>", "",
        sprintf("SEXP %s(SEXP);", routines), "", "static const R_CallMethodDef routines[] = {", sprintf("    {\"%s\", (DL_FUNC) &%s, 1},", routines, routines), "    {NULL, NULL, 0}", "};", "",
        "void attribute_visible R_init_arwad(DllInfo *dll)", "{", "    R_registerRoutines(dll, NULL, routines, NULL, NULL);", "    R_useDynamicSymbols(dll, FALSE);", "    R_forceSymbols(dll, TRUE);", "}"), "init.c")
write(c("PKG_CPPFLAGS = -I../inst/runtime", here$aw_makevars[1L], "PKG_LIBS = $(LAPACK_LIBS) $(BLAS_LIBS) $(FLIBS)"), "Makevars")
aw_ready <- ready
save(aw_ready, file = file.path(to, "R", "sysdata.rda"), version = 3L, compress = "xz")
cat("useDynLib(arwad, .registration = TRUE)\n", file = file.path(to, "NAMESPACE"), append = TRUE)
# Whose code is in src/goose_rt.h.
cat("\nsrc/ has the native code of the engines, written by the Goose compiler, with its runtime", "(src/goose_rt.h; https://github.com/aardappel/goose, by Wouter van Oortmerssen, Apache License 2.0).", file = file.path(to, "inst", "NOTICE"), sep = "\n", append = TRUE)
about <- readLines(file.path(to, "DESCRIPTION"))
from <- grep("^    person", about)
i <- grep("ORCID", about)
stopifnot(length(from) == 1L, length(i) == 1L, i > from, endsWith(about[i], "))"))
about[from] <- sub("person", "c(person", about[from], fixed = TRUE)
about[i] <- paste0(about[i], ",")
about <- append(about, "      person(\"Wouter\", \"van Oortmerssen\", role = \"cph\", comment = \"Goose runtime, src/goose_rt.h\"))", i)
writeLines(about, file.path(to, "DESCRIPTION"))
stopifnot(length(eval(parse(text = read.dcf(file.path(to, "DESCRIPTION"), "Authors@R")[[1L]]))) == 2L)
unlink(work, recursive = TRUE)
size <- function(f) sum(file.size(list.files(f, full.names = TRUE))) / 1e6
cat(sprintf("%d engines, %.1f MB in %s\n", length(ready), size(src), src))
