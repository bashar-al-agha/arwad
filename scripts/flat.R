# The flat C interface to arwad's engines, for programs that are not R (docs/adr/0025-specification.md).
#
#   Rscript scripts/flat.R <src/ of the package with ready-made engines> <verify/>
#
# Needs that package installed. For each engine of the table `aw_engines` (r/R/ready.R) it writes a C
# function with plain arguments: a vector is a pointer and a length, a matrix also has its rows and
# columns, and the result comes back as doubles. It links them with the installed arwad.so, so that
# other programs call the same machine code as R does, and declares them for Blood
# (verify/blood/engines.blood). Everything it writes is made new each time and not kept in git.
library(arwad)
args <- commandArgs(TRUE)
src <- normalizePath(args[1L], mustWork = TRUE)
to <- normalizePath(args[2L], mustWork = TRUE)
here <- asNamespace("arwad")
engines <- here$aw_engines
made <- file.path(to, "flat", "made")
dir.create(made, showWarnings = FALSE)

# Words that Blood keeps for itself, among those an argument could have.
taken <- c("as", "break", "catch", "const", "continue", "defer", "else", "enum", "fail", "fails", "false", "fn", "for", "from", "if", "in", "is",
           "layer", "let", "linear", "loop", "match", "move", "mut", "needs", "out", "priv", "provide", "pub", "recur", "region", "return",
           "service", "struct", "test", "true", "try", "type", "view", "where", "while")
declared <- character()
for (name in names(engines)) {
  id <- sub("^aw_", "", name)
  key <- here$aw_parse_key(engines[[name]][2L])
  arg <- make.unique(tolower(gsub(".", "_", names(formals(get(engines[[name]][1L], envir = here))), fixed = TRUE)), "_")
  arg[arg %in% taken] <- paste0(arg[arg %in% taken], "_")
  stopifnot(length(arg) == length(key))
  c_type <- c(dbl = "double", int = "int32_t", lgl = "int32_t")
  slice <- c(dbl = "sl_f64", int = "sl_i32", lgl = "sl_i32")
  blood <- c(dbl = "f64", int = "i32", lgl = "i32")
  field <- outer <- take <- give <- decl <- character()
  for (i in seq_along(arg)) {
    a <- arg[i]
    type <- key[[i]]$type
    if (key[[i]]$kind == "s") {
      field <- c(field, sprintf("%s %s;", c_type[[type]], a))
      outer <- c(outer, sprintf("%s %s", c_type[[type]], a))
      take <- c(take, a)
      give <- c(give, paste0("a->", a))
      decl <- c(decl, sprintf("%s: %s", a, blood[[type]]))
      next
    }
    field <- c(field, sprintf("%s %s;", slice[[type]], a))
    outer <- c(outer, sprintf("const %s *%s, size_t %s_len", c_type[[type]], a, a))
    take <- c(take, sprintf("{(%s *) %s, (int64_t) %s_len}", c_type[[type]], a, a))
    give <- c(give, paste0("a->", a))
    decl <- c(decl, sprintf("%s: [%s]", a, blood[[type]]))
    if (key[[i]]$kind == "m") {
      field <- c(field, sprintf("int64_t %s_rows, %s_cols;", a, a))
      outer <- c(outer, sprintf("int64_t %s_rows, int64_t %s_cols", a, a))
      take <- c(take, paste0(a, c("_rows", "_cols")))
      give <- c(give, paste0("a->", a, c("_rows", "_cols")))
      decl <- c(decl, paste0(a, c("_rows", "_cols"), ": i64"))
    }
  }
  text <- c("/* Written by scripts/flat.R. Do not edit. */",
            sprintf("#define goose_init goose_init_%s", id),
            sprintf("#include \"%s.h\"", id),
            "#include \"flat.h\"", "#include <math.h>", "#include <setjmp.h>", "",
            sprintf("extern jmp_buf aw_jump_%s;", id),
            sprintf("int aw_start_%s(void);", id),
            sprintf("int32_t aw_stopped_%s(void);", id),
            sprintf("int aw_res_take_%s(void **buf, int64_t *len, int64_t *nr, int64_t *nc);", id), "",
            "typedef struct {", paste0("    ", field),
            "    double *out; size_t cap; int64_t *len, *rows, *cols; int32_t st;", "} call;", "",
            "static void go(void *p)", "{", "    call *a = p;", "    static int ready = 0;",
            "    if (!ready) {", "        static char name[] = \"R\";", "        static char *argv[] = {name, NULL};",
            "        goose_init(1, argv);", sprintf("        if (!aw_start_%s()) { a->st = -2; return; }", id), "        ready = 1;", "    }",
            sprintf("    if (_setjmp(aw_jump_%s) == 0)", id),
            sprintf("        a->st = aw_entry_%s(%s, arwad_flat_na(), NAN, INFINITY);", id, paste(give, collapse = ", ")),
            "    else", sprintf("        a->st = aw_stopped_%s();", id),
            "    void *buf = NULL;", "    int64_t len = 0, nr = -1, nc = -1;",
            sprintf("    int type = aw_res_take_%s(&buf, &len, &nr, &nc);", id),
            "    a->st = arwad_flat_take(a->st, type, buf, len, a->out, a->cap);",
            "    *a->len = len;", "    *a->rows = nr;", "    *a->cols = nc;", "}", "",
            sprintf("int32_t arwad_%s(%s, double *out, size_t cap, int64_t *len, int64_t *rows, int64_t *cols)", id, paste(outer, collapse = ", ")),
            "{", sprintf("    call a = {%s, out, cap, len, rows, cols, 0};", paste(take, collapse = ", ")),
            "    arwad_flat_run(go, &a);", "    return a.st;", "}")
  writeLines(text, file.path(made, paste0(id, ".c")))
  declared <- c(declared, sprintf("    fn %s(%s, mut out: [f64], mut len: i64, mut rows: i64, mut cols: i64) -> i32 = \"arwad_%s\"", id, paste(decl, collapse = ", "), id))
}
writeLines(c("/// arwad's engines, as other languages can call them. Written by scripts/flat.R. Do not edit.",
             "///", "/// Each gives a status: 0 for a result in `out`; more than 1 where the engine hands the case back",
             "/// to GNU R; -1 if `out` is too small, where `len` says how many numbers there are.",
             "namespace arwad", "", "pub extern service Engines {", declared, "}"), file.path(to, "blood", "engines.blood"))

so <- file.path(system.file("libs", package = "arwad", mustWork = TRUE), "arwad.so")
lib <- file.path(to, "blood", "vendor", "lib")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
run <- c("-shared", "-fPIC", "-O2", "-Wall", "-Wextra", "-Wno-missing-braces", paste0("-I", shQuote(src)), paste0("-I", shQuote(file.path(to, "flat"))),
         shQuote(file.path(to, "flat", "flat.c")), shQuote(list.files(made, "[.]c$", full.names = TRUE)), "-o", shQuote(file.path(lib, "libarwad_flat.so")),
         shQuote(so), paste0("-Wl,-rpath,", dirname(so)), paste0("-L", shQuote(file.path(R.home(), "lib"))), "-lR", paste0("-Wl,-rpath,", file.path(R.home(), "lib")), "-lm", "-lpthread")
stopifnot(system2("cc", run) == 0L)
cat(sprintf("%d engines in %s\n", length(engines), file.path(lib, "libarwad_flat.so")))
