# The package's own engines and the native code that can come with them (ADR-0024).

ready <- function() get0("aw_ready", envir = asNamespace("arwad"), inherits = FALSE)

test_that("the table of the engines names their functions and has a type for every argument", {
  engines <- arwad:::aw_engines
  expect_false(anyDuplicated(names(engines)) > 0L)
  for (name in names(engines)) {
    f <- get(engines[[name]][1L], envir = asNamespace("arwad"))
    expect_length(arwad:::aw_parse_key(engines[[name]][2L]), length(formals(f)))
  }
  # Every function that the package compiles for itself is in the table, under the same name.
  used <- unlist(lapply(ls(asNamespace("arwad"), all.names = TRUE), function(n) {
    f <- get(n, envir = asNamespace("arwad"))
    if (!is.function(f)) return(NULL)
    calls <- list()
    look <- function(e) {
      if (is.call(e) && identical(e[[1L]], as.name("aw_compile")) && !is.null(e$name)) calls[[length(calls) + 1L]] <<- e
      if (is.recursive(e) && !is.environment(e)) for (x in as.list(e)) if (!missing(x)) look(x)
    }
    look(body(f))
    vapply(calls, function(e) if (is.character(e$name)) paste(e$name, deparse(e[[2L]])) else NA_character_, "")
  }))
  used <- used[!is.na(used)]
  expect_gt(length(used), 10L)
  expect_true(all(used %in% paste(names(engines), vapply(engines, `[[`, "", 1L))))
})

test_that("the engines get arguments of the types in the table", {
  skip_if_no_engines()
  set.seed(1)
  X <- cbind(1, matrix(rnorm(60), 30))
  y <- rnorm(30)
  aw_boot_ols(X, y, 99L)
  aw_boot_glm(X, as.numeric(y > 0), stats::binomial(), B = 99L)
  aw_arima(y, c(1, 0, 0))
  aw_garch(rnorm(300), checks = FALSE)
  aw_meta(data.frame(effect = rnorm(20), variance = 0.1), study = rep(1:10, 2), B = 99, checks = FALSE)
  units <- c(aw_boot_ols = "boot_ols", aw_glm = "glm", aw_arima = "arima", aw_garch = "garch", aw_meta2 = "meta2")
  if (requireNamespace("seminr", quietly = TRUE)) {
    m <- suppressMessages(seminr::estimate_pls(seminr::mobi, seminr::constructs(
      seminr::composite("Image", seminr::multi_items("IMAG", 1:3)),
      seminr::composite("Value", seminr::multi_items("PERV", 1:2))),
      seminr::relationships(seminr::paths(from = "Image", to = "Value"))))
    aw_boot_pls(m, nboot = 20L, seed = 1L)
    units <- c(units, aw_pls = "pls")
  }
  for (name in names(units)) {
    st <- attr(arwad:::aw_state[[units[[name]]]], "arwad_state")
    expect_true(arwad:::aw_engines[[name]][2L] %in% ls(st$specs), label = paste(name, "has the types of the table"))
  }
})

test_that("engines that came with the package are used, and are those of this version", {
  skip_if(is.null(ready()), "this package has no ready-made engines")
  engines <- arwad:::aw_engines
  expect_identical(names(ready()), names(engines))
  for (name in names(engines)) {
    f <- get(engines[[name]][1L], envir = asNamespace("arwad"))
    unit <- arwad:::aw_ready_unit(name)
    expect_s3_class(unit$sym, "NativeSymbolInfo")
    # The first line has the version of arwad.
    code <- arwad:::aw_codegen(arwad:::aw_check(f), f, arwad:::aw_parse_key(engines[[name]][2L]), name)
    # Without long doubles (Apple silicon) R reads constants such as 1e300 with another last
    # digit, and the text differs. The files are the same everywhere: the others check them.
    if (capabilities("long.double")) {
      expect_identical(unit$hash, arwad:::aw_hash(sub("^[^\n]*\n", "", gsub("@H@", sub("^aw_", "", name), code$goose, fixed = TRUE))), label = paste(name, "is up to date"))
    }
    expect_identical(unit[c("signature", "bails")], code[c("signature", "bails")])
  }
  g <- aw_compile(arwad:::aw_boot_ols_kernel, name = "aw_boot_ols")
  X <- cbind(1, c(1, 3, 2, 5, 4, 7))
  y <- c(2, 1, 4, 3, 6, 5)
  expect_same_stream(arwad:::aw_boot_ols_kernel, g, list(X, y, 5L), "aw_boot_ols_kernel", 3L)
  expect_output(info <- aw_explain(g), "came with the package")
  expect_true(info$native)
  expect_output(aw_source(g), "fn")
  # Other types of arguments, and functions of the user, are built or run in GNU R as always.
  expect_null(arwad:::aw_ready_unit("aw_boot_ols", "dbl[,],int[],int"))
  expect_null(arwad:::aw_ready_unit("my_function", "dbl[]"))
  old <- options(arwad.ready = FALSE)
  on.exit(options(old))
  expect_null(arwad:::aw_ready_unit("aw_boot_ols"))
})

test_that("without Goose, an engine runs as native code only if it came with the package", {
  old <- options(arwad.goose = file.path(tempdir(), "no-such-goose"))
  on.exit({ options(old); aw_toolchain(refresh = TRUE) })
  expect_false(aw_toolchain(refresh = TRUE)$ok)
  expect_identical(arwad:::aw_can_run("aw_pls"), !is.null(ready()))
  expect_false(arwad:::aw_can_run("my_function"))
})
