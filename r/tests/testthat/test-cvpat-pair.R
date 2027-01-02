test_that("PAIR-1 CVPAT case keys must establish a one-to-one ordered match", {
  check <- function(a, b = a) arwad:::aw_cvpat_check_ids(list(established = a, alternative = b))
  expect_identical(check(c("01", "1")), 2L)
  expect_identical(check(3:1, c(a = 3, b = 2, c = 1)), 3L)
  expect_identical(check(c(1, 2^53 - 1)), 2L)
  expect_error(arwad:::aw_cvpat_check_ids(list(1:2, 1:2)), "named")
  expect_error(arwad:::aw_cvpat_check_ids(list(established = 1:2, established = 1:2)), "named")
  for (x in list(NULL, integer(), TRUE, factor("a"), matrix(1), NA_character_,
                 "", " \t", 0, -1, 0.5, NaN, Inf, 2^53, c(1, 1))) {
    expect_error(check(x), "IDs")
  }
  expect_error(check(1:2, c(1, 1)), "unique")
  expect_error(check("1", 1), "same kind")
  expect_error(check(1:2, 1:3), "different sets")
  expect_error(check(c("a", "b"), c("a", "B")), "different sets")
  failure <- function(a, b) tryCatch(check(a, b), aw_cvpat_pair_error = identity)
  err <- failure(c("private", "b"), c("b", "private"))
  expect_identical(err$reason, "case_order")
  expect_null(conditionCall(err))
  expect_match(conditionMessage(err), "row order")
  expect_false(grepl("private", conditionMessage(err)))
  expect_identical(failure(1:2, 1:3)$reason, "case_set")
  expect_identical(failure(c(1, 1), c(1, 1))$reason, "duplicate_ids")
  expect_identical(failure(1, 0)$reason, "invalid_ids")
})

test_that("PAIR-1 ordered ID acceptance agrees with the small exhaustive reference", {
  pairs <- expand.grid(0:3, 0:3, 0:3, 0:3)
  ok <- apply(pairs, 1L, function(x) {
    ids <- list(established = x[1:2], alternative = x[3:4])
    tryCatch(arwad:::aw_cvpat_check_ids(ids) == 2L, aw_cvpat_pair_error = function(e) FALSE)
  })
  ref <- with(pairs, Var1 > 0 & Var2 > 0 & Var1 != Var2 & Var1 == Var3 & Var2 == Var4)
  expect_identical(unname(ok), ref)
  expect_equal(sum(ok), 6)
})

test_that("PAIR-2 CVPAT verifies per-target membership and observed values by name", {
  x <- data.frame(x = 1:3, y = 2:4, z = 4:6)
  m <- list(smMatrix = cbind(source = c("X", "X"), target = c("Y", "Z")),
            mmMatrix = cbind(construct = c("X", "Y", "Z"), measurement = names(x), type = "A"),
            rawdata = x, data = as.matrix(x))
  ids <- list(established = 1:3, alternative = 1:3)
  check <- function(other) arwad:::aw_cvpat_check_pair(m, other, ids)
  b <- m
  b$mmMatrix <- b$mmMatrix[3:1, ]
  b$smMatrix <- b$smMatrix[2:1, ]
  b$rawdata <- b$rawdata[3:1]
  b$rawdata$x <- b$data[, "x"] <- 10:12
  expect_identical(check(b), 3L)

  # Unit weights are a mode of their own.
  b <- m
  b$mmMatrix[2, "type"] <- "UNIT"
  expect_identical(arwad:::aw_cvpat_check_pair(b, b, ids), 3L)
  expect_error(check(b), "modes")

  reason <- function(other) tryCatch(check(other), aw_cvpat_pair_error = function(e) e$reason)
  b <- m
  b$mmMatrix[2:3, "construct"] <- c("Z", "Y")
  expect_error(check(b), "assignments")
  expect_identical(reason(b), "target_definition")
  b <- m
  b$mmMatrix[2, "type"] <- "B"
  expect_error(check(b), "modes")
  b <- m
  b$mmMatrix[3, "measurement"] <- "y"
  expect_error(check(b), "ambiguous")
  b <- m
  b$smMatrix[1, "target"] <- "Overall"
  expect_error(check(b), "ambiguous")
  b <- m
  b$mmMatrix <- cbind(b$mmMatrix, type = "B")
  expect_error(check(b), "definitions")
  b <- m
  b$smMatrix <- cbind(b$smMatrix, target = "X")
  expect_error(check(b), "definitions")
  b <- m
  b$mmMatrix[1, c("construct", "type")] <- c("Y", "B")
  expect_error(arwad:::aw_cvpat_check_pair(b, b, ids), "one measurement mode")
  b <- m
  b$rawdata$y <- c(TRUE, FALSE, TRUE)
  c_numeric <- b
  c_numeric$rawdata$y <- c(1, 0, 1)
  expect_error(arwad:::aw_cvpat_check_pair(c_numeric, b, ids), "numeric target columns")
  for (field in c("data", "rawdata")) {
    b <- m
    b[[field]] <- b[[field]][3:1, ]
    expect_error(check(b), "observations differ")
    expect_identical(reason(b), "target_values")
    b[[field]][1, "y"] <- Inf
    expect_error(check(b), "finite")
    b[[field]] <- m[[field]][-3, ]
    expect_error(check(b), "counts")
    expect_identical(reason(b), "row_count")
    b[[field]] <- m[[field]][, -3]
    expect_error(check(b), "columns")
    expect_identical(reason(b), "target_columns")
  }
})
