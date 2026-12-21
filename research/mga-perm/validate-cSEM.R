# One-off validation of aw_test_mga_perm() against cSEM::testMGD(.approach_mgd =
# "Chin") (docs/adr/0009-micom-and-mga.md, decisions 5 and 6), on the PLS-SEM
# Primer's corporate-reputation model (complete cases, sorted by group; LIKE as
# a Mode B composite). Two checks:
#   1. Replay: cSEM's own 1,000 label permutations (the values its calls of
#      base sample() return, captured with trace(); values only) are given to
#      Arwad's compiled path. Every permutation difference must agree within
#      1e-10, and the p-values must be equal.
#   2. Each package with its own 2,000 permutations: p-values within four
#      standard errors of the difference of two Monte Carlo estimates, plus
#      1/R; and the run times.
# Run from the repository root: Rscript research/mga-perm/validate-cSEM.R
# (uses cSEM 0.7.1 from D:/_caches/R-lib/cSEM-0.7.1 when present). It writes
# research/mga-perm/validate-cSEM.log.
lib071 <- "D:/_caches/R-lib/cSEM-0.7.1"
suppressPackageStartupMessages({
  if (dir.exists(lib071)) library(cSEM, lib.loc = lib071) else library(cSEM)
  library(seminr)
  library(arwad)
})
sink(file.path("research", "mga-perm", "validate-cSEM.log"), split = TRUE)
cat("aw_test_mga_perm() against cSEM::testMGD(.approach_mgd = \"Chin\"), run", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
cat("R ", R.version$major, ".", R.version$minor, "; arwad ", as.character(packageVersion("arwad")), "; seminr ",
    as.character(packageVersion("seminr")), "; cSEM ", as.character(packageVersion("cSEM")), "\n", sep = "")
items <- c(paste0("comp_", 1:3), paste0("like_", 1:3), "cusa", paste0("cusl_", 1:3))
d <- as.data.frame(corp_rep_data)
d <- d[!apply(d[, items] == -99, 1L, any), c(items, "servicetype")]
d <- d[order(d$servicetype), ]
rownames(d) <- NULL
cond <- d$servicetype == 1
cat(sprintf("Cases: %d (group 1: %d, group 2: %d)\n\n", nrow(d), sum(cond), sum(!cond)))
mm <- constructs(composite("COMP", multi_items("comp_", 1:3)), composite("LIKE", multi_items("like_", 1:3), weights = mode_B),
                 composite("CUSA", single_item("cusa")), composite("CUSL", multi_items("cusl_", 1:3)))
sm <- relationships(paths(from = c("COMP", "LIKE"), to = c("CUSA", "CUSL")), paths(from = "CUSA", to = "CUSL"))
m <- suppressMessages(estimate_pls(d, mm, sm, maxIt = 5000, stopCriterion = 13))
model <- "
  CUSA ~ COMP + LIKE
  CUSL ~ COMP + LIKE + CUSA
  COMP <~ comp_1 + comp_2 + comp_3
  LIKE <~ like_1 + like_2 + like_3
  CUSA <~ cusa
  CUSL <~ cusl_1 + cusl_2 + cusl_3
"
fit <- csem(.data = d, .model = model, .id = "servicetype", .tolerance = 1e-13, .iter_max = 5000,
            .PLS_modes = list(COMP = "modeA", LIKE = "modeB", CUSA = "modeA", CUSL = "modeA"))
compare <- "CUSA ~ COMP + LIKE\nCUSL ~ COMP + LIKE + CUSA"
src <- unname(m$smMatrix[, "source"])
tgt <- unname(m$smMatrix[, "target"])
pname <- paste(tgt, "~", src)
ok <- TRUE

# 1. Replay of cSEM's own permutations.
R1 <- 1000L
.cap <- new.env()
.cap$v <- list()
suppressMessages(trace("sample", exit = quote(.cap$v[[length(.cap$v) + 1L]] <- returnValue()), print = FALSE))
set.seed(1)
b <- testMGD(fit, .approach_mgd = "Chin", .parameters_to_compare = compare, .R_permutation = R1,
             .handle_inadmissibles = "drop", .seed = 2026, .verbose = FALSE)
suppressMessages(untrace("sample"))
conds <- vapply(.cap$v, function(v) v == 1, logical(nrow(d)))
data <- arwad:::aw_mgaperm_data(m, items, cond)
spec <- arwad:::aw_mgaperm_spec(arwad:::aw_pls_spec(m), data)
p <- length(spec$items)
J <- length(spec$cons)
cols <- p + p * J + (match(tgt, spec$cons) - 1L) * J + match(src, spec$cons)
w <- arwad:::aw_mgaperm_native(spec, m, data, src, tgt, cols, conds)
Pc <- t(b$Information$Information_permutation$Permutation_values$Chin[["1_2"]])[, pname, drop = FALSE]
dobs <- b$Chin$Test_statistic[["1_2"]][pname]
p_ours <- (colSums(sweep(abs(w$D), 2, abs(dobs), ">=")) + 1) / (R1 + 1)
p_csem <- b$Chin$P_value$none[["1_2"]][pname]
cat(sprintf("1. Replay of cSEM's %d label permutations (%d captured): all estimated natively: %s\n", R1, ncol(conds),
            all(w$ok) && w$seminr == 0L))
cat(sprintf("   largest |difference| of the permutation values: %.2e; p-values equal: %s\n",
            max(abs(w$D - Pc)), isTRUE(all.equal(unname(p_ours), unname(p_csem), tolerance = 0))))
print(data.frame(path = pname, p_arwad = unname(p_ours), p_cSEM = unname(p_csem)), row.names = FALSE)
ok <- ok && ncol(conds) == R1 && max(abs(w$D - Pc)) < 1e-10 && identical(unname(p_ours), unname(p_csem))

# 2. Each package with its own permutations.
R2 <- 2000L
t0 <- proc.time()[["elapsed"]]
a <- aw_test_mga_perm(m, cond, nperm = R2, seed = 2026)
ta <- proc.time()[["elapsed"]] - t0
set.seed(1)
t0 <- proc.time()[["elapsed"]]
b2 <- testMGD(fit, .approach_mgd = "Chin", .parameters_to_compare = compare, .R_permutation = R2,
              .handle_inadmissibles = "drop", .seed = 2027, .verbose = FALSE)
tb <- proc.time()[["elapsed"]] - t0
pa <- stats::setNames(a$paths$p_value, pname)
pb <- b2$Chin$P_value$none[["1_2"]][pname]
pbar <- (pa + pb) / 2
bound <- 4 * sqrt(2 * pbar * (1 - pbar) / R2) + 1 / R2
cat(sprintf("\n2. Own permutations, %d each: aw_test_mga_perm() %.1f s (native %s), cSEM %.1f s\n", R2, ta, a$native, tb))
print(data.frame(path = pname, diff_arwad = a$paths$diff, diff_cSEM = unname(b2$Chin$Test_statistic[["1_2"]][pname]),
                 p_arwad = unname(pa), p_cSEM = unname(pb), bound = unname(bound), ok = unname(abs(pa - pb) <= bound)),
      row.names = FALSE)
ok <- ok && all(abs(pa - pb) <= bound) && max(abs(a$paths$diff - b2$Chin$Test_statistic[["1_2"]][pname])) < 1e-10
cat("\nRESULT:", if (ok) "PASS" else "FAIL", "\n")
sink()
