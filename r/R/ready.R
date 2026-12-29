# Engines that come with the package (ADR-0024).
#
# Goose and a C compiler are needed to make native code, not to run it. The packages for
# users therefore bring the native code of arwad's own engines with them: scripts/engines.R
# writes it into a copy of this package, as C files in src/ and as the table `aw_ready` in
# R/sysdata.rda with what the dispatcher needs to know about each engine. The package in the
# repository has neither; there an engine is built at its first call, like any function that
# a user compiles.

# The engines: their functions and the types of their arguments (see aw_signature()).
aw_engines <- list(
  aw_arima = c("aw_arima_kernel", "dbl[],dbl[,],int[],int[],int[],int,int[],dbl[,],dbl[,],int,int,dbl"),
  aw_boot_ols = c("aw_boot_ols_kernel", "dbl[,],dbl[],int"),
  aw_cta = c("aw_cta_boot", "dbl[,],int,int[],int[],int[],int[,],int[],int[]"),
  aw_cvpat_boot = c("aw_cvpat_boot_kernel", "dbl[],int"),
  aw_dea = c("aw_dea_kernel", "dbl[,],dbl[,],dbl[,],dbl[,],dbl[,],int,int,int"),
  aw_exists = c("aw_exists_kernel", "dbl[,],dbl[]"),
  aw_fimix = c("aw_fimix_step", "dbl[,],dbl[],dbl[,],dbl[,],int[],int[],dbl"),
  aw_garch = c("aw_garch_kernel", "dbl[],dbl[,],dbl[,],int[],int[],int[],dbl[,],dbl[,],dbl[,],int,int,dbl,dbl[],int"),
  aw_glm = c("aw_glm_kernel", "dbl[,],dbl[],dbl[],int,int,dbl,int"),
  aw_glm_least = c("aw_glm_least_kernel", "dbl[,],dbl[,],dbl[],dbl[],int"),
  aw_meta2 = c("aw_meta_kernel2", "dbl[,],dbl[],dbl[,],int[],int[],dbl,int[],int,dbl[,],int,dbl"),
  aw_mga_count = c("aw_mga_count_kernel", "dbl[],dbl[],dbl,dbl"),
  aw_panel_re = c("aw_panel_re_kernel", "dbl[,],dbl[,],dbl[,],dbl[,],dbl[],int,int,int,int"),
  aw_panel_sum = c("aw_panel_sum_kernel", "dbl[,],int,dbl[,],int,int[],int,int[],int[],int,int"),
  aw_pls = c("aw_pls_kernel", "dbl[,],int[],int[],int[],int[],int[,],int,dbl,int[,],int[],int[],int[],int[],int[],int[],dbl[,],int"),
  aw_pls_rep_mean = c("aw_pls_rep_mean_kernel", "dbl[,]")
)

# The native code that came with the package for an engine and these types of arguments:
# its signature, the reasons for which it hands a call back to GNU R, and the routine.
# options(arwad.ready = FALSE) builds the engines anew instead.
aw_ready_unit <- function(name, key = aw_engines[[name]][2L]) {
  if (isFALSE(getOption("arwad.ready"))) return(NULL)
  here <- topenv()
  unit <- get0("aw_ready", envir = here, inherits = FALSE)[[name]]
  if (is.null(unit) || !identical(unit$key, key)) return(NULL)
  unit$sym <- get0(sub("^aw_", "aw_call_", name), envir = here, inherits = FALSE)
  if (!is.null(unit$sym)) unit
}

# Can this engine run as native code, because it came with the package or can be built?
aw_can_run <- function(name) !is.null(aw_ready_unit(name)) || aw_toolchain()$ok
