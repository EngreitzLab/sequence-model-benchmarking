# Load the function definitions from the vendored CRISPR_comparison metric
# files without running their top-level code or plotting imports.
#
# Usage from another R script:
#   source(file.path(<workflow/scripts>, "common", "load_crispr_comparison.R"))
#   load_crispr_comparison(file.path(<workflow/scripts>, "common"))
#
# The vendored files are byte-identical to CRISPR_comparison commit
# e77135d3729f0255ebf778efeb7f1738a4ef319f (see vendor/crispr_comparison/SOURCE.md).
load_crispr_comparison <- function(common_dir, envir = .GlobalEnv) {
  vendor <- file.path(common_dir, "vendor", "crispr_comparison")
  for (file in c("crisprComparisonPlotFunctions.R", "crisprComparisonBootstrapFunctions.R")) {
    for (expression in parse(file.path(vendor, file))) {
      if (is.call(expression) && identical(expression[[1]], as.name("<-")) &&
          is.call(expression[[3]]) && identical(expression[[3]][[1]], as.name("function"))) {
        eval(expression, envir = envir)
      }
    }
  }
  invisible(TRUE)
}
