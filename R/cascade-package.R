#' @keywords internal
#' @concept EDAM:topic_3172 Metabolomics
#' @concept EDAM:topic_0154 Small molecules
#' @concept EDAM:topic_3370 Analytical chemistry
#' @concept EDAM:topic_2258 Cheminformatics
#' @concept EDAM:topic_0780 Plant biology
#' @concept EDAM:operation_3803 Natural product identification
#' @concept EDAM:operation_3214 Spectral analysis
#' @concept EDAM:operation_3203 Chromatogram visualisation
#' @concept EDAM:operation_2942 Treemap visualisation
#' @concept EDAM:operation_3215 Peak detection
#' @concept EDAM:operation_3628 Chromatographic alignment
#' @concept EDAM:operation_3799 Quantification
"_PACKAGE"

## usethis namespace: start
#' @importFrom data.table := .N
## usethis namespace: end
NULL

.datatable.aware <- TRUE

.cascade_env <- new.env(parent = emptyenv())

.onAttach <- function(libname, pkgname) {
  packageStartupMessage("Welcome to ", pkgname)
  if (is.character(libname) && length(libname) == 1L && nzchar(libname)) {
    pkg_dir <- file.path(libname, pkgname)
    has_cit <- file.exists(file.path(pkg_dir, "CITATION")) ||
      file.exists(file.path(pkg_dir, "inst", "CITATION"))
    if (file.exists(file.path(pkg_dir, "DESCRIPTION")) && has_cit) {
      cit <- utils::citation(package = pkgname, lib.loc = libname)
      packageStartupMessage(format(cit))
    }
  }
}
