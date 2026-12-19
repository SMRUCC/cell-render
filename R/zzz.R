require(GCModeller);
require(WorkflowRender);

#' Package Initialization Hook
#'
#' Executed automatically when the CellRender package is loaded via
#' \code{library(CellRender)}. It ensures that the core dependency packages
#' \pkg{GCModeller} and \pkg{WorkflowRender} are available in the current
#' R session, as they provide the foundational workflow engine and rendering
#' infrastructure required by all virtual cell modelling pipelines.
#'
#' @return This function returns \code{invisible(NULL)}. It is called
#'   exclusively for its side effect of loading dependency packages.
#'
#' @keywords internal
const .onLoad = function() {
    
}