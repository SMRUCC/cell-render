imports "bioseq.blast" from "seqtoolkit";

#' Run DIAMOND BLASTP Search via the GCModeller Managed Method
#'
#' Runs a DIAMOND BLASTP search using the managed \pkg{seqtoolkit} binding in
#' fast mode. The function creates a DIAMOND search context and aligns the query
#' sequences against the subject sequences.
#'
#' @param q Query sequences or an object coercible to FASTA sequences supported
#'   by \code{seqtoolkit::diamond_search}.
#' @param s Subject sequences or a database object used as the DIAMOND search
#'   subject.
#'
#' @return The DIAMOND search result returned by \code{diamond_search}.
#'
#' @seealso \code{\link{make_diamond_hits}} for the workflow step that performs
#'   batch DIAMOND searches.
#'
#' @export
const clr_diamond = function(q, s) {
    diamond("Fast") |> diamond_search(q,s);
}