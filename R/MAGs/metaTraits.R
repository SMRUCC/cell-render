imports "metaTraits" from "annotationKit";

#' Predict Phenotypic Traits from Pfam Domain Hits
#'
#' Reads DIAMOND BLASTP results, extracts Pfam protein domains, loads trait
#' models from a Traitar repository, and predicts phenotypic trait scores.
#'
#' @param diamond Character. Path to the DIAMOND BLASTP m8 result file.
#' @param traitar Character or loaded trait model object. Path to the Traitar
#'   model repository, or an already loaded model collection. Defaults to
#'   \code{"/opt/metaTraits"}.
#'
#' @return A phenotype traits prediction result returned by
#'   \code{metaTraits::phenotype_result}.
#'
#' @seealso \code{\link{make_blastp_term}}
#'
#' @export
const metaTraits = function(diamond, traitar = "/opt/metaTraits") {
    let pfam = read_m8(diamond) |> proteinKit::analysis_domains();

    print("make metaTrait phenotype traits prediction.");

    if (is.character(traitar)) {
        print("load metaTrait model from model repository");
        traitar <- metaTraits::load.trait_models(repo = traitar);
    }
    
    let votes = metaTraits::make_predicts(traitar ,pfam, 
        bit_score = 25, 
        evalue = 0.01);
    let pheno_traits = metaTraits::phenotype_result(
        votes, models = traitar );

    return(pheno_traits);
}