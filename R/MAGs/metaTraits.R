imports "metaTraits" from "annotationKit";

#' run workflow of metaTraits for make phenotype traits annotation
#' 
const metaTraits = function(diamond, localdb = "/opt/metaTraits") {
    let pfam = read_m8(diamond) |> proteinKit::analysis_domains();
    let traitar = metaTraits::load.trait_models(repo = localdb || `${@datadir}/phypat+PGL/`);
    let votes = metaTraits::make_predicts(traitar ,pfam, bit_score = 25, evalue = 0.01);
    let pheno_traits = metaTraits::phenotype_result(votes, models = traitar );

    return(pheno_traits);
}