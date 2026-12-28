#' Parse DIAMOND BLASTP Results into Project Session
#'
#' Reads standard DIAMOND BLASTP tabular output (m8 format) from a specified
#' working directory, groups the hits, and writes them as annotation terms into
#' a virtual cell modeling project session file. These terms are essential for
#' constructing distinct cellular networks in later steps.
#'
#' Specifically, it parses three files and maps them to the following networks:
#' \itemize{
#'   \item \code{ec_number.m8}: Extracts EC numbers for building the
#'     \strong{metabolic network}.
#'   \item \code{subcellular.m8}: Extracts subcellular localization terms for
#'     building the \strong{transmembrane network}.
#'   \item \code{transcript_factor.m8}: Extracts transcription factor hits for
#'     building the \strong{gene expression transcription regulation network}.
#' }
#'
#' @param proj_file Character. The file path to the GenBank annotation project
#'   file (\code{.gcproj}) into which the parsed terms will be written.
#' @param traits The phenotypic trait prediction result produced by
#'   \code{\link{metaTraits}}.
#' @param model_dir Character. The directory path containing the DIAMOND BLASTP
#'   output files (\code{ec_number.m8}, \code{subcellular.m8},
#'   \code{transcript_factor.m8}).
#'
#' @return \code{invisible(NULL)}. This function is called for its side effects:
#'   \itemize{
#'     \item Injects grouped annotation terms into the project session.
#'     \item Exports an enzyme annotation table as \code{enzymes.csv} in the
#'       same directory as \code{proj_file}.
#'     \item Saves the updated project file to disk.
#'   }
#'
#' @details
#' The function loads the project file, reads each m8 file, groups the hits
#' via \code{diamond_hitgroups}, and stores them using \code{set_blastp_result}.
#' After all three annotation types are processed, it generates an enzyme
#' summary table and persists the updated project.
#'
#' @seealso \code{\link{make_terms}} which calls this function,
#'   \code{\link{make_diamond_hits}} which produces the input m8 files.
#'
#' @examples
#' \dontrun{
#' # Parse BLASTP results for a single model
#' make_blastp_term(
#'   proj_file = "release/GCF_000123/builder.gcproj",
#'   model_dir = "workspace/make_diamond_hits/GCF_000123"
#' )
#' }
#'
#' @keywords internal
#' @export
const make_blastp_term = function(proj_file, model_dir) {
    # read the diamond blastp result files from the model worker dir
    let ec_number   = read_m8(file.path(model_dir, "ec_number.m8"));
    let subcellular = read_m8(file.path(model_dir, "subcellular.m8"));
    let tf_list     = read_m8(file.path(model_dir, "transcript_factor.m8"));
    let ko_list     = read_m8(file.path(model_dir, "ko.m8"));
    let vf_list     = read_m8(file.path(model_dir, "vf.m8"));
    let qs_list     = read_m8(file.path(model_dir, "qs.m8"));
    let proj        = project::load(proj_file);
    let vfdb        = load.csv(file.path(@datadir, "VFs.csv"), type = "vfdb");
    # load .NET clr array of the QSReference/QSMetadata
    # from the corresponding package data csv files 
    let qs_refer    = load.csv(file.path(@datadir, "QS/QS_signal_molecule_reference.csv"), type = "qs_reference");
    let qs_metadata = load.csv(file.path(@datadir, "QS/metadata.csv"), type = "qs_metadata");
    let domain      = get_config("domain");

    if (is.null(domain)) {
        domain = "bacteria";
    }

    #' Write a BLASTP Hit Stream into the Project Annotation Session
    #'
    #' @param blastp_result A data frame or stream of parsed DIAMOND BLASTP hits.
    #' @param key Character. The annotation group key passed to
    #'   \code{set_blastp_result}.
    #'
    #' @return \code{invisible(NULL)}. Called for its side effect of updating the
    #'   project annotation session.
    let write_proj_session = function(blastp_result, key, vfdb = NULL, qs_metadata = NULL, qs_reference = NULL, domain = NULL) {
        # write the blastp annotation terms result
        # into the current project session
        let terms = blastp_result |> diamond_hitgroups();

        if (key == "qs") {
            set_blastp_result(terms, proj, key, qs_metadata = qs_metadata, qs_reference = qs_reference);
            return(invisible(NULL));
        }
        if (key == "subcellular_location") {
            set_blastp_result(terms, proj, key, domain = domain);
            return(invisible(NULL));
        }

        set_blastp_result(terms, proj, key, vfdb = vfdb);
    }    

    # ec number terms for build the metabolic network
    write_proj_session(ec_number, "ec_number");
    # subcellular location terms for build the transmembrane network
    write_proj_session(subcellular, "subcellular_location", domain = domain);
    # tf list term hits for build the gene expression transcription regulation network
    write_proj_session(tf_list, "transcript_factor");
    write_proj_session(ko_list, "ko");
    write_proj_session(vf_list, "vf");
    # quorum sensing annotation terms
    write_proj_session(qs_list, "qs", qs_metadata = qs_metadata, qs_reference = qs_refer);

    let enzymes = enzyme_table(proj);
    let qs_list_out = qs_table(proj);
    let enzyme_file = file.path(dirname(proj_file), "enzymes.csv");
    let vf_file = file.path(dirname(proj_file), "VFDB.csv");
    let qs_file = file.path(dirname(proj_file), "QS.csv");

    vf_list = vf_table(proj);

    # export enzyme annotation table file
    write.csv(enzymes, file = enzyme_file, silent = TRUE);
    write.csv(vf_list, file = vf_file, silent = TRUE);
    write.csv(qs_list_out, file = qs_file, silent = TRUE);

    # save project file
    project::save(proj, file = proj_file);
}