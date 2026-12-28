#' Run Batch DIAMOND BLASTP Searches for All Models
#'
#' Iterates over every model directory in the batch workflow, runs Pfam domain
#' analysis and DIAMOND BLASTP searches against the EC number, subcellular
#' localization, transcription factor, KO, and virulence factor reference
#' databases, and writes the resulting m8 files into per-model directories
#' under \code{temp_dir}.
#'
#' @param diamond_blastp A function returned by \code{\link{diamond_interop}}
#'   that runs a DIAMOND BLASTP search for a named database.
#' @param diamond Character. Path to the DIAMOND executable.
#' @param temp_dir Character. Root working directory where per-model DIAMOND
#'   result directories are created.
#'
#' @return \code{invisible(NULL)}. Called for its side effects of writing the
#'   \code{.m8} alignment result files and optionally cached \code{Pfam.csv}.
#'
#' @details
#' When \code{enable_blastp_cache} is \code{TRUE}, existing result files are
#' reused only when the cached search signature matches the current reference
#' databases, query sequences and quality filter settings.
#'
#' @seealso \code{\link{make_diamond_hits}}, \code{\link{pfam_diamond}},
#'   \code{\link{diamond_interop}}
#'
#' @export
const diamond_batch = function(diamond_blastp, diamond, temp_dir) {
    let source_dir          = WorkflowRender::workspace("make_genbank_proj");
    let enable_blastp_cache = as.logical(get_config("enable_blastp_cache"));
    let localdb             = get_config("localdb");

    const check_size = 4[KB];

    for(let model_dir in list_batch_models()) {
        let model_id = basename(model_dir);
        let proteins = file.path(source_dir, model_id, "proteins.fasta");
        let protein_pfam = file.path(dirname(proteins), "Pfam.csv");

        model_dir <- file.path(temp_dir, model_id);

        # create workspace dir for save diamond blastp result
        dir.create(model_dir, showWarnings=FALSE);

        message(`make search for: ${proteins}`);
        message(`diamond blastp export to: ${model_dir}`);

        let ec_out = file.path(model_dir, "ec_number.m8");
        let cc_out = file.path(model_dir, "subcellular.m8");
        let tf_out = file.path(model_dir, "transcript_factor.m8");
        let ko_out = file.path(model_dir, "ko.m8");
        let vf_out = file.path(model_dir, "vf.m8");
        let qs_out = file.path(model_dir, "qs.m8");

        # check whether the cached diamond search result can be reused
        let stamp_file = file.path(model_dir, "diamond.cache");
        let expected_stamp = diamond_cache_signature(localdb, proteins);
        let cache_ok = enable_blastp_cache && file.exists(stamp_file);
        if (cache_ok) {
            let cached_stamp = paste(readLines(stamp_file), collapse = "|");
            cache_ok <- cached_stamp == expected_stamp;
        }

        if ((file.size(protein_pfam) < check_size) || !enable_blastp_cache) {
            # no cache data
            # run process
            pfam_diamond(
                proteins, 
                workdir = dirname(proteins), 
                diamond = diamond
            );
            
        }        
        
        # then run diamond blastp search against the reference database
        if ((file.size(ec_out) < check_size) || !cache_ok) {                
            diamond_blastp("ec_number", proteins, output = ec_out);
        }
        if ((file.size(cc_out) < check_size) || !cache_ok) {
            diamond_blastp("subcellular", proteins, output = cc_out);
        }
        if ((file.size(tf_out) < check_size) || !cache_ok) {
            diamond_blastp("transcript_factor",proteins, output = tf_out);
        }
        if ((file.size(ko_out) < check_size) || !cache_ok) {
            diamond_blastp("ko",proteins, output = ko_out);
        }
        if ((file.size(vf_out) < check_size) || !cache_ok) {
            diamond_blastp("vf", proteins, output = vf_out);
        }
        if ((file.size(qs_out) < check_size) || !cache_ok) {
            diamond_blastp("qs", proteins, output = qs_out);
        }
        if (!cache_ok) {
            writeLines(expected_stamp, con = stamp_file);
        }

        message(`[${model_id}] diamond blastp search job done!`);
    }
}
