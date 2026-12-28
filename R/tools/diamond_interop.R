#' Build the Cache Signature for DIAMOND Search Results
#'
#' Computes a signature string from the DIAMOND search parameters and the
#' reference database/query file sizes. The signature is stored beside the
#' DIAMOND m8 outputs and is used to invalidate stale cached alignments when
#' the search settings or input files change.
#'
#' @param localdb Character. Directory of the reference FASTA databases.
#' @param proteins Character. Path to the query protein FASTA file.
#'
#' @return A single character string identifying the current search settings.
#'
#' @seealso \code{\link{diamond_interop}}, \code{\link{diamond_batch}}
#'
#' @keywords internal
const diamond_cache_signature = function(localdb, proteins) {
    let reference_files = c(
        file.path(localdb, "ec_numbers.fasta"),
        file.path(localdb, "subcellular.fasta"),
        file.path(localdb, "TF.fasta"),
        file.path(localdb, "KO.fasta"),
        file.path(localdb, "VFDB_setB_pro.fas"),
        file.path(@datadir, "QS/nr.faa"),
        proteins
    );
    let info = c("v3-block-size-0.1-qc");

    for(let file in reference_files) {
        if (file.exists(file)) {
            info = c(info, sprintf("%s:%d", basename(file), as.integer(file.size(file))));
        } else {
            info = c(info, sprintf("%s:missing", basename(file)));
        }
    }

    paste(info, collapse = "|");
}

#' Quality Filter Cutoffs for DIAMOND BLASTP Searches
#'
#' Returns the minimum sequence identity, query coverage and maximum E-value
#' used to filter DIAMOND BLASTP hits for each annotation reference database.
#'
#' @param db Character. Name of the reference database.
#'
#' @return A list with \code{min_id}, \code{min_qcov} and \code{max_evalue}.
#'
#' @keywords internal
const diamond_blastp_options = function(db) {
    if (db == "qs") {
        return(list(min_id = "70", min_qcov = "70", max_evalue = "1e-10"));
    }
    if (db == "ec_number") {
        return(list(min_id = "70", min_qcov = "70", max_evalue = "1e-10"));
    }
    if (db == "transcript_factor") {
        return(list(min_id = "30", min_qcov = "50", max_evalue = "1e-5"));
    }
    if (db == "ko") {
        return(list(min_id = "30", min_qcov = "50", max_evalue = "1e-5"));
    }

    return(list(min_id = "40", min_qcov = "50", max_evalue = "1e-5"));
}

#' Create a Configured DIAMOND BLASTP Helper
#'
#' Reads the \code{n_threads} and \code{diamond} settings from the active
#' workflow configuration and returns a helper closure that runs DIAMOND BLASTP
#' against a named reference database and writes m8 output.
#'
#' @return A function \code{diamond_blastp(db, proteins, output)} that executes
#'   the DIAMOND search and returns \code{invisible(NULL)}.
#'
#' @seealso \code{\link{make_diamond_hits}}, \code{\link{diamond_batch}},
#'   \code{\link{sequential_batch}}
#'
#' @export
const diamond_interop = function() {
    let n_threads = get_config("n_threads");
    let diamond   = get_config("diamond");  # diamond path
    # a helper wrapper function of the diamond blastp search 
    # commandline calls
    #' Run a DIAMOND BLASTP Search Against a Named Reference Database
    #'
    #' @param db Character. Name of the reference DIAMOND database (for example
    #'   \code{"ec_number"}).
    #' @param proteins Character. Path to the query protein FASTA file.
    #' @param output Character. Path to the output m8 alignment file.
    #'
    #' @return \code{invisible(NULL)}. Called for its side effect of writing the
    #'   m8 alignment file and printing progress messages.
    let diamond_blastp = function(db, proteins, output) {
        let cutoff = diamond_blastp_options(db);
        let status = system2(diamond, c("blastp",
            "--db", db,
            "--query", proteins,
            "--out", output,
            "--threads", n_threads,
            "--block-size", "0.1",
            "--id", cutoff$min_id,
            "--query-cover", cutoff$min_qcov,
            "--evalue", cutoff$max_evalue,
            "--outfmt","6",
            "qseqid","stitle","pident","length","mismatch","gapopen","qstart","qend","sstart","send","evalue","bitscore"
        ), shell=TRUE);
        ;

        if (status != 0) {
            stop(sprintf("DIAMOND blastp failed for database '%s' with exit code: %s", db, status));
        }

        message(`make alignment of ${proteins} with database ${db} job done,`);
        message(`  => ${output}`);

        invisible(NULL);
    }

    return(diamond_blastp );
}
