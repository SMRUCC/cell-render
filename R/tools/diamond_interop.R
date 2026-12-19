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
        system2(diamond, c("blastp",
            "--db", db, 
            "--query", proteins, 
            "--out", output, 
            "--threads", n_threads,
            "--outfmt","6", 
            "qseqid","stitle","pident","length","mismatch","gapopen","qstart","qend","sstart","send","evalue","bitscore"
        ), shell=TRUE)
        ;

        message(`make alignment of ${proteins} with database ${db} job done,`);
        message(`  => ${output}`);

        invisible(NULL);
    }

    return(diamond_blastp );
}