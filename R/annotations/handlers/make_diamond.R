#' @title Build DIAMOND Reference Databases
#'
#' @description
#' Generates DIAMOND binary databases (\code{.dmnd}) from source FASTA files.
#' This utility function constructs the reference databases required for the
#' annotation workflow: EC numbers, subcellular locations, transcription
#' factors, KO, virulence factors and quorum sensing proteins.
#'
#' @param local_db A character string specifying the directory path where
#'   the source FASTA files are located.
#' @param diamond A character string specifying the path to the DIAMOND
#'   executable. Defaults to \code{Sys.which("diamond")} if not provided.
#'
#' @return Invisible \code{NULL}. This function is called for its side effect
#'   of creating database files (e.g., \code{ec_number.dmnd}) in the current
#'   working directory.
#'
#' @details
#' This function expects the following source files to exist in \code{local_db}:
#' \itemize{
#'   \item \code{ec_numbers.fasta}
#'   \item \code{subcellular.fasta}
#'   \item \code{TF.fasta}
#'   \item \code{KO.fasta}
#'   \item \code{VFDB_setB_pro.fas}
#' }
#' It utilizes \code{system2} to invoke the \code{diamond makedb} command and
#' checks the command exit status so that a failed database build is not
#' silently reused.
#'
#' @seealso \code{\link{make_diamond_hits}} which calls this function
#'   to ensure databases exist before running BLASTP searches.
#'
#' @examples
#' \dontrun{
#' # Build databases from a local data directory
#' make_diamond(local_db = "/path/to/reference/fasta/files")
#' }
#'
#' @importFrom base unlist
#' @keywords internal
#' @export
const make_diamond = function(local_db, diamond = Sys.which("diamond")) {
    let enzyme_db   = file.path(local_db,"ec_numbers.fasta");
    let cc_location = file.path(local_db, "subcellular.fasta");
    let tf_db       = file.path(local_db, "TF.fasta");
    let ko_db       = file.path(local_db, "KO.fasta");
    let vf_db       = file.path(local_db, "VFDB_setB_pro.fas");
    let qs_db       = file.path(@datadir, "QS/nr.faa");

    diamond <- unlist(diamond);

    if ((Sys.info()[['sysname']]) != "Win32NT") {
        # run production on linux
        let build_db = function(in_fasta, db) {
            message(`make diamond database: ${db}`);
            let status = system2(diamond, c("makedb","--in",in_fasta, "--db", db), shell=TRUE);

            if (status != 0) {
                stop(sprintf("DIAMOND makedb failed for database '%s' with exit code: %s", db, status));
            }
        }

        build_db(enzyme_db, "ec_number");
        build_db(cc_location, "subcellular");
        build_db(tf_db, "transcript_factor");
        build_db(ko_db, "ko");
        build_db(vf_db, "vf");
        build_db(qs_db, "qs");
    } else {
        # run debug on windows
        message("[windows_debug] Skip of make diamond database...");
    }
}
