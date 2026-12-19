#' Run the Virtual Cell Graph Modeling Workflow
#' 
#' Executes the end-to-end workflow for constructing a virtual cell graph model
#' from an NCBI GenBank assembly source file. This function initializes the 
#' environment, configures parameters, runs the annotation workflow, and 
#' generates the corresponding project files and reports.
#' 
#' @details 
#' This function acts as a high-level wrapper around the \code{WorkflowRender} 
#' and \code{CellRender} engines. It sets up a temporary workspace (if not 
#' provided), resolves dependencies (like the DIAMOND executable), and triggers 
#' the specific annotation modules requested by the user.
#'
#' The complete workflow pipeline includes:
#' \enumerate{
#'   \item \strong{make_genbank_proj}: Extract protein sequences, TSS upstream
#'     regions, genomic context, and taxonomy from GenBank source file(s).
#'   \item \strong{tfbs_motif_scanning}: Scan for transcription factor binding
#'     site motifs in upstream regions (conditional on TRN_network module).
#'   \item \strong{make_diamond_hits}: Run DIAMOND BLASTP against EC number,
#'     subcellular location, and transcription factor reference databases.
#'   \item \strong{make_terms}: Parse BLASTP results and assign annotation terms
#'     for metabolic, transmembrane, and transcription regulation networks.
#'   \item \strong{make_TRN}: Build the transcription regulation network from
#'     TFBS scan results and TF annotations (conditional on TRN_network module).
#'   \item \strong{build_project}: Compile all networks into a virtual cell
#'     model and export as GCMarkup XML.
#' }
#'
#' @param src \code{character}. The file path to the NCBI GenBank assembly 
#'   source file. In batch mode, this can be a directory containing multiple
#'   GenBank files.
#' @param outputdir \code{character}. The directory path for storing 
#'   result files. Defaults to a temporary directory created by
#'   \code{tempdir()} if not specified.
#' @param name \code{character}. The name to assign to the virtual cell model.
#'   Only used in single-project mode. Defaults to \code{"virtual_cell"}.
#' @param batch_process \code{logical}. If \code{TRUE}, treats \code{src} as
#'   a directory and processes all GenBank files within it. If \code{FALSE},
#'   processes a single GenBank file. Defaults to \code{FALSE}.
#' @param debug \code{character vector}. Optional vector of workflow step names
#'   to enable for debugging. When provided, only the specified steps will be
#'   executed via \code{WorkflowRender::definePipeline()}. Defaults to an
#'   empty vector (all steps run).
#' @param enable_blastp_cache \code{logical}. If \code{TRUE}, enables caching
#'   of BLASTP search results to avoid redundant computations on re-runs.
#'   Defaults to \code{FALSE}.
#' @param gems_library_mode \code{logical}. If \code{TRUE}, runs in GEMs
#'   library mode, which adjusts the model compilation for genome-scale
#'   metabolic model library generation. Defaults to \code{FALSE}.
#' @param enzyme_fuzzy \code{logical}. If \code{TRUE}, enables fuzzy matching
#'   for enzyme annotation, allowing more permissive EC number assignments.
#'   Defaults to \code{FALSE}.
#'
#' @return \code{invisible(NULL)}. This function is called for its side effects
#'   of creating project files, annotation data, and compiled virtual cell
#'   model XML files in the output directory.
#'
#' @seealso \code{\link{annotation_workflow}} for the workflow registration
#'   function, \code{\link{make_genbank_proj}}, \code{\link{make_diamond_hits}},
#'   \code{\link{make_terms}}, \code{\link{make_TRN}}, \code{\link{build_project}}
#'   for individual workflow steps.
#'
#' @examples
#' \dontrun{
#' # Single GenBank file mode
#' run(src = "data/GCF_000005845.2_ASM584v2_genomic.gbff",
#'     name = "E_coli_K12",
#'     outputdir = "results/E_coli")
#'
#' # Batch mode for multiple GenBank files
#' run(src = "data/genbank_assemblies/",
#'     batch_mode = "batch",
#'     outputdir = "results/batch")
#' }
#'
#' @export
const modelling_cellgraph = function(src, outputdir = NULL, 
                                     name = NULL,
                                     up_len = 150, 
                                     localdb = "/opt/data", 
                                     diamond = Sys.which("diamond"), 
                                     domain = c("bacteria", "plant", "animal", "fungi"),
                                     builds = c("TRN_network","Metabolic_network"),
                                     enable_blastp_cache = FALSE,
                                     enzyme_fuzzy = FALSE,
                                     gems_library_mode = TRUE,
                                     batch_mode = c("batch","sequential"),
                                     n_threads = 32, 
                                     pfam2go = NULL,
                                     kcat_light_model = "/opt/kcat_light_model",
                                     catapro_models = NULL,
                                     prot_t5 = NULL,
                                     molt5 = NULL,
                                     debug = c()) {

    let batch_process as boolean = dir.exists(src); 
    let workdir_root = outputdir || dirname(src);
    let args = list(
        src        = normalizePath(src),
        localdb    = resolve_seq_data(localdb),
        up_len     = up_len,
        diamond    = unlist(diamond),
        n_threads  = n_threads,
        domain     = .Internal::first(domain),
        builds     = builds,
        release    = file.path(workdir_root, "release"),
        gem_libout = file.path(workdir_root, "GEMs"),
        proj_file  = file.path(workdir_root, "release", "builder.gcproj"),
        model_file = file.path(workdir_root, "release", "model.xml"),
        vcell_name = name,
        # the input source filesystem handle is a directory
        # that contains multiple genbank assembly files
        # run this workflow in batch mode 
        batch_process = batch_process,
        enable_blastp_cache = enable_blastp_cache,
        gems_library_mode = gems_library_mode,
        enzyme_fuzzy = enzyme_fuzzy,
        batch_mode = batch_mode,
        workdir_root = workdir_root,
        pfam2go = pfam2go,
        kcat_light_model = normalize_model_dir(kcat_light_model),
        catapro_models = normalize_model_dir(catapro_models),
        prot_t5 = normalize_model_dir(prot_t5),
        molt5 = normalize_model_dir(molt5)
    );

    WorkflowRender::init_context(workdir_root );
    WorkflowRender::set_config(args);

    if (batch_mode == "sequential") {
        sequential_batch(src, 
            outputdir = workdir_root , 
            args = args);
    } else {
        # config run workflow
        WorkflowRender::run(registry = CellRender::annotation_workflow, debug = debug);
        WorkflowRender::finalize();

        biosafety_overview(release_dir = file.path(workdir_root, "release"));
    }

    invisible(NULL);
}

#' Normalize a Model Directory Path
#'
#' @param path Character path, or \code{NULL}.
#'
#' @return The normalized path, or \code{NULL} when \code{path} is \code{NULL}.
#'
#' @keywords internal
const normalize_model_dir = function(path) {
    if (is.null(path)) {
        return(NULL);
    }

    return(normalizePath(path));
}

#' Resolve the Reference Sequence Database Directory
#'
#' Checks whether the candidate directory contains the required reference
#' FASTA files (\code{KO.fasta}, \code{Pfam-A.fas}, \code{TF.fasta},
#' \code{ec_numbers.fasta}, and \code{subcellular.fasta}). If any file is
#' missing, the function falls back to the default \code{/opt/data/} path.
#'
#' @param localdb Character path to the candidate reference data directory,
#'   or \code{NULL} to use the package data directory.
#'
#' @return Character path to the resolved reference sequence data directory.
#'
#' @seealso \code{\link{modelling_cellgraph}}
#'
#' @keywords internal
const resolve_seq_data = function(localdb) {
    const seq_data = c("KO.fasta",
        "Pfam-A.fas",
        "TF.fasta",
        "ec_numbers.fasta",
        "subcellular.fasta");
    localdb <- localdb || normalizePath(@datadir);

    if (!all(sapply(`${localdb}/${seq_data}`, path -> file.exists(path)))) {
        localdb <- "/opt/data/";
    }

    return(localdb);
}