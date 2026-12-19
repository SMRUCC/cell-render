imports "project" from "CellRender";
imports "workflow" from "CellRender";

#' Locate the pfam2go mapping file
#'
#' Resolves the pfam2go mapping file path from the workflow configuration
#' (\code{pfam2go}) or from the default candidate locations. The mapping file
#' is used to convert the Pfam domain annotation result into Gene Ontology
#' terms.
#'
#' @return Character. The file path of \code{pfam2go.txt}.
#'
#' @keywords internal
const resolve_pfam2go_file = function() {
    let configured = get_config("pfam2go");

    if (!is.null(configured) && length(configured) > 0 && configured != "") {
        if (file.exists(configured)) {
            return(configured);
        } else {
            stop(`the configured pfam2go mapping file does not exists: ${configured}`);
        }
    }

    let candidates = c(
        file.path(@datadir, "pfam2go.txt"),
        file.path(@datadir, "pfam", "pfam2go.txt"),
        system.file("data/pfam/pfam2go.txt", package = "GCModeller"),
    );

    for(let path in candidates) {
        if (file.exists(path)) {
            return(path);
        }
    }

    stop("the pfam2go mapping file was not found, please configure the 'pfam2go' option!");
}

#' Select the First Existing File from Candidates
#'
#' @param files Character vector of candidate file paths.
#'
#' @return The first existing file path, or \code{NULL} when none exists.
#'
#' @keywords internal
const find_existing_file = function(files) {
    for(let path in files) {
        if (file.exists(path)) {
            return(path);
        }
    }

    NULL;
}

#' Assign GO Terms from Pfam Annotation Result to a GenBank Project
#'
#' Reads the \code{Pfam.csv} domain annotation table, converts the Pfam domains
#' into GO terms via the \code{workflow::set_pfam_go} API (which uses the
#' \code{PfamAssign} / \code{pfam2go} core annotation workflow), and saves the
#' GO term IDs into the project gene table (\code{GO} field).
#'
#' @param proj_file Character. The file path of the GenBank project
#'   (\code{builder.gcproj}).
#' @param pfam_csv Character. The file path of the \code{Pfam.csv} domain
#'   annotation table.
#' @param pfam2go Character or \code{NULL}. The file path of the
#'   \code{pfam2go.txt} mapping file. When \code{NULL} (default), the mapping
#'   file is resolved automatically via \code{resolve_pfam2go_file()}.
#'
#' @return \code{invisible(NULL)}. The updated project is written back to
#'   \code{proj_file}.
const annotate_pfam_go = function(proj_file, pfam_csv, pfam2go = NULL) {
    if (is.null(pfam2go)) {
        pfam2go = resolve_pfam2go_file();
    }

    if (!file.exists(proj_file)) {
        stop(`the genbank project file does not exists: ${proj_file}`);
    }

    if (!file.exists(pfam_csv)) {
        message(`[GO] Pfam annotation table was not found, skip GO annotation: ${pfam_csv}`);
        return(invisible(NULL));
    }

    let proj = project::load(proj_file);
    proj = workflow::set_pfam_go(proj, pfam_csv, pfam2go);
    project::save(proj, file = proj_file);

    invisible(NULL);
}

#' Locate the Pfam Annotation Table for a Model
#'
#' Searches the \code{make_genbank_proj} workspace and workflow temporary
#' directories for the \code{Pfam.csv} file associated with a model.
#'
#' @param model_id Character model identifier, or \code{NULL} to search for the
#'   single-model workspace \code{Pfam.csv}.
#'
#' @return Character file path to \code{Pfam.csv}, or \code{NULL} if not found.
#'
#' @seealso \code{\link{make_go_annotation}}, \code{\link{annotate_pfam_go}}
#'
#' @keywords internal
const locate_model_pfam_csv = function(model_id = NULL) {
    let genbank_ws = WorkflowRender::workspace("make_genbank_proj");
    let tmp_root = get_config("workdir_root");
    let candidates = c();

    if (is.null(model_id)) {
        candidates = c(candidates, file.path(genbank_ws, "Pfam.csv"));

        if (!is.null(tmp_root)) {
            candidates = c(
                candidates,
                file.path(tmp_root, "tmp", "Pfam.csv"),
                file.path(tmp_root, "tmp", "workflow_tmp", "make_genbank_proj", "Pfam.csv")
            );
        }
    } else {
        candidates = c(candidates, file.path(genbank_ws, model_id, "Pfam.csv"));

        if (!is.null(tmp_root)) {
            candidates = c(candidates, file.path(tmp_root, "tmp", model_id, "Pfam.csv"));
        }
    }

    find_existing_file(candidates);
}

#' Annotate GO Terms from Pfam Domain Results
#'
#' Workflow module that writes the Pfam based GO annotation result into the
#' GenBank project session files. In batch mode, every model directory listed
#' by \code{list_batch_models()} is processed. In single model mode, the
#' project configured by \code{proj_file} is processed.
#'
#' @param app The application object passed by the workflow engine.
#' @param context The execution context passed by the workflow engine.
#'
#' @return \code{invisible(NULL)}.
#'
#' @seealso \code{\link{annotate_pfam_go}}, \code{\link{make_genbank_proj}},
#'   \code{\link{make_diamond_hits}}, \code{\link{make_terms}},
#'   \code{\link{build_project}}
#'
#' @app make_go_annotation
#' @export
[@app "make_go_annotation"]
const make_go_annotation = function(app, context) {
    let batch_process = as.logical(get_config("batch_process"));
    let pfam2go = get_config("pfam2go");

    message("assign the Pfam based GO annotation terms into the model projects.");

    if (batch_process) {
        for(let model_dir in list_batch_models()) {
            let model_id = basename(model_dir);
            let proj_file = file.path(model_dir, "builder.gcproj");
            let pfam_csv = locate_model_pfam_csv(model_id);

            if (is.null(pfam_csv)) {
                message(`[GO] skip '${model_id}': Pfam.csv was not found.`);
                next;
            }

            annotate_pfam_go(proj_file, pfam_csv, pfam2go);
        }
    } else {
        let proj_file = get_config("proj_file");
        let pfam_csv = locate_model_pfam_csv(NULL);

        if (is.null(pfam_csv)) {
            message("[GO] skip single model: Pfam.csv was not found.");
        } else {
            annotate_pfam_go(proj_file, pfam_csv, pfam2go);
        }
    }

    invisible(NULL);
}
