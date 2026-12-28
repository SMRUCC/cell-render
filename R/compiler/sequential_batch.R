#' Run the Virtual Cell Modelling Workflow Sequentially for Multiple GenBank Files
#'
#' Processes every GenBank source file in the configured source directory one
#' after another: initializes each project, extracts sequences, runs DIAMOND
#' BLASTP annotation and Pfam-based GO annotation, computes metaTraits, and
#' compiles the final virtual cell model. This mode uses less memory than the
#' parallel batch workflow.
#'
#' @param src Character. Path to the directory containing GenBank source files,
#'   or a single GenBank file path.
#' @param outputdir Character. Root directory for workflow temporary files,
#'   release projects, and generated models. Defaults to \code{"./"}.
#' @param args Optional list of additional workflow configuration values.
#'
#' @return \code{invisible(NULL)}. Called for its side effects of writing project
#'   files, annotation tables, and model XML files.
#'
#' @seealso \code{\link{modelling_cellgraph}}, \code{\link{make_genbank_proj_file}},
#'   \code{\link{make_blastp_term}}, \code{\link{compile_model}}
#'
#' @export
const sequential_batch = function(src, outputdir = "./", args = list()) {
    let workdir = file.path(outputdir, "tmp");
    let release_dir = get_config("release");    
    let genbank_files = list.files(get_config("src"), 
                                pattern = c("*.gb","*.gbk","*.gbff"), 
                                recursive = TRUE)
    ;    
    let enable_blastp_cache = as.logical(get_config("enable_blastp_cache"));
    # reference database dir path
    let localdb = get_config("localdb");  
    let diamond = get_config("diamond");
    let diamond_blastp = diamond_interop(); 
    let gems_library_mode = as.logical(get_config("gems_library_mode"));
    let gemlib_dir = get_config("gem_libout");
    let enzyme_fuzzy = as.logical(get_config("enzyme_fuzzy"));
    let kcat_light_model = get_config("kcat_light_model");
    let catapro_models = get_config("catapro_models");
    let prot_t5 = get_config("prot_t5");
    let molt5 = get_config("molt5");
    let registry = workflow::open_datapool(
        dir = get_config("localdb"), 
        enzyme_fuzzy = enzyme_fuzzy
    );

    registry <- set_kegg_pathways(registry, 
        maps = GCModeller::load_kegg_maps(), 
        reactions = GCModeller::kegg_reactions()
    );

    message(`Build virtualcell community model based ${length(genbank_files)} genbank source files!`);
    setwd(workdir);
    # make reference database
    make_diamond(localdb, diamond);

    for(let file in genbank_files) {
        message("start to run modelling of:");
        message(file);

        let model_proj = file |> make_genbank_proj_file(
            release_dir = release_dir,
            workdir = workdir,
            batch_process = TRUE
        );
        let model_id = basename(model_proj );
        let proteins = file.path(workdir,model_id , "proteins.fasta");
        let protein_pfam = file.path(dirname(proteins), "Pfam.csv");

        model_dir <- file.path(workdir, model_id);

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
        let check_size = 4[KB];
        
        if (file.size(protein_pfam) < check_size) {
            # no cache data
            # run process
            pfam_diamond(
                proteins, 
                workdir = dirname(proteins), 
                diamond = diamond
            );
            
        }        

        let stamp_file = file.path(model_dir, "diamond.cache");
        let expected_stamp = diamond_cache_signature(localdb, proteins);
        let cache_ok = enable_blastp_cache && file.exists(stamp_file);
        if (cache_ok) {
            let cached_stamp = paste(readLines(stamp_file), collapse = "|");
            cache_ok <- cached_stamp == expected_stamp;
        }

        let check_cache = cache_ok 
                        && (file.size(ec_out) > check_size) 
                        && (file.size(cc_out) > check_size) 
                        && (file.size(tf_out) > check_size)
                        && (file.size(ko_out) > check_size)
                        && (file.size(vf_out) > check_size)
                        && (file.size(qs_out) > check_size)
        ;

        if (!check_cache) {    
            message("run diamond blastp search!");

            # then run diamond blastp search against the reference database
            diamond_blastp("ec_number", proteins, output = ec_out);
            diamond_blastp("subcellular", proteins, output = cc_out);
            diamond_blastp("transcript_factor",proteins, output = tf_out);
            diamond_blastp("ko", proteins, output = ko_out);
            diamond_blastp("vf", proteins, output = vf_out);
            diamond_blastp("qs", proteins, output = qs_out);

            writeLines(expected_stamp, con = stamp_file);
        }

        message(`[${model_id}] diamond blastp search job done!`);

        let proj_file = file.path(model_proj , "builder.gcproj");
        let traits = metaTraits(file.path(model_dir, "proteins.tsv"));

        message("save blastp terms into model project!");
        proj_file |> make_blastp_term(            
            model_dir = model_dir
        );

        writeLines(jsonlite::toJSON(traits ), con = file.path( model_proj,"metaTraits.json" ));
        write.csv(as.data.frame(traits ), file = file.path(model_proj, "metaTraits.csv"));

        # assign the Pfam based GO terms into the project session
        annotate_pfam_go(proj_file, protein_pfam, get_config("pfam2go"));

        let save_xml = file.path(model_dir, "model.xml");

        if (gems_library_mode) {
            let tax_name = project::load(proj_file) |> scientific_name();
            let filename = normalizeFileName(tax_name, FALSE,maxchars = 64);

            save_xml <- file.path(gemlib_dir, `${filename}.xml`);
        }

        message(`run build virtualcell model of '${basename(model_dir)}'!`);

        proj_file |> compile_model(
            save_model = save_xml, registry = registry,
            kcat_light_model = kcat_light_model,
            catapro_models = catapro_models,
            prot_t5 = prot_t5,
            molt5 = molt5);

        message("~ single model job done!");
    }
}
