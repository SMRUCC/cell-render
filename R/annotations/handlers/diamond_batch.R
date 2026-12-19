
const diamond_batch = function(diamond_blastp, diamond, temp_dir) {
    let source_dir = WorkflowRender::workspace("make_genbank_proj");
    let enable_blastp_cache = as.logical(get_config("enable_blastp_cache"));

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
        if ((file.size(ec_out) < check_size) || !enable_blastp_cache) {                
            diamond_blastp("ec_number", proteins, output = ec_out);
        }
        if ((file.size(cc_out) < check_size) || !enable_blastp_cache) {
            diamond_blastp("subcellular", proteins, output = cc_out);
        }
        if ((file.size(tf_out) < check_size) || !enable_blastp_cache) {
            diamond_blastp("transcript_factor",proteins, output = tf_out);
        }
        if ((file.size(ko_out) < check_size) || !enable_blastp_cache) {
            diamond_blastp("ko",proteins, output = ko_out);
        }
        if ((file.size(vf_out) < check_size) || !enable_blastp_cache) {
            diamond_blastp("vf", proteins, output = vf_out);
        }

        message(`[${model_id}] diamond blastp search job done!`);
    }
}