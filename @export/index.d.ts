// export R# source type define for javascript/typescript language
//
// package_source=CellRender

declare namespace CellRender {
   module _ {
      /**
      */
      function onLoad(): object;
   }
   /**
     * @param knn default value Is ``200``.
     * @param workdir default value Is ``./``.
   */
   function analysis(embedding_file: any, knn?: any, workdir?: any): object;
   /**
     * @param pfam2go default value Is ``null``.
   */
   function annotate_pfam_go(proj_file: any, pfam_csv: any, pfam2go?: any): object;
   /**
   */
   function annotation_workflow(): object;
   /**
     * @param diamond default value Is ``Call "Sys.which"("diamond")``.
     * @param n_threads default value Is ``32``.
     * @param data_dir default value Is ``/opt/data``.
   */
   function batch_diamond(source_dir: any, result_dir: any, diamond?: any, n_threads?: any, data_dir?: any): object;
   /**
     * @param report_file default value Is ``null``.
   */
   function biosafety_assess_strain(strain_dir: any, report_file?: any): object;
   /**
     * @param report_file default value Is ``null``.
   */
   function biosafety_overview(release_dir: any, report_file?: any): object;
   /**
   */
   function build_project(app: any, context: any): object;
   /**
   */
   function check_build_module(flag: any): object;
   /**
   */
   function clr_diamond(q: any, s: any): object;
   /**
     * @param vcell_name default value Is ``null``.
     * @param kcat_light_model default value Is ``null``.
     * @param catapro_models default value Is ``null``.
     * @param prot_t5 default value Is ``null``.
     * @param molt5 default value Is ``null``.
   */
   function compile_model(proj_file: any, save_model: any, registry: any, vcell_name?: any, kcat_light_model?: any, catapro_models?: any, prot_t5?: any, molt5?: any): object;
   /**
   */
   function diamond_batch(diamond_blastp: any, diamond: any, temp_dir: any): object;
   /**
   */
   function diamond_blastp_options(db: any): object;
   /**
   */
   function diamond_cache_signature(localdb: any, proteins: any): object;
   /**
     * @param workdir default value Is ``./``.
     * @param union_contigs default value Is ``250``.
   */
   function diamond_embedding(diamond_result: any, workdir?: any, union_contigs?: any): object;
   /**
   */
   function diamond_interop(): object;
   /**
     * @param workdir default value Is ``./``.
     * @param node_equals default value Is ``0.999``.
   */
   function export_tree(embedding_file: any, workdir?: any, node_equals?: any): object;
   /**
     * @param workdir default value Is ``./``.
     * @param upstream_size default value Is ``150``.
     * @param tag_genbank_accid default value Is ``false``.
     * @param verbose default value Is ``true``.
   */
   function extract_gbff(src: any, workdir?: any, upstream_size?: any, tag_genbank_accid?: any, verbose?: any): object;
   /**
   */
   function extract_genomes(src: any, outputdir: any): object;
   /**
   */
   function find_existing_file(files: any): object;
   /**
     * @param outputdir default value Is ``./``.
   */
   function genome_scatter_viz(data: any, outputdir?: any): object;
   /**
     * @param tqdm_list default value Is ``false``.
   */
   function list_batch_models(tqdm_list?: any): object;
   /**
     * @param model_id default value Is ``null``.
   */
   function locate_model_pfam_csv(model_id?: any): object;
   /**
     * @param outputdir default value Is ``./``.
   */
   function MAGs_model(contigs: any, tax_str: any, outputdir?: any): object;
   /**
   */
   function make_blastp_term(proj_file: any, model_dir: any): object;
   /**
     * @param diamond default value Is ``Call "Sys.which"("diamond")``.
   */
   function make_diamond(local_db: any, diamond?: any): object;
   /**
   */
   function make_diamond_hits(app: any, context: any): object;
   /**
   */
   function make_genbank_proj(app: any, context: any): object;
   /**
     * @param workdir default value Is ````.
     * @param batch_process default value Is ``false``.
   */
   function make_genbank_proj_file(src: any, release_dir: any, workdir?: any, batch_process?: any): object;
   /**
   */
   function make_go_annotation(app: any, context: any): object;
   /**
   */
   function make_terms(app: any, context: any): object;
   /**
   */
   function make_TRN(app: any, context: any): object;
   /**
     * @param traitar default value Is ``/opt/metaTraits``.
   */
   function metaTraits(diamond: any, traitar?: any): object;
   /**
   */
   function model_accession_id(replicons: any): object;
   /**
     * @param outputdir default value Is ``null``.
     * @param name default value Is ``null``.
     * @param up_len default value Is ``150``.
     * @param localdb default value Is ``/opt/data``.
     * @param diamond default value Is ``Call "Sys.which"("diamond")``.
     * @param domain default value Is ``Call "c"("bacteria",
     *       "plant",
     *       "animal",
     *       "fungi")``.
     * @param builds default value Is ``Call "c"("TRN_network", "Metabolic_network")``.
     * @param enable_blastp_cache default value Is ``false``.
     * @param enzyme_fuzzy default value Is ``false``.
     * @param gems_library_mode default value Is ``true``.
     * @param batch_mode default value Is ``Call "c"("batch", "sequential")``.
     * @param n_threads default value Is ``32``.
     * @param pfam2go default value Is ``null``.
     * @param kcat_light_model default value Is ``/opt/kcat_light_model``.
     * @param catapro_models default value Is ``null``.
     * @param prot_t5 default value Is ``null``.
     * @param molt5 default value Is ``null``.
     * @param debug default value Is ``Call "c"()``.
   */
   function modelling_cellgraph(src: any, outputdir?: any, name?: any, up_len?: any, localdb?: any, diamond?: any, domain?: any, builds?: any, enable_blastp_cache?: any, enzyme_fuzzy?: any, gems_library_mode?: any, batch_mode?: any, n_threads?: any, pfam2go?: any, kcat_light_model?: any, catapro_models?: any, prot_t5?: any, molt5?: any, debug?: any): object;
   /**
   */
   function normalize_model_dir(path: any): object;
   /**
   */
   function pairwise_builder(proj_dir: any): object;
   /**
     * @param diamond default value Is ``Call "Sys.which"("diamond")``.
     * @param n_threads default value Is ``32``.
     * @param skip_blastp default value Is ``false``.
   */
   function pangenome_analysis(src: any, result_dir: any, diamond?: any, n_threads?: any, skip_blastp?: any): object;
   /**
     * @param workdir default value Is ``./``.
     * @param diamond default value Is ``Call "Sys.which"("diamond")``.
     * @param n_threads default value Is ``24``.
     * @param subj default value Is ``Call "c"("sseqid", "stitle")``.
     * @param localdb default value Is ``/opt/data``.
   */
   function pfam_diamond(proteins: any, workdir?: any, diamond?: any, n_threads?: any, subj?: any, localdb?: any): object;
   /**
   */
   function resolve_pfam2go_file(): object;
   /**
   */
   function resolve_seq_data(localdb: any): object;
   /**
     * @param n_threads default value Is ``8``.
     * @param motif_pvalcut default value Is ``1E-06``.
   */
   function scan_tfbs_batch(motifs_db: any, n_threads?: any, motif_pvalcut?: any): object;
   /**
     * @param outputdir default value Is ``./``.
     * @param args default value Is ``Call "list"()``.
   */
   function sequential_batch(src: any, outputdir?: any, args?: any): object;
   /**
     * @param workdir default value Is ``./``.
   */
   function singlecells_analysis(embedding_file: any, workdir?: any): object;
   /**
     * @param outputdir default value Is ``./``.
   */
   function singlecells_viz(rawdata: any, outputdir?: any): object;
   /**
   */
   function tfbs_motif_scanning(app: any, context: any): object;
}
