// export R# package module type define for javascript/typescript language
//
//    imports "workflow" from "CellRender";
//
// ref=CellRender.workflow@CellRender, Version=1.0.0.0, Culture=neutral, PublicKeyToken=null

/**
 * annotation workflow
 * 
*/
declare namespace workflow {
   /**
    * Gets the enzyme annotation records from a GenBank project.
    * 
    * 
     * @param proj The GenBank annotation project object.
     * @return An array of [ECNumberAnnotation](cref:T:CellBuilder.ECNumberAnnotation) records, or `Nothing` when
     *  the project or its annotation set is empty.
   */
   function enzyme_table(proj: object): object;
   /**
    * Extracts the gene annotation table from a GenBank annotation project.
    * 
    * 
     * @param proj The GenBank annotation project object.
     * @return An array of [GeneTable](cref:T:SMRUCC.genomics.ComponentModel.Annotation.GeneTable) records for all genes in the project.
   */
   function gene_table(proj: object): object;
   /**
    * check whether the genbank annotation project contains any GO annotation result.
    * 
    * 
     * @param proj the genbank annotation project object.
     * @return returns TRUE if any gene has GO terms annotated.
   */
   function has_go_annotation(proj: object): boolean;
   /**
    * Opens a local reference data repository used to build virtual cell models.
    * 
    * 
     * @param dir The directory containing the cached metabolic network and compound data.
     * @param enzyme_fuzzy Enables fuzzy EC number matching in reaction lookups when `True`.
     * 
     * + default value Is ``false``.
     * @return A configured [DataRepository](cref:T:CellBuilder.DataRepository) instance.
   */
   function open_datapool(dir: string, enzyme_fuzzy?: boolean): object;
   /**
    * Gets the quorum sensing (QS) annotation records from a GenBank project.
    * 
    * 
     * @param proj The GenBank annotation project object.
     * @return An array of [QSAnnotation](cref:T:CellBuilder.QSAnnotation) records, or `Nothing` when the
     *  project or its annotation set is empty.
   */
   function qs_table(proj: object): object;
   /**
    * Exports the protein sequences of a GenBank project as FASTA data.
    * 
    * 
     * @param proj The GenBank annotation project object.
     * @param file A file path or writable stream that receives the protein FASTA data.
     * @param env The R# runtime environment object.
     * 
     * + default value Is ``null``.
     * @return `Nothing` on success, or an R# error message when the output stream
     *  cannot be opened.
   */
   function save_proteins(proj: object, file: any, env?: object): any;
   /**
    * Assigns parsed BLASTP hit collections to an annotation group in the project.
    * 
    * 
     * @param blastp_hits A collection or stream of parsed [HitCollection](cref:T:SMRUCC.genomics.Interops.NCBI.Extensions.Tasks.Models.HitCollection) objects produced
     *  by DIAMOND BLASTP and grouped by query gene.
     * @param proj The GenBank annotation project object to update.
     * @param group The target annotation group. Supported values are `ec_number`,
     *  `subcellular_location`, `transcript_factor`, `ko`,
     *  `vf`, and `qs`.
     * @param vfdb Optional virulence factor database records used when **group**
     *  is `vf`.
     * 
     * + default value Is ``null``.
     * @param qs_metadata Optional QS protein metadata records used when **group**
     *  is `qs`.
     * 
     * + default value Is ``null``.
     * @param qs_reference Optional QS signal molecule reference records used when **group**
     *  is `qs`.
     * 
     * + default value Is ``null``.
     * @param domain The organism domain used to filter subcellular localization terms when
     *  **group** is `subcellular_location`. Supported values are
     *  `bacteria`, `plant`, `animal`, and `fungi`.
     * 
     * + default value Is ``'bacteria'``.
     * @param env The R# runtime environment object.
     * 
     * + default value Is ``null``.
     * @return `Nothing` on success, or an R# error message when the input stream is
     *  invalid or **group** is unsupported.
   */
   function set_blastp_result(blastp_hits: any, proj: object, group: string, vfdb?: any, qs_metadata?: any, qs_reference?: any, domain?: string, env?: object): any;
   /**
    * assign the GO annotation terms into the genbank annotation project.
    * 
    * 
     * @param proj the genbank annotation project object.
     * @param annotations the GO annotation result which is produced by the pfam2go annotation workflow
     *  ([ProteinAnnotation](cref:T:SMRUCC.genomics.Data.GeneOntology.Annotation.ProteinAnnotation) list for each protein).
     * @param env the R# runtime environment object.
     * 
     * + default value Is ``null``.
     * @return the genbank annotation project object which contains the GO annotation result
     *  in its gene table.
   */
   function set_go_annotation(proj: object, annotations: object, env?: object): any;
   /**
    * Attaches processed KEGG pathway and reaction data to the reference data repository.
    * 
    * > Generic pathway maps (map01100, map01110, and map01120) are filtered out before
    * >  the KEGG pathway data is converted into GPR association reference pathways.
    * 
     * @param repo The target reference data repository.
     * @param maps A collection or stream of KEGG pathway map objects.
     * @param reactions A collection or stream of KEGG reaction objects.
     * @param env The R# runtime environment object.
     * 
     * + default value Is ``null``.
     * @return The repository with pathway data attached, or an R# error message when the
     *  input stream is invalid.
   */
   function set_kegg_pathways(repo: object, maps: any, reactions: any, env?: object): any;
   /**
    * assign the GO annotation terms to the genbank annotation project based on
    *  the pfam domain annotation table and the pfam2go mapping file.
    * 
    * 
     * @param proj the genbank annotation project object.
     * @param pfam_csv the file path of the Pfam.csv domain annotation table.
     * @param pfam2go the file path of the pfam2go.txt mapping file.
     * @param env the R# runtime environment object.
     * 
     * + default value Is ``null``.
     * @return the updated genbank annotation project object.
   */
   function set_pfam_go(proj: object, pfam_csv: string, pfam2go: string, env?: object): any;
   /**
    * Stores transcription factor binding site (TFBS) motif scan matches in the project.
    * 
    * 
     * @param proj The GenBank annotation project object to update.
     * @param tfbs A collection or stream of [MotifMatch](cref:T:SMRUCC.genomics.Analysis.SequenceTools.SequencePatterns.MotifMatch) records grouped by motif title.
     * @param env The R# runtime environment object.
     * 
     * + default value Is ``null``.
     * @return The updated project object, or an R# error message when the input stream is invalid.
   */
   function set_tfbs(proj: object, tfbs: any, env?: object): any;
   /**
    * Stores predicted phenotypic trait results in the project annotation set.
    * 
    * 
     * @param proj The GenBank annotation project object to update.
     * @param traits A collection or stream of phenotype prediction records ([ReportJSON](cref:T:SMRUCC.genomics.Analysis.metaTraits.Traitar.ReportJSON)).
     * @param env The R# runtime environment object.
     * 
     * + default value Is ``null``.
     * @return The updated project object, or an R# error message when the input stream is invalid.
   */
   function set_traits(proj: object, traits: any, env?: object): any;
   /**
    * Extracts the transcription start site (TSS) upstream region sequences.
    * 
    * 
     * @param proj The GenBank annotation project object.
     * @return An array of [FastaSeq](cref:T:SMRUCC.genomics.SequenceModel.FASTA.FastaSeq) objects representing the TSS upstream
     *  region sequences for all genes in the project.
   */
   function tss_upstream(proj: object): object;
   /**
    * Gets the virulence factor (VF) annotation records from a GenBank project.
    * 
    * 
     * @param proj The GenBank annotation project object.
     * @return An array of [VFAnnotation](cref:T:SMRUCC.genomics.Analysis.Metagenome.MetaFunction.VFDB.VFAnnotation) records, or `Nothing` when the
     *  project or its annotation set is empty.
   */
   function vf_table(proj: object): object;
}
