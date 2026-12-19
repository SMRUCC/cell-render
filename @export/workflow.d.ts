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
    * get enzyme annotation result table from the project model
    * 
    * 
     * @param proj -
   */
   function enzyme_table(proj: object): object;
   /**
    * extract the gene table from the project model.
    * 
    * 
     * @param proj -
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
     * @param enzyme_fuzzy default value Is ``false``.
   */
   function open_datapool(dir: string, enzyme_fuzzy?: boolean): object;
   /**
    * extract of the protein fasta sequence data to file
    * 
    * 
     * @param proj -
     * @param file -
     * @param env -
     * 
     * + default value Is ``null``.
   */
   function save_proteins(proj: object, file: any, env?: object): any;
   /**
     * @param vfdb default value Is ``null``.
     * @param env default value Is ``null``.
   */
   function set_blastp_result(blastp_hits: any, proj: object, group: string, vfdb?: any, env?: object): any;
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
     * @param env default value Is ``null``.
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
    * set TFBS site scan match data
    * 
    * 
     * @param proj -
     * @param tfbs -
     * @param env -
     * 
     * + default value Is ``null``.
   */
   function set_tfbs(proj: object, tfbs: any, env?: object): any;
   /**
    * 
    * 
     * @param proj -
     * @param traits the phenotype annotation [ReportJSON](cref:T:SMRUCC.genomics.Analysis.metaTraits.Traitar.ReportJSON) result data.
     * @param env -
     * 
     * + default value Is ``null``.
   */
   function set_traits(proj: object, traits: any, env?: object): any;
   /**
    * extract of the tss upstream location site sequence data
    * 
    * 
     * @param proj -
   */
   function tss_upstream(proj: object): object;
   /**
   */
   function vf_table(proj: object): object;
}
