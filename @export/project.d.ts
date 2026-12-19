// export R# package module type define for javascript/typescript language
//
//    imports "project" from "CellRender";
//
// ref=CellRender.ProjectBuilder@CellRender, Version=1.0.0.0, Culture=neutral, PublicKeyToken=null

/**
 * 
*/
declare namespace project {
   /**
    * build the genbank project as a virtual cell model
    * 
    * 
     * @param proj -
     * @param datapool -
     * @param vcell_name -
     * 
     * + default value Is ``null``.
     * @param kcat_light_model 
     * + default value Is ``null``.
     * @param catapro_models 
     * + default value Is ``null``.
     * @param prot_t5 
     * + default value Is ``null``.
     * @param molt5 
     * + default value Is ``null``.
     * @param gpr 
     * + default value Is ``null``.
     * @param env 
     * + default value Is ``null``.
   */
   function build(proj: object, datapool: object, vcell_name?: string, kcat_light_model?: string, catapro_models?: string, prot_t5?: string, molt5?: string, gpr?: object, env?: object): object;
   /**
     * @param env default value Is ``null``.
   */
   function load(file: any, env?: object): any;
   /**
    * 
    * 
     * @param replicons a vector of the ncbi genbank object of the genome replicons
     * @param strict 
     * + default value Is ``true``.
     * @param env -
     * 
     * + default value Is ``null``.
   */
   function new(replicons: any, strict?: boolean, env?: object): object;
   /**
     * @param env default value Is ``null``.
   */
   function save(proj: object, file: any, env?: object): any;
   /**
   */
   function scientific_name(proj: object): string;
}
