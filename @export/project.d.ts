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
    * Compiles a GenBank annotation project into a virtual cell model.
    * 
    * > Kinetic parameter prediction is enabled only when a prediction model is supplied.
    * >  When both model types are provided, LightKcat takes precedence over CataPro.
    * 
     * @param proj The GenBank annotation project object to compile.
     * @param datapool The reference data repository providing cached metabolic network and pathway data.
     * @param vcell_name An optional name for the generated virtual cell model.
     * 
     * + default value Is ``null``.
     * @param kcat_light_model Optional LightKcat model directory for predicting missing kinetic parameters.
     * 
     * + default value Is ``null``.
     * @param catapro_models Optional CataPro model directory for predicting missing kinetic parameters.
     *  Requires **prot_t5** and **molt5**.
     * 
     * + default value Is ``null``.
     * @param prot_t5 Optional ProtT5 encoder directory used by the CataPro backend.
     * 
     * + default value Is ``null``.
     * @param molt5 Optional MolT5 encoder directory used by the CataPro backend.
     * 
     * + default value Is ``null``.
     * @param gpr Optional GPR association scoring parameters. A default [GPRParameters](cref:T:SMRUCC.genomics.GCModeller.CompilerServices.GPRLink.GPRParameters)
     *  instance is used when omitted.
     * 
     * + default value Is ``null``.
     * @param env The R# runtime environment object.
     * 
     * + default value Is ``null``.
     * @return The compiled [VirtualCell](cref:T:SMRUCC.genomics.GCModeller.Assembly.GCMarkupLanguage.v2.VirtualCell) model.
   */
   function build(proj: object, datapool: object, vcell_name?: string, kcat_light_model?: string, catapro_models?: string, prot_t5?: string, molt5?: string, gpr?: object, env?: object): object;
   /**
    * Loads a GenBank annotation project from a compressed project file or stream.
    * 
    * 
     * @param file A file path or readable stream containing the zipped project data.
     * @param env The R# runtime environment object.
     * 
     * + default value Is ``null``.
     * @return The loaded [GenBankProject](cref:T:CellBuilder.GenBankProject) instance, or an R# error message when
     *  the input stream cannot be opened.
   */
   function load(file: any, env?: object): any;
   /**
    * Creates a new GenBank annotation project from GenBank assembly files or objects.
    * 
    * 
     * @param replicons A collection or stream of NCBI GenBank assembly files or parsed replicon objects.
     * @param strict When `True`, invalid input entries cause an error; when `False`,
     *  parsing proceeds in a permissive mode. Defaults to `True`.
     * 
     * + default value Is ``true``.
     * @param env The R# runtime environment object.
     * 
     * + default value Is ``null``.
     * @return A new [GenBankProject](cref:T:CellBuilder.GenBankProject) instance, or an R# error message when the
     *  input stream cannot be parsed.
   */
   function new(replicons: any, strict?: boolean, env?: object): object;
   /**
    * Saves a GenBank annotation project to a compressed project file.
    * 
    * 
     * @param proj The GenBank annotation project object to save.
     * @param file A file path or writable stream that receives the zipped project data.
     * @param env The R# runtime environment object.
     * 
     * + default value Is ``null``.
     * @return `Nothing` on success, or an R# error message when the output stream
     *  cannot be opened.
   */
   function save(proj: object, file: any, env?: object): any;
   /**
    * Gets the scientific name of the organism represented by a GenBank project.
    * 
    * 
     * @param proj The GenBank annotation project object.
     * @return The scientific name stored in the project taxonomy information.
   */
   function scientific_name(proj: object): string;
}
