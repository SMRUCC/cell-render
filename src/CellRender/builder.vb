Imports System.IO
Imports CellBuilder
Imports Microsoft.VisualBasic.CommandLine
Imports Microsoft.VisualBasic.CommandLine.Reflection
Imports Microsoft.VisualBasic.Scripting.MetaData
Imports SMRUCC.genomics.Assembly.NCBI.GenBank
Imports SMRUCC.genomics.GCModeller.Assembly.GCMarkupLanguage.v2
Imports SMRUCC.genomics.GCModeller.CompilerServices.GPRLink
Imports SMRUCC.Rsharp.Runtime
Imports SMRUCC.Rsharp.Runtime.Components
Imports SMRUCC.Rsharp.Runtime.Internal.[Object]
Imports SMRUCC.Rsharp.Runtime.Interop
Imports RInternal = SMRUCC.Rsharp.Runtime.Internal

<Package("project")>
<RTypeExport("genbank_project", GetType(GenBankProject))>
Module ProjectBuilder

    Sub Main()
        Call RInternal.generic.add("writeBin", GetType(GenBankProject), AddressOf saveProject)
    End Sub

    Private Function saveProject(proj As GenBankProject, args As list, env As Environment) As Object
        Return save(proj, args!con, env)
    End Function

    ''' <summary>
    ''' Creates a new GenBank annotation project from GenBank assembly files or objects.
    ''' </summary>
    ''' <param name="replicons">
    ''' A collection or stream of NCBI GenBank assembly files or parsed replicon objects.
    ''' </param>
    ''' <param name="strict">
    ''' When <c>True</c>, invalid input entries cause an error; when <c>False</c>,
    ''' parsing proceeds in a permissive mode. Defaults to <c>True</c>.
    ''' </param>
    ''' <param name="env">The R# runtime environment object.</param>
    ''' <returns>
    ''' A new <see cref="GenBankProject"/> instance, or an R# error message when the
    ''' input stream cannot be parsed.
    ''' </returns>
    <ExportAPI("new")>
    <RApiReturn(GetType(GenBankProject))>
    Public Function create(<RRawVectorArgument> replicons As Object,
                           Optional strict As Boolean = True,
                           Optional env As Environment = Nothing) As Object

        Dim pull As PipeIterator(Of GBFF.File) = pipeline.Stream(Of GBFF.File)(replicons, env)

        If pull.isError Then
            Return pull.getError
        End If

        Return New ProjectCreator().FromGenBank(pull, strict:=strict)
    End Function

    ''' <summary>
    ''' Saves a GenBank annotation project to a compressed project file.
    ''' </summary>
    ''' <param name="proj">The GenBank annotation project object to save.</param>
    ''' <param name="file">
    ''' A file path or writable stream that receives the zipped project data.
    ''' </param>
    ''' <param name="env">The R# runtime environment object.</param>
    ''' <returns>
    ''' <c>Nothing</c> on success, or an R# error message when the output stream
    ''' cannot be opened.
    ''' </returns>
    <ExportAPI("save")>
    Public Function save(proj As GenBankProject, file As Object, Optional env As Environment = Nothing) As Object
        Dim is_file As Boolean = False
        Dim s = SMRUCC.Rsharp.GetFileStream(file, IO.FileAccess.Write, env, is_filepath:=is_file)

        If s Like GetType(Message) Then
            Return s.TryCast(Of Message)
        Else
            Call ProjectIO.SaveZip(proj, s.TryCast(Of Stream))

            Try
                Call s.TryCast(Of Stream).Flush()
            Catch ex As Exception

            End Try
        End If

        Try
            If is_file Then
                Call s.TryCast(Of Stream).Dispose()
            End If
        Catch ex As Exception

        End Try

        Return Nothing
    End Function

    ''' <summary>
    ''' Loads a GenBank annotation project from a compressed project file or stream.
    ''' </summary>
    ''' <param name="file">A file path or readable stream containing the zipped project data.</param>
    ''' <param name="env">The R# runtime environment object.</param>
    ''' <returns>
    ''' The loaded <see cref="GenBankProject"/> instance, or an R# error message when
    ''' the input stream cannot be opened.
    ''' </returns>
    <ExportAPI("load")>
    Public Function load(<RRawVectorArgument> file As Object, Optional env As Environment = Nothing) As Object
        Dim is_file As Boolean = False
        Dim s = SMRUCC.Rsharp.GetFileStream(file, IO.FileAccess.Read, env, is_filepath:=is_file)

        If s Like GetType(Message) Then
            Return s.TryCast(Of Message)
        Else
            Return ProjectIO.Load(s.TryCast(Of Stream))
        End If
    End Function

    ''' <summary>
    ''' Gets the scientific name of the organism represented by a GenBank project.
    ''' </summary>
    ''' <param name="proj">The GenBank annotation project object.</param>
    ''' <returns>The scientific name stored in the project taxonomy information.</returns>
    <ExportAPI("scientific_name")>
    Public Function taxonomy_name(proj As GenBankProject) As String
        Return proj.taxonomy.scientificName
    End Function

    ''' <summary>
    ''' Compiles a GenBank annotation project into a virtual cell model.
    ''' </summary>
    ''' <param name="proj">The GenBank annotation project object to compile.</param>
    ''' <param name="datapool">
    ''' The reference data repository providing cached metabolic network and pathway data.
    ''' </param>
    ''' <param name="vcell_name">
    ''' An optional name for the generated virtual cell model.
    ''' </param>
    ''' <param name="kcat_light_model">
    ''' Optional LightKcat model directory for predicting missing kinetic parameters.
    ''' </param>
    ''' <param name="catapro_models">
    ''' Optional CataPro model directory for predicting missing kinetic parameters.
    ''' Requires <paramref name="prot_t5"/> and <paramref name="molt5"/>.
    ''' </param>
    ''' <param name="prot_t5">Optional ProtT5 encoder directory used by the CataPro backend.</param>
    ''' <param name="molt5">Optional MolT5 encoder directory used by the CataPro backend.</param>
    ''' <param name="gpr">
    ''' Optional GPR association scoring parameters. A default <see cref="GPRParameters"/>
    ''' instance is used when omitted.
    ''' </param>
    ''' <param name="env">The R# runtime environment object.</param>
    ''' <returns>The compiled <see cref="VirtualCell"/> model.</returns>
    ''' <remarks>
    ''' Kinetic parameter prediction is enabled only when a prediction model is supplied.
    ''' When both model types are provided, LightKcat takes precedence over CataPro.
    ''' </remarks>
    <ExportAPI("build")>
    Public Function build(proj As GenBankProject, datapool As DataRepository,
                          Optional vcell_name As String = Nothing,
                          Optional kcat_light_model As String = Nothing,
                          Optional catapro_models As String = Nothing,
                          Optional prot_t5 As String = Nothing,
                          Optional molt5 As String = Nothing,
                          Optional gpr As GPRParameters = Nothing,
                          Optional env As Environment = Nothing) As VirtualCell

        Dim kinetics As KineticsPredictionOptions = Nothing

        If Not String.IsNullOrWhiteSpace(kcat_light_model) Then
            kinetics = New KineticsPredictionOptions With {
                .Backend = "kcatlight",
                .ModelDir = kcat_light_model.Trim()
            }
        ElseIf Not String.IsNullOrWhiteSpace(catapro_models) Then
            If String.IsNullOrWhiteSpace(prot_t5) OrElse String.IsNullOrWhiteSpace(molt5) Then
                Throw New ArgumentException("CataPro kinetic parameter prediction requires both prot_t5 and molt5 encoder directories")
            End If
            kinetics = New KineticsPredictionOptions With {
                .Backend = "catapro",
                .ModelDir = catapro_models.Trim(),
                .ProtT5 = prot_t5.Trim(),
                .MolT5 = molt5.Trim()
            }
        End If

        Dim compiler As New Compiler(proj, datapool, defaultName:=vcell_name, kinetics:=kinetics, gprOptions:=gpr)
        Dim args As CommandLine = CommandLine.Parse($"--build --name ""{vcell_name}""")
        Dim model As VirtualCell = compiler.Compile(args)

        Return model
    End Function
End Module
