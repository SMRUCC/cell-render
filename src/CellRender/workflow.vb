Imports System.IO
Imports System.Runtime.CompilerServices
Imports CellBuilder
Imports Microsoft.VisualBasic.CommandLine.Reflection
Imports Microsoft.VisualBasic.ComponentModel.Collection
Imports Microsoft.VisualBasic.Data.Framework
Imports Microsoft.VisualBasic.Linq
Imports Microsoft.VisualBasic.Scripting.MetaData
Imports Microsoft.VisualBasic.Text.Xml.Models
Imports SMRUCC.genomics.Analysis.Metagenome.MetaFunction.VFDB
Imports SMRUCC.genomics.Analysis.metaTraits.Traitar
Imports SMRUCC.genomics.Analysis.SequenceTools.SequencePatterns
Imports SMRUCC.genomics.Assembly.KEGG.DBGET.bGetObject
Imports SMRUCC.genomics.Assembly.KEGG.WebServices.XML
Imports SMRUCC.genomics.ComponentModel.Annotation
Imports SMRUCC.genomics.Data.GeneOntology.Annotation
Imports SMRUCC.genomics.Data.GeneOntology.Annotation.xref2go
Imports SMRUCC.genomics.GCModeller.CompilerServices
Imports SMRUCC.genomics.GCModeller.ModellingEngine.Model
Imports SMRUCC.genomics.Interops.NCBI.Extensions
Imports SMRUCC.genomics.Interops.NCBI.Extensions.Tasks.Models
Imports SMRUCC.genomics.ProteinModel
Imports SMRUCC.genomics.SequenceModel.FASTA
Imports SMRUCC.Rsharp.Runtime
Imports SMRUCC.Rsharp.Runtime.Components
Imports SMRUCC.Rsharp.Runtime.Internal.[Object]
Imports SMRUCC.Rsharp.Runtime.Interop
Imports RInternal = SMRUCC.Rsharp.Runtime.Internal

''' <summary>
''' annotation workflow
''' </summary>
<Package("workflow")>
<RTypeExport("vfdb", GetType(VFDBInfo))>
<RTypeExport("qs_reference", GetType(QSReference))>
<RTypeExport("qs_metadata", GetType(QSMetadata))>
Module workflow

    ''' <summary>
    ''' assign the GO annotation terms into the genbank annotation project.
    ''' </summary>
    ''' <param name="proj">
    ''' the genbank annotation project object.
    ''' </param>
    ''' <param name="annotations">
    ''' the GO annotation result which is produced by the pfam2go annotation workflow
    ''' (<see cref="ProteinAnnotation"/> list for each protein).
    ''' </param>
    ''' <param name="env">the R# runtime environment object.</param>
    ''' <returns>
    ''' the genbank annotation project object which contains the GO annotation result
    ''' in its gene table.
    ''' </returns>
    <ExportAPI("set_go_annotation")>
    Public Function set_go_annotation(proj As GenBankProject,
                                      annotations As AnnotationClusters,
                                      Optional env As Environment = Nothing) As Object
        If proj Is Nothing Then
            Return RInternal.debug.stop("the genbank project can not be nothing!", env)
        ElseIf annotations Is Nothing Then
            Return RInternal.debug.stop("the GO annotation result can not be nothing!", env)
        End If

        Call proj.SetGOAnnotation(annotations)
        Return proj
    End Function

    ''' <summary>
    ''' assign the GO annotation terms to the genbank annotation project based on
    ''' the pfam domain annotation table and the pfam2go mapping file.
    ''' </summary>
    ''' <param name="proj">the genbank annotation project object.</param>
    ''' <param name="pfam_csv">the file path of the Pfam.csv domain annotation table.</param>
    ''' <param name="pfam2go">the file path of the pfam2go.txt mapping file.</param>
    ''' <param name="env">the R# runtime environment object.</param>
    ''' <returns>the updated genbank annotation project object.</returns>
    <ExportAPI("set_pfam_go")>
    Public Function set_pfam_go(proj As GenBankProject,
                                pfam_csv As String,
                                pfam2go As String,
                                Optional env As Environment = Nothing) As Object
        If proj Is Nothing Then
            Return RInternal.debug.stop("the genbank project can not be nothing!", env)
        ElseIf Not File.Exists(pfam_csv) Then
            Return RInternal.debug.stop($"the pfam annotation table does not exists: {pfam_csv}", env)
        ElseIf Not File.Exists(pfam2go) Then
            Return RInternal.debug.stop($"the pfam2go mapping file does not exists: {pfam2go}", env)
        End If

        Dim pfams As PfamString() = pfam_csv.LoadCsv(Of PfamString)(mute:=True).ToArray
        Dim maps As Dictionary(Of String, toGO()) = toGO.Parse2GO(pfam2go) _
            .GroupBy(Function(pfam) pfam.entry) _
            .ToDictionary(Function(pfam) pfam.Key.Split(":"c).Last,
                          Function(group) group.ToArray)
        Dim clusters As AnnotationClusters = pfams.PfamAssign(maps)

        Call proj.SetGOAnnotation(clusters)
        Return proj
    End Function

    <Extension>
    Private Sub SetGOAnnotation(proj As GenBankProject, clusters As AnnotationClusters)
        If proj.gene_table.IsNullOrEmpty OrElse clusters Is Nothing OrElse clusters.proteins.IsNullOrEmpty Then
            Return
        End If

        Dim goIndex As New Dictionary(Of String, HashSet(Of String))(StringComparer.OrdinalIgnoreCase)

        For Each protein As ProteinAnnotation In clusters.proteins
            If protein Is Nothing OrElse String.IsNullOrEmpty(protein.proteinID) Then
                Continue For
            End If

            Dim terms As HashSet(Of String) = Nothing

            If Not goIndex.TryGetValue(protein.proteinID, terms) Then
                terms = New HashSet(Of String)(StringComparer.OrdinalIgnoreCase)
                goIndex(protein.proteinID) = terms
            End If

            If protein.GO_terms Is Nothing Then
                Continue For
            End If

            For Each term As NamedValue In protein.GO_terms.AsEnumerable
                If Not String.IsNullOrEmpty(term.name) Then
                    Call terms.Add(term.name.Trim)
                End If
            Next
        Next

        For Each gene As GeneTable In proj.gene_table.SafeQuery
            Dim terms As HashSet(Of String) = Nothing

            If Not goIndex.TryGetValue(gene.locus_id, terms) OrElse terms.Count = 0 Then
                Continue For
            End If

            If gene.GO.IsNullOrEmpty Then
                gene.GO = terms.ToArray
            Else
                gene.GO = gene.GO.Concat(terms).Distinct(StringComparer.OrdinalIgnoreCase).ToArray
            End If
        Next
    End Sub

    ''' <summary>
    ''' check whether the genbank annotation project contains any GO annotation result.
    ''' </summary>
    ''' <param name="proj">the genbank annotation project object.</param>
    ''' <returns>returns TRUE if any gene has GO terms annotated.</returns>
    <ExportAPI("has_go_annotation")>
    Public Function has_go_annotation(proj As GenBankProject) As Boolean
        If proj Is Nothing OrElse proj.gene_table.IsNullOrEmpty Then
            Return False
        End If

        Return proj.gene_table.Any(Function(gene) Not gene.GO.IsNullOrEmpty)
    End Function

    ''' <summary>
    ''' Extracts the gene annotation table from a GenBank annotation project.
    ''' </summary>
    ''' <param name="proj">The GenBank annotation project object.</param>
    ''' <returns>An array of <see cref="GeneTable"/> records for all genes in the project.</returns>
    <ExportAPI("gene_table")>
    Public Function gene_table(proj As GenBankProject) As GeneTable()
        Return proj.gene_table
    End Function

    ''' <summary>
    ''' Extracts the transcription start site (TSS) upstream region sequences.
    ''' </summary>
    ''' <param name="proj">The GenBank annotation project object.</param>
    ''' <returns>
    ''' An array of <see cref="FastaSeq"/> objects representing the TSS upstream
    ''' region sequences for all genes in the project.
    ''' </returns>
    <ExportAPI("tss_upstream")>
    <RApiReturn(GetType(FastaSeq))>
    Public Function tss_upstream(proj As GenBankProject) As Object
        Return proj _
            .DumpTSSUpstreamFasta _
            .ToArray
    End Function

    ''' <summary>
    ''' Exports the protein sequences of a GenBank project as FASTA data.
    ''' </summary>
    ''' <param name="proj">The GenBank annotation project object.</param>
    ''' <param name="file">A file path or writable stream that receives the protein FASTA data.</param>
    ''' <param name="env">The R# runtime environment object.</param>
    ''' <returns>
    ''' <c>Nothing</c> on success, or an R# error message when the output stream
    ''' cannot be opened.
    ''' </returns>
    <ExportAPI("save_proteins")>
    Public Function save_proteins(proj As GenBankProject, file As Object, Optional env As Environment = Nothing) As Object
        Dim s = SMRUCC.Rsharp.GetFileStream(file, FileAccess.Write, env)

        If s Like GetType(Message) Then
            Return s.TryCast(Of Message)
        End If

        Call proj.DumpProteinFasta(s.TryCast(Of Stream))

        Return Nothing
    End Function

    ''' <summary>
    ''' Gets the enzyme annotation records from a GenBank project.
    ''' </summary>
    ''' <param name="proj">The GenBank annotation project object.</param>
    ''' <returns>
    ''' An array of <see cref="ECNumberAnnotation"/> records, or <c>Nothing</c> when
    ''' the project or its annotation set is empty.
    ''' </returns>
    <ExportAPI("enzyme_table")>
    Public Function enzyme_table(proj As GenBankProject) As ECNumberAnnotation()
        If proj Is Nothing OrElse proj.annotations Is Nothing Then
            Return Nothing
        Else
            Return proj.annotations.ec_numbers.Values.ToArray
        End If
    End Function

    ''' <summary>
    ''' Gets the virulence factor (VF) annotation records from a GenBank project.
    ''' </summary>
    ''' <param name="proj">The GenBank annotation project object.</param>
    ''' <returns>
    ''' An array of <see cref="VFAnnotation"/> records, or <c>Nothing</c> when the
    ''' project or its annotation set is empty.
    ''' </returns>
    <ExportAPI("vf_table")>
    Public Function vf_table(proj As GenBankProject) As VFAnnotation()
        If proj Is Nothing OrElse proj.annotations Is Nothing Then
            Return Nothing
        Else
            Return proj.annotations.vf.ToArray
        End If
    End Function

    ''' <summary>
    ''' Gets the quorum sensing (QS) annotation records from a GenBank project.
    ''' </summary>
    ''' <param name="proj">The GenBank annotation project object.</param>
    ''' <returns>
    ''' An array of <see cref="QSAnnotation"/> records, or <c>Nothing</c> when the
    ''' project or its annotation set is empty.
    ''' </returns>
    <ExportAPI("qs_table")>
    Public Function qs_table(proj As GenBankProject) As QSAnnotation()
        If proj Is Nothing OrElse proj.annotations Is Nothing Then
            Return Nothing
        Else
            Return proj.annotations.qs.SafeQuery.ToArray
        End If
    End Function

    ''' <summary>
    ''' Assigns parsed BLASTP hit collections to an annotation group in the project.
    ''' </summary>
    ''' <param name="blastp_hits">
    ''' A collection or stream of parsed <see cref="HitCollection"/> objects produced
    ''' by DIAMOND BLASTP and grouped by query gene.
    ''' </param>
    ''' <param name="proj">The GenBank annotation project object to update.</param>
    ''' <param name="group">
    ''' The target annotation group. Supported values are <c>ec_number</c>,
    ''' <c>subcellular_location</c>, <c>transcript_factor</c>, <c>ko</c>,
    ''' <c>vf</c>, and <c>qs</c>.
    ''' </param>
    ''' <param name="vfdb">
    ''' Optional virulence factor database records used when <paramref name="group"/>
    ''' is <c>vf</c>.
    ''' </param>
    ''' <param name="qs_metadata">
    ''' Optional QS protein metadata records used when <paramref name="group"/>
    ''' is <c>qs</c>.
    ''' </param>
    ''' <param name="qs_reference">
    ''' Optional QS signal molecule reference records used when <paramref name="group"/>
    ''' is <c>qs</c>.
    ''' </param>
    ''' <param name="domain">
    ''' The organism domain used to filter subcellular localization terms when
    ''' <paramref name="group"/> is <c>subcellular_location</c>. Supported values are
    ''' <c>bacteria</c>, <c>plant</c>, <c>animal</c>, and <c>fungi</c>.
    ''' </param>
    ''' <param name="env">The R# runtime environment object.</param>
    ''' <returns>
    ''' <c>Nothing</c> on success, or an R# error message when the input stream is
    ''' invalid or <paramref name="group"/> is unsupported.
    ''' </returns>
    <ExportAPI("set_blastp_result")>
    Public Function set_blastp_result(<RRawVectorArgument> blastp_hits As Object, proj As GenBankProject, group As String,
                                      <RRawVectorArgument(GetType(VFDBInfo))>
                                      Optional vfdb As Object = Nothing,
                                      <RRawVectorArgument(GetType(QSMetadata))>
                                      Optional qs_metadata As Object = Nothing,
                                      <RRawVectorArgument(GetType(QSReference))>
                                      Optional qs_reference As Object = Nothing,
                                      Optional domain As String = "bacteria",
                                      Optional env As Environment = Nothing) As Object

        Dim pull As PipeIterator(Of HitCollection) = pipeline.Stream(Of HitCollection)(blastp_hits, env)

        If pull.isError Then
            Return pull.getError
        ElseIf proj.annotations Is Nothing Then
            proj.annotations = New AnnotationSet
        End If

        Dim protein_hits As HitCollection() = pull.getData

        Select Case Strings.LCase(group)
            Case "ec_number" : Call proj.SetECNumber(protein_hits)
            Case "subcellular_location" : Call proj.SetSubcellularLocation(protein_hits, If(String.IsNullOrWhiteSpace(domain), "bacteria", domain))
            Case "transcript_factor" : Call proj.SetTranscriptFactors(protein_hits)
            Case "ko" : Call proj.SetKEGG(protein_hits)
            Case "vf"
                Dim pulldata As PipeIterator(Of VFDBInfo) = pipeline.Stream(Of VFDBInfo)(vfdb, env)

                If pulldata.isError Then
                    Return pulldata.getError
                End If

                Call proj.SetVFHits(protein_hits, pulldata _
                         .GroupBy(Function(v) v.VFID) _
                         .ToDictionary(Function(v) v.Key,
                                       Function(vg)
                                           Return vg.First
                                       End Function))
            Case "qs"
                If qs_metadata Is Nothing Then
                    Return RInternal.debug.stop("the QS metadata table is required for annotation group 'qs'", env)
                ElseIf qs_reference Is Nothing Then
                    Return RInternal.debug.stop("the QS signal molecule reference table is required for annotation group 'qs'", env)
                End If

                Dim pullMetadata As PipeIterator(Of QSMetadata) = pipeline.Stream(Of QSMetadata)(qs_metadata, env)
                Dim pullReference As PipeIterator(Of QSReference) = pipeline.Stream(Of QSReference)(qs_reference, env)

                If pullMetadata.isError Then
                    Return pullMetadata.getError
                ElseIf pullReference.isError Then
                    Return pullReference.getError
                End If

                Dim metadataIndex As Dictionary(Of String, QSMetadata) = pullMetadata _
                    .Where(Function(m) Not String.IsNullOrEmpty(m.seq_id)) _
                    .GroupBy(Function(m) m.seq_id, StringComparer.OrdinalIgnoreCase) _
                    .ToDictionary(Function(g) g.Key,
                                  Function(g) g.First,
                                  StringComparer.OrdinalIgnoreCase)
                Dim referenceIndex As Dictionary(Of String, QSReference) = pullReference _
                    .Where(Function(r) Not String.IsNullOrEmpty(r.qs_system)) _
                    .GroupBy(Function(r) r.qs_system, StringComparer.OrdinalIgnoreCase) _
                    .ToDictionary(Function(g) g.Key,
                                  Function(g) g.First,
                                  StringComparer.OrdinalIgnoreCase)

                Call proj.SetQSHits(protein_hits, metadataIndex, referenceIndex)
            Case Else
                Return RInternal.debug.stop($"unknown annotation group of '{group}'", env)
        End Select

        Return Nothing
    End Function

    ''' <summary>
    ''' Stores predicted phenotypic trait results in the project annotation set.
    ''' </summary>
    ''' <param name="proj">The GenBank annotation project object to update.</param>
    ''' <param name="traits">
    ''' A collection or stream of phenotype prediction records (<see cref="ReportJSON"/>).
    ''' </param>
    ''' <param name="env">The R# runtime environment object.</param>
    ''' <returns>
    ''' The updated project object, or an R# error message when the input stream is invalid.
    ''' </returns>
    <ExportAPI("set_traits")>
    Public Function set_traits(proj As GenBankProject, <RRawVectorArgument> traits As Object, Optional env As Environment = Nothing) As Object
        Dim phenotypes As PipeIterator(Of ReportJSON) = pipeline.Stream(Of ReportJSON)(traits, env)

        If phenotypes.isError Then
            Return phenotypes.getError
        ElseIf proj.annotations Is Nothing Then
            proj.annotations = New AnnotationSet
        End If

        proj.annotations.traits = phenotypes.getData

        Return proj
    End Function

    ''' <summary>
    ''' Stores transcription factor binding site (TFBS) motif scan matches in the project.
    ''' </summary>
    ''' <param name="proj">The GenBank annotation project object to update.</param>
    ''' <param name="tfbs">
    ''' A collection or stream of <see cref="MotifMatch"/> records grouped by motif title.
    ''' </param>
    ''' <param name="env">The R# runtime environment object.</param>
    ''' <returns>
    ''' The updated project object, or an R# error message when the input stream is invalid.
    ''' </returns>
    <ExportAPI("set_tfbs")>
    Public Function set_tfbs(proj As GenBankProject, <RRawVectorArgument> tfbs As Object, Optional env As Environment = Nothing) As Object
        Dim pull As pipeline = pipeline.TryCreatePipeline(Of MotifMatch)(tfbs, env)

        If pull.isError Then
            Return pull.getError
        ElseIf proj.annotations Is Nothing Then
            proj.annotations = New AnnotationSet
        End If

        proj.annotations.tfbs_hits = pull _
            .populates(Of MotifMatch)(env) _
            .GroupBy(Function(m) m.title) _
            .ToDictionary(Function(m) m.Key,
                          Function(m)
                              Return m.ToArray
                          End Function)

        Return proj
    End Function

    ''' <summary>
    ''' Opens a local reference data repository used to build virtual cell models.
    ''' </summary>
    ''' <param name="dir">
    ''' The directory containing the cached metabolic network and compound data.
    ''' </param>
    ''' <param name="enzyme_fuzzy">
    ''' Enables fuzzy EC number matching in reaction lookups when <c>True</c>.
    ''' </param>
    ''' <returns>A configured <see cref="DataRepository"/> instance.</returns>
    <ExportAPI("open_datapool")>
    Public Function open_datapool(dir As String, Optional enzyme_fuzzy As Boolean = False) As DataRepository
        Return New DataRepository(dir).SetOptions(New QueryOptions With {.EnzymeFuzzyMatch = enzyme_fuzzy, .EnzymeMaxFuzzyLevel = 4})
    End Function

    ''' <summary>
    ''' Attaches processed KEGG pathway and reaction data to the reference data repository.
    ''' </summary>
    ''' <param name="repo">The target reference data repository.</param>
    ''' <param name="maps">A collection or stream of KEGG pathway map objects.</param>
    ''' <param name="reactions">A collection or stream of KEGG reaction objects.</param>
    ''' <param name="env">The R# runtime environment object.</param>
    ''' <returns>
    ''' The repository with pathway data attached, or an R# error message when the
    ''' input stream is invalid.
    ''' </returns>
    ''' <remarks>
    ''' Generic pathway maps (map01100, map01110, and map01120) are filtered out before
    ''' the KEGG pathway data is converted into GPR association reference pathways.
    ''' </remarks>
    <ExportAPI("set_kegg_pathways")>
    Public Function set_kegg_pathways(repo As DataRepository,
                                      <RRawVectorArgument(GetType(Map))> maps As Object,
                                      <RRawVectorArgument(GetType(Reaction))> reactions As Object,
                                      Optional env As Environment = Nothing) As Object

        Dim pullMaps As PipeIterator(Of Map) = pipeline.Stream(Of Map)(maps, env)
        Dim pullReactions As PipeIterator(Of Reaction) = pipeline.Stream(Of Reaction)(reactions, env)

        If pullMaps.isError Then
            Return pullMaps.getError
        ElseIf pullReactions.isError Then
            Return pullReactions.getError
        End If

        Static filterMaps As Index(Of String) = {
            "map01100",  ' Metabolic pathways
            "map01110",  ' Biosynthesis of secondary metabolites
            "map01120"   ' Microbial metabolism in diverse environments
        }

        Dim cleanMaps As IEnumerable(Of Map) = From map As Map
                                               In pullMaps
                                               Where Not map.EntryId Like filterMaps

        Return repo.SetPathwayData(GPRLink.Pathway.FromKEGGPathways(pathways:=cleanMaps, reactions:=pullReactions))
    End Function
End Module
