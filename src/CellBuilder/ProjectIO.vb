Imports System.IO
Imports System.Runtime.CompilerServices
Imports Microsoft.VisualBasic.ApplicationServices
Imports Microsoft.VisualBasic.ApplicationServices.Zip
Imports Microsoft.VisualBasic.ComponentModel.Collection
Imports Microsoft.VisualBasic.Linq
Imports Microsoft.VisualBasic.Serialization.JSON
Imports SMRUCC.genomics.Analysis.Metagenome.MetaFunction.VFDB
Imports SMRUCC.genomics.Analysis.metaTraits.Traitar
Imports SMRUCC.genomics.Analysis.SequenceTools.SequencePatterns
Imports SMRUCC.genomics.ComponentModel.Annotation
Imports SMRUCC.genomics.Interops.NCBI.Extensions.LocalBLAST.Application.BBH
Imports SMRUCC.genomics.Interops.NCBI.Extensions.Pipeline
Imports SMRUCC.genomics.Interops.NCBI.Extensions.Tasks.Models
Imports SMRUCC.genomics.Metagenomics
Imports SMRUCC.genomics.Model.OperonMapper
Imports SMRUCC.genomics.SequenceModel.FASTA

Public Module ProjectIO

    Public Function Load(filepath As String) As GenBankProject
        Using s As Stream = filepath.Open(FileMode.Open, doClear:=False, [readOnly]:=True)
            Return Load(s)
        End Using
    End Function

    <Extension>
    Private Function LoadHitCollection(zip As ZipStream, file As String) As IEnumerable(Of HitCollection)
        Return loadJSONL(Of HitCollection)(zip, file)
    End Function

    <Extension>
    Private Iterator Function loadJSONL(Of T)(zip As ZipStream, file As String) As IEnumerable(Of T)
        Dim lines As IEnumerable(Of String) = zip.ReadLines(file)

        If lines Is Nothing Then
            Return
        Else
            Dim hit As T

            For Each line As String In lines
                If Not line.StringEmpty(, True) Then
                    hit = line.LoadJSON(Of T)(throwEx:=False)

                    If Not hit Is Nothing Then
                        Yield hit
                    End If
                End If
            Next
        End If
    End Function

    <Extension>
    Private Function readFasta(zip As ZipStream, file As String) As Dictionary(Of String, String)
        Dim fasta As FastaSeq() = FastaFile.DocParser(zip.ReadLines(file)).ToArray
        Dim seq_index As Dictionary(Of String, String) = fasta _
            .ToDictionary(Function(a) a.Title,
                          Function(a)
                              Return a.SequenceData
                          End Function)

        Return seq_index
    End Function

    Public Function Load(s As Stream) As GenBankProject
        Using zip As New ZipStream(s, is_readonly:=True)
            Return ParseZip(zip)
        End Using
    End Function

    <Extension>
    Private Function readObjects(Of T)(zip As ZipStream, file As String) As IEnumerable(Of T)
        Return zip.loadJSONL(Of T)(file)
    End Function

    Public Function ParseZip(zip As ZipStream) As GenBankProject
        Dim source_json As String = zip.ReadAllText("/source.json")
        Dim source_nt As Dictionary(Of String, Integer) = zip.ReadAllText("/source.txt").LoadJSON(Of Dictionary(Of String, Integer))(throwEx:=False)
        Dim gaps_filling As Dictionary(Of String, String()) = zip.ReadAllText("/gaps_filling.json").LoadJSON(Of Dictionary(Of String, String()))(throwEx:=False)
        Dim nucl_fasta As Dictionary(Of String, String) = zip.readFasta("/genes.txt")
        Dim prot_fasta As Dictionary(Of String, String) = zip.readFasta("/proteins.txt")
        Dim tss_fasta As Dictionary(Of String, String) = zip.readFasta("/tss_upstream.txt")
        Dim genes As GeneTable() = zip.ReadLines("/genes.jsonl") _
            .SafeQuery _
            .Select(Function(line) line.LoadJSON(Of GeneTable)(throwEx:=False)) _
            .Where(Function(line) Not line Is Nothing) _
            .ToArray

        Dim enzyme_hits As HitCollection() = zip.LoadHitCollection("/localblast/enzyme_hits.jsonl").ToArray
        Dim operon_hits As HitCollection() = zip.LoadHitCollection("/localblast/operon_hits.jsonl").ToArray
        Dim tf_hits As HitCollection() = zip.LoadHitCollection("/localblast/tf_hits.jsonl").ToArray
        Dim transport_blast As HitCollection() = zip.LoadHitCollection("/localblast/transporter.jsonl").ToArray
        Dim ko_blast As HitCollection() = zip.LoadHitCollection("/localblast/ko_blast.jsonl").ToArray
        Dim vf_blast As HitCollection() = zip.LoadHitCollection("/localblast/vf_blast.jsonl").ToArray
        Dim qs_blast As HitCollection() = zip.LoadHitCollection("/localblast/qs_blast.jsonl").ToArray
        Dim traits As ReportJSON() = zip.loadJSONL(Of ReportJSON)("/traits.jsonl").ToArray

        Dim operons As AnnotatedOperon() = zip.readObjects(Of AnnotatedOperon)("/localblast/operons.jsonl").ToArray
        Dim ec_numbers As Dictionary(Of String, ECNumberAnnotation) = zip.readObjects(Of ECNumberAnnotation)("/localblast/ec_numbers.jsonl").ToDictionary(Function(e) e.gene_id)
        Dim tfbs As MotifMatch() = zip.readObjects(Of MotifMatch)("/tfbs.jsonl").ToArray
        Dim tfset As BestHit() = zip.readObjects(Of BestHit)("/localblast/transcript_factors.jsonl").ToArray
        Dim membranes As RankTerm() = zip.readObjects(Of RankTerm)("/localblast/membrane_factors.jsonl").ToArray
        Dim ko As RankTerm() = zip.readObjects(Of RankTerm)("/localblast/ko.jsonl").ToArray
        Dim vf As VFAnnotation() = zip.readObjects(Of VFAnnotation)("/localblast/vf.jsonl").ToArray
        Dim qs As QSAnnotation() = zip.readObjects(Of QSAnnotation)("/localblast/qs.jsonl").ToArray

        Dim tfbs_groups = tfbs _
            .Where(Function(a) Not a.title Is Nothing) _
            .GroupBy(Function(a) a.title) _
            .ToDictionary(Function(a) a.Key,
                            Function(a)
                                Return a.ToArray
                            End Function)

        Dim annos As New AnnotationSet With {
            .enzyme_hits = enzyme_hits,
            .ec_numbers = ec_numbers,
            .operon_hits = operon_hits,
            .operons = operons,
            .tfbs_hits = tfbs_groups,
            .tf_hits = tf_hits,
            .transcript_factors = tfset,
            .transporter = transport_blast,
            .membrane_proteins = membranes,
            .traits = traits,
            .ko = ko,
            .ko_hits = ko_blast,
            .vf = vf,
            .vf_hits = vf_blast,
            .qs = qs,
            .qs_hits = qs_blast
        }

        Return New GenBankProject With {
            .nt = source_nt,
            .taxonomy = source_json.LoadJSON(Of Taxonomy)(throwEx:=False),
            .gene_table = genes,
            .genes = nucl_fasta,
            .proteins = prot_fasta,
            .tss_upstream = tss_fasta,
            .annotations = annos,
            .gaps_filling = gaps_filling
        }
    End Function

    <Extension>
    Public Function SaveZip(proj As GenBankProject, s As Stream) As Boolean
        Using zip As New ZipStream(s)
            Return SaveFs(proj, fs:=zip)
        End Using
    End Function

    Public Function SaveFs(proj As GenBankProject, fs As IFileSystemEnvironment) As Boolean
        Dim annos As AnnotationSet = If(proj.annotations, New AnnotationSet)

        Call fs.WriteText(proj.taxonomy.GetJson, "/source.json")
        Call fs.WriteText(proj.nt.GetJson, "/source.txt")
        Call fs.WriteText(If(proj.gaps_filling, New Dictionary(Of String, String())).GetJson, "/gaps_filling.json")

        Call proj.DumpGeneFasta(fs.OpenFile("/genes.txt", access:=FileAccess.Write))
        Call proj.DumpProteinFasta(fs.OpenFile("/proteins.txt", access:=FileAccess.Write))
        Call proj.DumpTSSUpstreamFasta(fs.OpenFile("/tss_upstream.txt", access:=FileAccess.Write))

        Call fs.WriteLines(proj.gene_table.SafeQuery.Select(Function(a) a.GetJson), "/genes.jsonl")
        Call fs.WriteLines(annos.enzyme_hits.SafeQuery.Select(Function(q) q.GetJson), "/localblast/enzyme_hits.jsonl")
        Call fs.WriteLines(annos.operon_hits.SafeQuery.Select(Function(q) q.GetJson), "/localblast/operon_hits.jsonl")
        Call fs.WriteLines(annos.tf_hits.SafeQuery.Select(Function(q) q.GetJson), "/localblast/tf_hits.jsonl")
        Call fs.WriteLines(annos.ko_hits.SafeQuery.Select(Function(q) q.GetJson), "/localblast/ko_blast.jsonl")
        Call fs.WriteLines(annos.vf_hits.SafeQuery.Select(Function(q) q.GetJson), "/localblast/vf_blast.jsonl")
        Call fs.WriteLines(annos.qs_hits.SafeQuery.Select(Function(q) q.GetJson), "/localblast/qs_blast.jsonl")

        Call fs.WriteLines(annos.ec_numbers.SafeQuery.Select(Function(e) e.Value.GetJson), "/localblast/ec_numbers.jsonl")
        Call fs.WriteLines(annos.transcript_factors.SafeQuery.Select(Function(e) e.GetJson), "/localblast/transcript_factors.jsonl")
        Call fs.WriteLines(annos.operons.SafeQuery.Select(Function(e) e.GetJson), "/localblast/operons.jsonl")
        Call fs.WriteLines(annos.tfbs_hits.SafeQuery.Values.IteratesALL.Select(Function(e) e.GetJson), "/tfbs.jsonl")
        Call fs.WriteLines(annos.traits.SafeQuery.Select(Function(r) r.GetJson), "/traits.jsonl")

        Call fs.WriteLines(annos.transporter.SafeQuery.Select(Function(e) e.GetJson), "/localblast/transporter.jsonl")
        Call fs.WriteLines(annos.membrane_proteins.SafeQuery.Select(Function(e) e.GetJson), "/localblast/membrane_factors.jsonl")
        Call fs.WriteLines(annos.ko.SafeQuery.Select(Function(e) e.GetJson), "/localblast/ko.jsonl")
        Call fs.WriteLines(annos.vf.SafeQuery.Select(Function(e) e.GetJson), "/localblast/vf.jsonl")
        Call fs.WriteLines(annos.qs.SafeQuery.Select(Function(e) e.GetJson), "/localblast/qs.jsonl")

        Return True
    End Function

    <Extension>
    Public Sub SaveZip(proj As GenBankProject, filepath As String)
        Call SaveZip(proj, filepath.Open(FileMode.OpenOrCreate, doClear:=True, [readOnly]:=False))
    End Sub
End Module
