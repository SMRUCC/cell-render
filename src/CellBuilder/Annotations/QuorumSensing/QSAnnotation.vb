Imports System.Runtime.CompilerServices
Imports Microsoft.VisualBasic.Linq
Imports SMRUCC.genomics.Interops.NCBI.Extensions.Tasks.Models

''' <summary>
''' Quorum sensing (QS) annotation result for a query protein.
''' </summary>
Public Class QSAnnotation

    Public Property query_id As String
    Public Property qs_id As String
    Public Property entry_name As String
    Public Property protein_name As String
    Public Property qs_system As String
    Public Property signal_class As String
    Public Property signal_molecule As String
    Public Property protein_role As String
    Public Property component As String
    Public Property score As Double
    Public Property supports As String()
    Public Property top As String

    Private Class QSHitRecord
        Public Property hit As Hit
        Public Property metadata As QSMetadata
        Public Property seq_id As String
        Public Property qs_system As String

        Public ReadOnly Property score As Double
            Get
                Return (hit.score + 1) * (hit.identities + 1)
            End Get
        End Property
    End Class

    Private Class QSSystemGroup
        Public Property qs_system As String
        Public Property top As QSHitRecord
        Public Property records As QSHitRecord()
        Public Property score As Double
    End Class

    ''' <summary>
    ''' Create the best quorum sensing annotation record for a query protein.
    ''' </summary>
    ''' <param name="blastp">The DIAMOND BLASTP hit collection of query protein.</param>
    ''' <param name="metadata">The QS protein metadata table indexed by <see cref="QSMetadata.seq_id"/>.</param>
    ''' <param name="reference">The QS signal molecule reference table indexed by <see cref="QSReference.qs_system"/>.</param>
    Public Shared Function Create(blastp As HitCollection,
                                  metadata As Dictionary(Of String, QSMetadata),
                                  reference As Dictionary(Of String, QSReference)) As QSAnnotation
        If blastp Is Nothing Then
            Return Nothing
        End If

        Dim records As QSHitRecord() = blastp _
            .SafeQuery _
            .Select(Function(hit) ParseHit(hit, metadata)) _
            .Where(Function(record) Not record Is Nothing) _
            .ToArray

        If records.Length = 0 Then
            Return Nothing
        End If

        Dim group As QSSystemGroup = records _
            .GroupBy(Function(record) record.qs_system, StringComparer.OrdinalIgnoreCase) _
            .Select(Function(g)
                        Dim ordered As QSHitRecord() = g _
                            .OrderByDescending(Function(record) record.score) _
                            .ToArray

                        Return New QSSystemGroup With {
                            .qs_system = g.Key,
                            .top = ordered.First,
                            .records = ordered,
                            .score = ordered.Sum(Function(record) record.score)
                        }
                    End Function) _
            .OrderByDescending(Function(g) g.score) _
            .First

        Dim topRecord As QSHitRecord = group.top
        Dim md As QSMetadata = topRecord.metadata
        Dim qsRef As QSReference = Nothing

        If reference IsNot Nothing Then
            Call reference.TryGetValue(group.qs_system, qsRef)
        End If

        Dim signalClass As String = If(qsRef?.signal_molecule_class, md?.signal_molecule)
        Dim signalMolecule As String = If(qsRef?.representative_molecule, md?.signal_representative)

        Return New QSAnnotation With {
            .query_id = blastp.QueryName,
            .qs_id = topRecord.seq_id,
            .entry_name = md?.entry_name,
            .protein_name = md?.protein_name,
            .qs_system = group.qs_system,
            .signal_class = signalClass,
            .signal_molecule = signalMolecule,
            .protein_role = md?.protein_role,
            .component = md?.component,
            .score = group.score,
            .supports = group.records _
                .Select(Function(record) record.seq_id) _
                .Distinct(StringComparer.OrdinalIgnoreCase) _
                .ToArray,
            .top = topRecord.hit.hitName
        }
    End Function

    Private Shared Function ParseHit(hit As Hit, metadata As Dictionary(Of String, QSMetadata)) As QSHitRecord
        If hit Is Nothing OrElse String.IsNullOrEmpty(hit.hitName) Then
            Return Nothing
        End If

        Dim tokens As String() = hit.hitName.Split("|"c)
        Dim seqId As String = tokens(0).Trim
        Dim md As QSMetadata = Nothing

        If metadata IsNot Nothing Then
            Call metadata.TryGetValue(seqId, md)
        End If

        Dim qsSystem As String = If(md?.qs_system, If(tokens.Length > 1, tokens(1).Trim, ""))

        If String.IsNullOrEmpty(qsSystem) Then
            Return Nothing
        End If

        Return New QSHitRecord With {
            .hit = hit,
            .metadata = md,
            .seq_id = seqId,
            .qs_system = qsSystem.Trim
        }
    End Function

End Class
