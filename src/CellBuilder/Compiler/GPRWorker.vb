Imports System.Threading
Imports Microsoft.VisualBasic.ApplicationServices.Terminal.ProgressBar.Tqdm
Imports Microsoft.VisualBasic.ComponentModel.Collection
Imports Microsoft.VisualBasic.Language
Imports Microsoft.VisualBasic.Linq
Imports Microsoft.VisualBasic.Math.Scripting.MathExpression
Imports Microsoft.VisualBasic.MIME.application.json
Imports Microsoft.VisualBasic.Scripting.Expressions
Imports Microsoft.VisualBasic.Text.Xml.Models
Imports SMRUCC.genomics.ComponentModel.Annotation
Imports SMRUCC.genomics.GCModeller.Assembly.GCMarkupLanguage
Imports SMRUCC.genomics.GCModeller.Assembly.GCMarkupLanguage.v2
Imports SMRUCC.genomics.GCModeller.CompilerServices
Imports SMRUCC.genomics.GCModeller.CompilerServices.GPRLink
Imports SMRUCC.genomics.GCModeller.ModellingEngine.Dynamics.Kinetics
Imports SMRUCC.genomics.GCModeller.ModellingEngine.Model
Imports SMRUCC.genomics.Interops.NCBI.Extensions.Pipeline

''' <summary>
''' Optional configuration for the gene-protein-reaction association module.
''' </summary>
Public Class GPRAssociationOptions

    ''' <summary>
    ''' Whether the MetabolicAssociator evidence pipeline is applied during model compilation.
    ''' </summary>
    Public Property Enabled As Boolean = False
    ''' <summary>
    ''' Scoring parameters shared with the potential operon prediction.
    ''' </summary>
    Public Property Parameters As GPRParameters = New GPRParameters()

End Class

Public Class GPRWorker

    ReadOnly worker As MetabolicAssociator
    ReadOnly gprOptions As GPRAssociationOptions
    ReadOnly proj As GenBankProject
    ReadOnly registry As IDataRegistry
    ReadOnly geneIndex As Dictionary(Of String, GeneTable)
    ReadOnly kinetics As EnzymeKineticsPredictor
    Dim predictedCatalysis As Integer = 0
    Dim unpredictedCatalysis As Integer = 0

    Public Property enzyme_cutoff As Double = 450
    Public ReadOnly Property PredictedCatalysisCount As Integer
        Get
            Return predictedCatalysis
        End Get
    End Property

    Sub New(proj As GenBankProject, registry As IDataRegistry,
            Optional kineticsOptions As KineticsPredictionOptions = Nothing,
            Optional gprOptions As GPRAssociationOptions = Nothing)
        Me.proj = proj
        Me.registry = registry
        Me.gprOptions = If(gprOptions, New GPRAssociationOptions())

        If Me.gprOptions.Enabled Then
            Dim pathways As GPRLink.Pathway() = registry.GetPathways.Select(Function(m) New GPRLink.Pathway(m)).ToArray

            Call "make GPR assignment linker!".info

            Me.worker = New MetabolicAssociator(Me.gprOptions.Parameters, proj.gene_table, pathways)
        Else
            Call "GPR association module is disabled; use EC based reaction links only".debug
        End If
        Me.geneIndex = proj.gene_table _
            .GroupBy(Function(a) a.locus_id) _
            .ToDictionary(Function(a) a.Key,
                          Function(a)
                              Return a.First
                          End Function)

        If kineticsOptions IsNot Nothing AndAlso kineticsOptions.Enabled Then
            Me.kinetics = New EnzymeKineticsPredictor(kineticsOptions)
        End If
    End Sub

    Private Iterator Function BuildLaws(reaction As WebJSON.Reaction, enzyme As ECNumberAnnotation,
                                        modelProteinId As String, sequence As String) As IEnumerable(Of Catalysis)
        For Each law As WebJSON.LawData In reaction.law.SafeQuery
            Dim pars As String() = law.params.Keys.ToArray
            Dim args As KineticsParameter() = law.params _
                .Select(Function(a)
                            Return CreateParameter(a, modelProteinId)
                        End Function) _
                .ToArray

            Dim characters As String = law.character
            Dim source As String = "biocad_registry"
            Dim kmMissing As Boolean = False
            Dim kcatMissing As Boolean = False

            If lawNeedsPrediction(law.params, kmMissing, kcatMissing) Then
                Dim prediction As KineticsPredictionResult = Nothing

                If kinetics IsNot Nothing AndAlso Not String.IsNullOrWhiteSpace(sequence) Then
                    Dim smiles As String = resolveSubstrateSmiles(reaction, law)
                    If Not String.IsNullOrWhiteSpace(smiles) Then
                        prediction = kinetics.Predict(sequence, smiles)
                    End If
                End If

                If prediction IsNot Nothing AndAlso applyPrediction(args, prediction, kcatMissing, kmMissing) Then
                    characters = (New EnzymeCharacteristics()).ToBase64String()
                    source = kinetics.SourceName
                    Call Interlocked.Increment(predictedCatalysis)
                ElseIf kinetics IsNot Nothing Then
                    Call Interlocked.Increment(unpredictedCatalysis)
                End If
            End If

            Yield New Catalysis With {
                .reaction = reaction.guid,
                .characters = characters,
                .formula = New FunctionElement With {
                    .lambda = law.lambda,
                    .name = enzyme.EC,
                    .parameters = pars
                },
                .parameter = args,
                .source = source
            }
        Next
    End Function

    Private Shared Function tryGetKineticValue(params As Dictionary(Of String, String), name As String, ByRef value As Double) As Boolean
        value = 0
        If params Is Nothing OrElse Not params.ContainsKey(name) Then Return False
        Dim text As String = params(name)
        If String.IsNullOrWhiteSpace(text) Then Return False
        If Not Double.TryParse(text.Trim(), Globalization.NumberStyles.Float, Globalization.CultureInfo.InvariantCulture, value) Then Return False
        Return Not Double.IsNaN(value) AndAlso Not Double.IsInfinity(value)
    End Function

    Private Shared Function lawNeedsPrediction(params As Dictionary(Of String, String), ByRef kmMissing As Boolean, ByRef kcatMissing As Boolean) As Boolean
        kmMissing = False
        kcatMissing = False
        If params Is Nothing OrElse params.Count = 0 Then Return False

        Dim kmValue As Double = 0, vmaxValue As Double = 0, kcatValue As Double = 0
        Dim hasKm As Boolean = params.ContainsKey("Km")
        Dim hasVmax As Boolean = params.ContainsKey("Vmax")
        Dim hasKcat As Boolean = params.ContainsKey("kcat")
        Dim kmValid As Boolean = tryGetKineticValue(params, "Km", kmValue)
        Dim vmaxValid As Boolean = tryGetKineticValue(params, "Vmax", vmaxValue)
        Dim kcatValid As Boolean = tryGetKineticValue(params, "kcat", kcatValue)

        ' the local BioCAD cache uses Km=1 and Vmax=100 as placeholders for unknown catalytic parameters
        If hasKm AndAlso hasVmax AndAlso kmValid AndAlso vmaxValid AndAlso
           Not hasKcat AndAlso Math.Abs(kmValue - 1.0) < 0.000001 AndAlso Math.Abs(vmaxValue - 100.0) < 0.000001 Then
            kmMissing = True
            kcatMissing = True
            Return True
        End If

        If hasKm AndAlso (Not kmValid OrElse kmValue <= 0) Then kmMissing = True
        If hasVmax AndAlso (Not vmaxValid OrElse vmaxValue <= 0) Then kcatMissing = True
        If hasKcat AndAlso (Not kcatValid OrElse kcatValue <= 0) Then kcatMissing = True
        Return kmMissing OrElse kcatMissing
    End Function

    Private Shared Function applyPrediction(args As KineticsParameter(), prediction As KineticsPredictionResult,
                                           kcatMissing As Boolean, kmMissing As Boolean) As Boolean
        Dim updated As Boolean = False
        For Each p As KineticsParameter In args.SafeQuery
            Select Case If(p.name, "").Trim().ToLowerInvariant()
                Case "km"
                    If kmMissing Then
                        p.value = prediction.Km
                        updated = True
                    End If
                Case "vmax", "kcat"
                    If kcatMissing Then
                        p.value = prediction.Kcat
                        updated = True
                    End If
                Case "kcat_km", "kcatkm", "kcat_over_km", "kcat/km"
                    If kcatMissing OrElse kmMissing Then
                        p.value = prediction.Kcat / prediction.Km
                        updated = True
                    End If
            End Select
        Next
        Return updated
    End Function

    Private Function resolveProteinSequence(gene_id As String) As String
        If proj.proteins.IsNullOrEmpty OrElse String.IsNullOrWhiteSpace(gene_id) Then Return Nothing

        Dim sequence As String = Nothing
        If proj.proteins.TryGetValue(gene_id, sequence) AndAlso Not String.IsNullOrWhiteSpace(sequence) Then
            Return sequence
        End If

        Dim gene As GeneTable = Nothing
        If geneIndex IsNot Nothing AndAlso geneIndex.TryGetValue(gene_id, gene) AndAlso gene IsNot Nothing Then
            Dim keys As New List(Of String)
            If Not String.IsNullOrWhiteSpace(gene.locus_id) Then
                Call keys.Add(gene.locus_id)
                Call keys.Add(gene.locus_id & "_translate")
            End If
            If Not String.IsNullOrWhiteSpace(gene.ProteinId) Then
                Call keys.Add(gene.ProteinId)
                Call keys.Add(gene.ProteinId & "_translate")
            End If
            For Each key As String In keys
                If proj.proteins.TryGetValue(key, sequence) AndAlso Not String.IsNullOrWhiteSpace(sequence) Then
                    Return sequence
                End If
            Next
        End If

        Return Nothing
    End Function

    Private Function resolveSubstrateSmiles(reaction As WebJSON.Reaction, law As WebJSON.LawData) As String
        Dim candidates As New List(Of String)

        If law.metabolite_id IsNot Nothing Then
            Call candidates.AddRange(law.metabolite_id.Where(Function(id) Not String.IsNullOrWhiteSpace(id)))
        End If
        If law.params IsNot Nothing Then
            For Each value As String In law.params.Values
                If Not String.IsNullOrWhiteSpace(value) AndAlso value.IndexOf("BioCAD", StringComparison.OrdinalIgnoreCase) >= 0 Then
                    Call candidates.Add(value)
                End If
            Next
        End If
        If reaction IsNot Nothing AndAlso reaction.left IsNot Nothing Then
            For Each substrate As WebJSON.Substrate In reaction.left
                If substrate.molecule_id > 0 Then Call candidates.Add(substrate.molecule_id.ToString())
            Next
        End If

        For Each raw As String In candidates
            Dim id As UInteger = 0
            Dim digits As String = New String(raw.Where(Function(c) Char.IsDigit(c)).ToArray())
            If UInteger.TryParse(digits, id) Then
                Dim molecule As WebJSON.Molecule = registry.GetMoleculeDataByID(id)
                If molecule IsNot Nothing AndAlso Not String.IsNullOrWhiteSpace(molecule.smiles) Then
                    Return molecule.smiles.Trim()
                End If
            End If
        Next

        Return Nothing
    End Function

    Private Function FormatCompoundId(id As UInteger) As String
        Dim fullid As String = "BioCAD" & id.ToString.PadLeft(11, "0"c)
        Dim model As WebJSON.Molecule = registry.GetMoleculeDataByID(id)

        Return If(model.symbol.StringEmpty, fullid, model.symbol)
    End Function

    Private Function CreateParameter(a As KeyValuePair(Of String, String), modelProteinId As String) As KineticsParameter
        If a.Value.IsNumeric Then
            Return New KineticsParameter With {
                .name = a.Key,
                .value = Val(a.Value),
                .isModifier = False
            }
        ElseIf a.Value.StartsWith("ENZ_") Then
            Return New KineticsParameter With {
                .name = a.Key,
                .value = 0,
                .isModifier = False,
                .target = modelProteinId
            }
        ElseIf a.Value.IsPattern("BioCAD\d+") Then
            Dim m As String = FormatCompoundId(UInteger.Parse(a.Value.Match("\d+")))
            Dim k As New KineticsParameter With {
                .name = a.Key,
                .value = 0,
                .isModifier = False,
                .target = m
            }

            Return k
        Else
            Return New KineticsParameter With {
                .name = a.Key,
                .value = 0,
                .isModifier = False,
                .target = a.Value
            }
        End If
    End Function

    Private Function LinkEnzyme(enzyme As ECNumberAnnotation,
                                missing_enzyme As List(Of String),
                                transporter As Dictionary(Of String, RankTerm),
                                membraneTransport As List(Of (ECNumberAnnotation, String, String())),
                                network As Dictionary(Of String, WebJSON.Reaction),
                                ec_numbers As Dictionary(Of String, List(Of String)),
                                Optional scores As Dictionary(Of String, GeneAssociation) = Nothing) As v2.Enzyme

        Dim ec_number As String = enzyme.EC
        Dim list = registry.GetAssociatedReactions(enzyme, simple:=False)

        If scores IsNot Nothing Then
            Dim association As GeneAssociation = Nothing

            If scores.TryGetValue(enzyme.gene_id, association) Then
                Dim gpr_set As Index(Of String) = association.Reactions.Values _
                    .Where(Function(r) Not r.Unmapped AndAlso Not String.IsNullOrEmpty(r.Id)) _
                    .Select(Function(r) r.Id) _
                    .ToArray

                ' 只有在 GPR 算法确实给出关联结果时才收紧候选反应集合；
                ' 没有关联结果的基因继续沿用 EC 直接匹配，避免因证据缺失而丢掉整个酶模型。
                If gpr_set.Count > 0 Then
                    list = list _
                        .Where(Function(r) r.Key Like gpr_set OrElse
                                           r.Value.db_xrefs.SafeQuery.Any(Function(id) id Like gpr_set)) _
                        .ToDictionary(Function(r) r.Key, Function(r) r.Value)
                End If
            End If
        End If

        If list.IsNullOrEmpty Then
            Call missing_enzyme.Add(ec_number)
            Return Nothing
        Else
            ' list = list _
            '    .Where(Function(r)
            '               Return r.Value.db_xrefs.Any(Function(id) id Like GPR_set)
            '           End Function) _
            '    .ToDictionary

            If list.IsNullOrEmpty Then
                Call missing_enzyme.Add(ec_number)
                Return Nothing
            End If
        End If

        Dim gene As GeneTable = geneIndex(enzyme.gene_id)
        Dim translate_id As String = If(gene.ProteinId, gene.locus_id & "_translate")
        Dim modelProteinId As String = "Protein[" & translate_id & "]"
        Dim sequence As String = resolveProteinSequence(enzyme.gene_id)
        Dim model As New Enzyme With {
            .ECNumber = enzyme.EC,
            .proteinID = modelProteinId,
            .catalysis = list.Values _
                 .Select(Function(reaction)
                             ' use its EC number for build kinetics law; missing database parameters are predicted by kcatlight/catapro
                             Return BuildLaws(reaction, enzyme, modelProteinId, sequence)
                         End Function) _
                 .IteratesALL _
                 .GroupBy(Function(a) a.GetJson.MD5) _
                 .Select(Function(a) a.First) _
                 .ToArray
        }

        If transporter.ContainsKey(gene.locus_id) Then
            Call membraneTransport.Add((enzyme, transporter(gene.locus_id).term, list.Keys.ToArray))
        End If

        Call network.AddRange(From r
                              In list
                              Where r.Value.left _
                                  .JoinIterates(r.Value.right) _
                                  .All(Function(a) a.molecule_id > 0), replaceDuplicated:=True)

        For Each guid As String In list.Keys
            If Not ec_numbers.ContainsKey(guid) Then
                Call ec_numbers.Add(guid, New List(Of String))
            End If

            ec_numbers(guid).Add(ec_number)
        Next

        Return model
    End Function

    Public Function CreateMetabolismNetwork(genes As Dictionary(Of String, gene)) As MetabolismStructure
        Dim scores As Dictionary(Of String, GeneAssociation) = Nothing

        If worker IsNot Nothing Then
            scores = worker.AssociateGenesToReactions() _
                .Where(Function(a) a IsNot Nothing AndAlso a.Reactions.Count > 0) _
                .ToDictionary(Function(a) a.GeneId, Function(a) a)

            Call $"GPR association module enabled: {scores.Count} genes linked to {scores.Values.Sum(Function(a) a.Reactions.Count)} reactions".info
        Else
            Call "GPR association module is disabled; use EC based reaction links only".debug
        End If

        Dim annoSet As AnnotationSet = proj.annotations
        Dim enzymes As Dictionary(Of String, ECNumberAnnotation) = annoSet.ec_numbers
        Dim network As New Dictionary(Of String, WebJSON.Reaction)
        Dim ec_numbers As New Dictionary(Of String, List(Of String))
        Dim enzymeModels As New List(Of Enzyme)

        Static membranes As Index(Of String) = {"Cell_inner_membrane", "Cell_membrane", "Cell_outer_membrane"}

        Dim membraneTransport As New List(Of (ECNumberAnnotation, String, String()))
        Dim transporter As Dictionary(Of String, RankTerm) = Compiler.ProteinLocations(
            From prot As RankTerm
            In annoSet.membrane_proteins
            Where prot.term Like membranes
        )

        Call $"processing of {enzymes.Count} enzyme annotations".debug

        Dim missing_enzyme As New List(Of String)
        Dim model As Value(Of v2.Enzyme) = Value(Of v2.Enzyme).Default
        Dim bar As ProgressBar = Nothing

        For Each enzyme As ECNumberAnnotation In TqdmWrapper.WrapIterator(From e As ECNumberAnnotation
                                                                          In enzymes.Values
                                                                          Where e.Score > enzyme_cutoff, bar:=bar)
            Call bar.SetLabel(enzyme.ToString)

            If (model = LinkEnzyme(enzyme, missing_enzyme, transporter, membraneTransport, network, ec_numbers, scores)) IsNot Nothing Then
                Call enzymeModels.Add(model)
            End If
        Next

        If Not proj.gaps_filling.IsNullOrEmpty Then
            Call "make metabolic enzyme gap filling".debug

            For Each gap_fill In TqdmWrapper.Wrap(proj.gaps_filling, bar:=bar)
                Call bar.SetLabel(gap_fill.Key & " " & gap_fill.Value.GetJson)

                For Each ec_number As String In gap_fill.Value
                    Dim enzyme As New ECNumberAnnotation With {.gene_id = gap_fill.Key, .EC = ec_number}

                    If (model = LinkEnzyme(enzyme, missing_enzyme, transporter, membraneTransport, network, ec_numbers, scores)) IsNot Nothing Then
                        Call enzymeModels.Add(model)
                    End If
                Next
            Next
        End If

        If missing_enzyme.Any Then
            Call $"missing {missing_enzyme.Distinct.Count} metabolic network inside registry which is associated with enzymes: {missing_enzyme.Distinct.JoinBy(", ")}!".warning
        End If

        If kinetics IsNot Nothing Then
            Call $"enzyme kinetics prediction ({kinetics.SourceName}): {predictedCatalysis} catalysis parameters predicted, {unpredictedCatalysis} unresolved".info
        End If

        Call $"load {network.Count} enzymatic reactions!".debug

        Dim none_enzymatic = ExpandNetwork(network).ToArray
        Dim metabolites As Compound() = CreateCompoundModel(network, none_enzymatic) _
            .OrderBy(Function(c) c.ID) _
            .ToArray

        Return New MetabolismStructure With {
            .compounds = metabolites,
            .reactions = New ReactionGroup With {
                .enzymatic = CreateEnzymaticNetwork(network, ec_numbers).ToArray,
                .transportation = membraneTransport _
                    .Select(Function(a)
                                Return a.Item3.Select(Function(rxn_id) (rxn_id, a.Item1.gene_id, cc:=a.Item2))
                            End Function) _
                    .IteratesALL _
                    .GroupBy(Function(a) a.rxn_id) _
                    .Select(Function(a)
                                Return New Transportation With {
                                    .guid = a.Key,
                                    .enzymes = a.Select(Function(i) i.gene_id).Distinct.ToArray,
                                    .membrane = a.Select(Function(i) i.cc).Distinct.ToArray
                                }
                            End Function) _
                    .ToArray,
                .none_enzymatic = none_enzymatic
            },
            .enzymes = enzymeModels.ToArray
        }
    End Function

    Private Iterator Function ExpandNetwork(network As Dictionary(Of String, WebJSON.Reaction)) As IEnumerable(Of Reaction)
        Dim compounds_id As UInteger() = network.Values _
           .Select(Function(r) r.left.JoinIterates(r.right)) _
           .IteratesALL _
           .GroupBy(Function(a) a.molecule_id) _
           .Keys
        Dim pending As New Queue(Of UInteger)(compounds_id)
        Dim cache As New Dictionary(Of UInteger, WebJSON.Reaction())

        Call "start to expends the reaction network...".debug

        Do While pending.Count > 0
            Dim mol_id As UInteger = pending.Dequeue

            If cache.ContainsKey(mol_id) Then
                Continue Do
            End If

            Dim expansions As Dictionary(Of String, WebJSON.Reaction) = If(
                registry.ExpandNetworkByCompound(mol_id),
                New Dictionary(Of String, WebJSON.Reaction)
            )

            ' Call $"start next iteraction for expend metabolic network, pending {pending.Count} metabolites.".debug
            Call cache.Add(mol_id, expansions.Values.ToArray)

            For Each r As WebJSON.Reaction In expansions.Values
                Dim new_compounds As UInteger() = r.left.JoinIterates(r.right) _
                    .Select(Function(c) c.molecule_id) _
                    .ToArray

                For Each id As UInteger In new_compounds
                    Call pending.Enqueue(id)
                Next
            Next
        Loop

        Dim bar As ProgressBar = Nothing

        For Each groupdata In TqdmWrapper.WrapIterator(cache.Values.IteratesALL.GroupBy(Function(a) a.guid), bar:=bar)
            Dim reaction As WebJSON.Reaction = groupdata.First
            Dim hash_id As String = reaction.guid
            Dim left = MakeSubstrates(reaction.left).ToArray
            Dim right = MakeSubstrates(reaction.right).ToArray
            Dim lr As Double() = {0, 5}

            Call bar.SetLabel(reaction.ToString)

            If reaction.reversible Then
                lr = {5, 5}
            End If

            Dim model As New Reaction With {
                .bounds = lr,
                .compartment = Nothing,
                .ec_number = Nothing,
                .ID = hash_id,
                .is_enzymatic = False,
                .name = reaction.name,
                .note = reaction.reaction,
                .substrate = left,
                .product = right,
                .gibbs = reaction.gibbs
            }

            Yield model
        Next
    End Function

    Private Iterator Function MakeSubstrates(list As IEnumerable(Of WebJSON.Substrate)) As IEnumerable(Of CompoundFactor)
        For Each c As WebJSON.Substrate In list
            Yield New CompoundFactor With {
                .factor = c.factor,
                .compound = FormatCompoundId(c.molecule_id),
                .cid = c.molecule_id
            }
        Next
    End Function

    Private Iterator Function CreateEnzymaticNetwork(network As Dictionary(Of String, WebJSON.Reaction), ec_numbers As Dictionary(Of String, List(Of String))) As IEnumerable(Of Reaction)
        Call "create enzymatic network.".debug

        For Each a As WebJSON.Reaction In TqdmWrapper.Wrap(network.Values)
            Dim hash_id As String = a.guid
            Dim left = MakeSubstrates(a.left).ToArray
            Dim right = MakeSubstrates(a.right).ToArray
            Dim lr As Double() = {0, 5}

            If a.reversible Then
                lr = {5, 5}
            End If

            Yield New Reaction With {
                .ID = hash_id,
                .ec_number = ec_numbers(a.guid).Distinct.ToArray,
                .bounds = lr,
                .is_enzymatic = True,
                .name = a.name,
                .note = a.reaction,
                .substrate = left,
                .product = right,
                .gibbs = a.gibbs
            }
        Next

        Call "create the enzymatic network success".info
    End Function

    Private Function ExtractCompoundModelId(network As Dictionary(Of String, WebJSON.Reaction), none_enzymatic As Reaction()) As IEnumerable(Of UInteger)
        Dim cset1 As UInteger() = network.Values _
            .Select(Function(r) r.left.JoinIterates(r.right)) _
            .IteratesALL _
            .GroupBy(Function(a) a.molecule_id) _
            .Keys
        Dim cset2 As UInteger() = none_enzymatic _
            .Select(Function(r)
                        Return r.substrate.JoinIterates(r.product)
                    End Function) _
            .IteratesALL _
            .Select(Function(f) f.cid) _
            .ToArray

        Return cset1.JoinIterates(cset2).Distinct
    End Function

    Private Iterator Function CreateCompoundModel(network As Dictionary(Of String, WebJSON.Reaction), none_enzymatic As Reaction()) As IEnumerable(Of Compound)
        Dim compounds_id As UInteger() = ExtractCompoundModelId(network, none_enzymatic).ToArray
        Dim metadata As WebJSON.Molecule() = compounds_id _
            .Select(Function(id) registry.GetMoleculeDataByID(id)) _
            .Where(Function(c) Not c Is Nothing) _
            .ToArray
        Dim refs As Index(Of String) = {"BioCyc", "MetaCyc", "KEGG"}

        Call $"found {compounds_id.Length} associated metabolites!".debug

        For Each c As WebJSON.Molecule In metadata
            Dim biocyc_id As WebJSON.DBXref() = c.db_xrefs _
                .SafeQuery _
                .Where(Function(r) r.dbname Like refs) _
                .ToArray

            Yield New v2.Compound With {
                .db_xrefs = c.db_xrefs _
                    .SafeQuery _
                    .Select(Function(a) a.xref_id) _
                    .Distinct _
                    .ToArray,
                .ID = FormatCompoundId(UInteger.Parse(c.id.Match("\d+"))),
                .name = c.name,
                .referenceIds = biocyc_id _
                    .Select(Function(xi) xi.xref_id) _
                    .ToArray,
                .formula = c.formula,
                .smiles = c.smiles
            }
        Next
    End Function

End Class
