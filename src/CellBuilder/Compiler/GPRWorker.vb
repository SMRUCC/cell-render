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
Imports SMRUCC.genomics.GCModeller.ModellingEngine.Model
Imports SMRUCC.genomics.Interops.NCBI.Extensions.Pipeline

Public Class GPRWorker

    ReadOnly worker As MetabolicAssociator
    ReadOnly proj As GenBankProject
    ReadOnly registry As IDataRegistry
    ReadOnly geneIndex As Dictionary(Of String, GeneTable)

    Public Property enzyme_cutoff As Double = 450

    Sub New(proj As GenBankProject, registry As IDataRegistry)
        Dim pathways As GPRLink.Pathway() = registry.GetPathways.ToArray

        Me.proj = proj
        Me.registry = registry
        Me.worker = New MetabolicAssociator(New GPRParameters, proj.gene_table, pathways)
        Me.geneIndex = proj.gene_table _
            .GroupBy(Function(a) a.locus_id) _
            .ToDictionary(Function(a) a.Key,
                          Function(a)
                              Return a.First
                          End Function)
    End Sub

    Private Iterator Function BuildLaws(reaction As WebJSON.Reaction, enzyme As ECNumberAnnotation, modelProteinId As String) As IEnumerable(Of Catalysis)
        For Each law As WebJSON.LawData In reaction.law.SafeQuery
            Dim pars As String() = law.params.Keys.ToArray
            Dim args As KineticsParameter() = law.params _
                .Select(Function(a)
                            Return CreateParameter(a, modelProteinId)
                        End Function) _
                .ToArray

            Yield New Catalysis With {
                .reaction = reaction.guid,
                .characters = law.character,
                .formula = New FunctionElement With {
                    .lambda = law.lambda,
                    .name = enzyme.EC,
                    .parameters = pars
                },
                .parameter = args,
                .source = "biocad_registry"
            }
        Next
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
                                ec_numbers As Dictionary(Of String, List(Of String))) As v2.Enzyme

        Dim ec_number As String = enzyme.EC
        Dim list = registry.GetAssociatedReactions(enzyme, simple:=False)
        ' Dim GPR_set As Index(Of String) = If(scores.ContainsKey(enzyme.gene_id), scores(enzyme.gene_id).TopGPRLinks, New String() {})

        If list.IsNullOrEmpty Then ' OrElse GPR_set.Count = 0 Then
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
        Dim model As New Enzyme With {
            .ECNumber = enzyme.EC,
            .proteinID = modelProteinId,
            .catalysis = list.Values _
                 .Select(Function(reaction)
                             ' just use its EC number for build kinetics law, the detailed kinetic parameters will be filled by the enzyme modeler
                             Return BuildLaws(reaction, enzyme, modelProteinId)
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
        ' Dim scores As Dictionary(Of String, GeneAssociation) = worker.AssociateGenesToReactions.ToDictionary(Function(gene) gene.GeneId)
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

            If (model = LinkEnzyme(enzyme, missing_enzyme, transporter, membraneTransport, network, ec_numbers)) IsNot Nothing Then
                Call enzymeModels.Add(model)
            End If
        Next

        If Not proj.gaps_filling.IsNullOrEmpty Then
            Call "make metabolic enzyme gap filling".debug

            For Each gap_fill In TqdmWrapper.Wrap(proj.gaps_filling, bar:=bar)
                Call bar.SetLabel(gap_fill.Key & " " & gap_fill.Value.GetJson)

                For Each ec_number As String In gap_fill.Value
                    Dim enzyme As New ECNumberAnnotation With {.gene_id = gap_fill.Key, .EC = ec_number}

                    If (model = LinkEnzyme(enzyme, missing_enzyme, transporter, membraneTransport, network, ec_numbers)) IsNot Nothing Then
                        Call enzymeModels.Add(model)
                    End If
                Next
            Next
        End If

        If missing_enzyme.Any Then
            Call $"missing {missing_enzyme.Distinct.Count} metabolic network inside registry which is associated with enzymes: {missing_enzyme.Distinct.JoinBy(", ")}!".warning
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

            Call $"start next iteraction for expend metabolic network, pending {pending.Count} metabolites.".debug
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
