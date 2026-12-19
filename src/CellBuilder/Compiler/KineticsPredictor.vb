Imports System.Collections.Generic
Imports System.Globalization
Imports System.Threading
Imports SMRUCC.genomics.Analysis.CataPro
Imports SMRUCC.genomics.Analysis.CataPro.LightKcat
Imports SMRUCC.genomics.Analysis.CataPro.Models.Official
Imports SMRUCC.genomics.GCModeller.ModellingEngine.Dynamics.Kinetics

    ''' <summary>
    ''' Configuration of the enzyme kinetic parameter predictor used while compiling
    ''' enzyme catalysis nodes in the metabolic network.
    ''' </summary>
    Public Class KineticsPredictionOptions

        ''' <summary>
        ''' Backend token: <c>kcatlight</c> (aliases: light, kcat_light) or <c>catapro</c>.
        ''' </summary>
        Public Property Backend As String = "kcatlight"
        ''' <summary>
        ''' LightKcat model directory (contains options.json/targets.txt) or the CataPro
        ''' official models directory (contains kcat_models/Km_models/act_models).
        ''' </summary>
        Public Property ModelDir As String
        ''' <summary>
        ''' ProtT5 encoder directory, required when Backend is catapro.
        ''' </summary>
        Public Property ProtT5 As String
        ''' <summary>
        ''' MolT5 encoder directory, required when Backend is catapro.
        ''' </summary>
        Public Property MolT5 As String

        Public ReadOnly Property NormalizedBackend As String
            Get
                Dim token As String = If(Backend, "").Trim().ToLowerInvariant()

                Select Case token
                    Case "light", "kcatlight", "kcat_light", "kcat-light"
                        Return "kcatlight"
                    Case "catapro", "cata_pro"
                        Return "catapro"
                    Case Else
                        Return token
                End Select
            End Get
        End Property

        Public ReadOnly Property Enabled As Boolean
            Get
                If String.IsNullOrWhiteSpace(ModelDir) Then Return False
                Dim backend As String = NormalizedBackend
                If backend = "kcatlight" Then Return True
                If backend = "catapro" Then
                    Return Not String.IsNullOrWhiteSpace(ProtT5) AndAlso Not String.IsNullOrWhiteSpace(MolT5)
                End If
                Return False
            End Get
        End Property

    End Class

    Public Class KineticsPredictionResult
        Public Property Kcat As Double
        Public Property Km As Double
        Public Property Activity As Double
        Public Property LogKcat As Double
        Public Property LogKm As Double
        Public Property LogActivity As Double
        Public Property Backend As String
    End Class

    ''' <summary>
    ''' Enzyme kinetic predictor adapter for LightKcat and CataPro models.
    ''' Predictions are log10 values from the models and are converted to linear
    ''' kcat (s^-1) and Km (mM) values before being written to kinetic parameters.
    ''' </summary>
    Public Class EnzymeKineticsPredictor

        ReadOnly options As KineticsPredictionOptions
        ReadOnly lightModel As LightKcatModel
        ReadOnly official As OfficialModelSet
        ReadOnly t5 As CataProT5Model
        ReadOnly cache As New Dictionary(Of String, KineticsPredictionResult)
        ReadOnly sync As New Object()
        Dim evaluated As Integer = 0

        Public ReadOnly Property SourceName As String
            Get
                Return options.NormalizedBackend
            End Get
        End Property

        Public ReadOnly Property EvaluatedCount As Integer
            Get
                Return evaluated
            End Get
        End Property

        Sub New(options As KineticsPredictionOptions)
            If options Is Nothing Then Throw New ArgumentNullException(NameOf(options))
            If Not options.Enabled Then Throw New ArgumentException("kinetics prediction options are incomplete", NameOf(options))

            Me.options = options
            Dim backend As String = options.NormalizedBackend

            If backend = "catapro" Then
                Dim modelsRoot As String = resolveCataproModelsDir(options.ModelDir)
                official = OfficialModelSet.Load(modelsRoot)
                t5 = New CataProT5Model(options.ProtT5, options.MolT5)
            ElseIf backend = "kcatlight" Then
                lightModel = New LightKcatModel()
                lightModel.LoadModel(options.ModelDir)
            Else
                Throw New ArgumentException($"unsupported enzyme kinetics backend: {options.Backend}")
            End If
        End Sub

        Private Shared Function resolveCataproModelsDir(path As String) As String
            ' accept either /opt/catapro or /opt/catapro/models
            Dim nested As String = IO.Path.Combine(path, "models")
            If IO.Directory.Exists(IO.Path.Combine(path, "kcat_models")) Then Return path
            If IO.Directory.Exists(IO.Path.Combine(nested, "kcat_models")) Then Return nested
            Return path
        End Function

        ''' <summary>
        ''' Predict linear kcat (s^-1), Km (mM) and kcat/Km for one protein/substrate pair.
        ''' Returns Nothing when the model yields non-finite or non-positive values.
        ''' </summary>
        Public Function Predict(sequence As String, smiles As String) As KineticsPredictionResult
            If String.IsNullOrWhiteSpace(sequence) OrElse String.IsNullOrWhiteSpace(smiles) Then Return Nothing

            Dim key As String = sequence.Trim() & "|" & smiles.Trim()
            SyncLock cache
                Dim hit As KineticsPredictionResult = Nothing
                If cache.TryGetValue(key, hit) Then Return hit
            End SyncLock

            Dim logKcat As Double = Double.NaN
            Dim logKm As Double = Double.NaN
            Dim logActivity As Double = Double.NaN

            If lightModel IsNot Nothing Then
                Dim pred As CataProPredictionSet = lightModel.Predict({sequence}, {smiles}, {"query"})
                If pred Is Nothing OrElse pred.Kcat Is Nothing OrElse pred.Kcat.Length = 0 Then Return Nothing
                logKcat = pred.Kcat(0)
                logKm = pred.Km(0)
                logActivity = pred.Activity(0)
            ElseIf official IsNot Nothing AndAlso t5 IsNot Nothing Then
                Dim err As String = Nothing
                Dim features As CataProFeatureSet = CataProFeatureSet.BuildFeatures(t5, {sequence}, {smiles}, {"query"}, err)
                If features Is Nothing OrElse features.Rows = 0 Then Return Nothing

                Dim vector(features.Dimension - 1) As Double
                For j As Integer = 0 To features.Dimension - 1
                    vector(j) = features.Values(0, j)
                Next

                Dim pred As OfficialPrediction = official.Predict(vector)
                If pred Is Nothing Then Return Nothing
                logKcat = pred.LogKcat
                logKm = pred.LogKm
                logActivity = pred.LogActivity
            End If

            If Not isFinite(logKcat) OrElse Not isFinite(logKm) Then Return Nothing

            Dim kcat As Double = Math.Pow(10.0, logKcat)
            Dim km As Double = Math.Pow(10.0, logKm)
            If Not isFinite(kcat) OrElse Not isFinite(km) OrElse kcat <= 0 OrElse km <= 0 Then Return Nothing

            Dim result As New KineticsPredictionResult With {
                .Kcat = kcat,
                .Km = km,
                .Activity = kcat / km,
                .LogKcat = logKcat,
                .LogKm = logKm,
                .LogActivity = If(isFinite(logActivity), logActivity, logKcat - logKm),
                .Backend = options.NormalizedBackend
            }

            SyncLock cache
                cache(key) = result
            End SyncLock
            Call Interlocked.Increment(evaluated)

            Return result
        End Function

        Private Shared Function isFinite(v As Double) As Boolean
            Return Not Double.IsNaN(v) AndAlso Not Double.IsInfinity(v)
        End Function

    End Class

