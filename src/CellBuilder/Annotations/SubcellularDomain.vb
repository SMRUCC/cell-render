Imports System.Runtime.CompilerServices
Imports Microsoft.VisualBasic.Linq
Imports SMRUCC.genomics.Interops.NCBI.Extensions.Tasks.Models

''' <summary>
''' Domain-specific filter for subcellular localization annotation results.
''' </summary>
Public Module SubcellularDomain

    Private ReadOnly BacteriaLocations As New HashSet(Of String)({ 
       "Anammoxosome", "Archaeal_flagellum", "Bacterial_extracellular_vesicle", "Bacterial_flagellum",
       "Bacterial_flagellum_basal_body", "Bacterial_microcompartment", "Capsule", "Carboxysome", "Cell_cortex",
       "Cell_envelope", "Cell_inner_membrane", "Cell_membrane", "Cell_outer_membrane", "Cell_septum", "Cell_surface",
       "Cell_tip", "Cell_wall", "Chromosome", "Cytoplasm", "Cytosol", "Encapsulin_nanocompartment",
       "Extracellular_space", "Extracellular_vesicle", "Fimbrium", "Flagellum", "Flagellum_axoneme",
       "Flagellum_basal_body", "Flagellum_membrane", "Forespore", "Forespore_inner_membrane",
       "Forespore_intermembrane_space", "Forespore_membrane", "Forespore_outer_membrane", "Gas_vesicle",
       "Gas_vesicle_shell", "Magnetosome", "Magnetosome_membrane", "Membrane", "Nucleoid", "Periplasm",
       "Periplasmic_flagellum", "Prospore", "Prospore_membrane", "S-layer", "Secreted", "Spore", "Spore_coat",
       "Spore_core", "Spore_cortex", "Spore_membrane", "Spore_outer_membrane", "Spore_wall", "Surface_film"
    }, StringComparer.OrdinalIgnoreCase)

    Private ReadOnly PlantLocations As New HashSet(Of String)({ 
       "Aleurone_grain", "Aleurone_grain_membrane", "Amyloplast", "Amyloplast_membrane", "Apoplast", "Autolysosome",
       "Autolysosome_membrane", "Autophagosome", "Autophagosome_lumen", "Autophagosome_membrane",
       "COPI-coated_vesicle", "COPI-coated_vesicle_membrane", "COPII-coated_vesicle",
       "COPII-coated_vesicle_membrane", "Cajal_body", "Cell_cortex", "Cell_membrane", "Cell_projection",
       "Cell_septum", "Cell_surface", "Cell_tip", "Cell_wall", "Cellular_chromatophore_membrane",
       "Cellular_thylakoid_lumen", "Cellular_thylakoid_membrane", "Centromere", "Chloroplast",
       "Chloroplast_envelope", "Chloroplast_inner_membrane", "Chloroplast_intermembrane_space",
       "Chloroplast_membrane", "Chloroplast_nucleoid", "Chloroplast_outer_membrane", "Chloroplast_stroma",
       "Chloroplast_thylakoid", "Chloroplast_thylakoid_lumen", "Chloroplast_thylakoid_membrane", "Chlorosome",
       "Chlorosome_envelope", "Chromoplast", "Chromosome", "Clathrin-coated_pit", "Clathrin-coated_vesicle",
       "Clathrin-coated_vesicle_membrane", "Coated_pit", "Cytoplasm", "Cytoplasmic_granule",
       "Cytoplasmic_granule_lumen", "Cytoplasmic_granule_membrane", "Cytoplasmic_ribonucleoprotein_granule",
       "Cytoplasmic_vesicle", "Cytoplasmic_vesicle_lumen", "Cytoplasmic_vesicle_membrane", "Cytoskeleton", "Cytosol",
       "Early_endosome", "Early_endosome_membrane", "Endomembrane_system", "Endoplasmic_reticulum",
       "Endoplasmic_reticulum-Golgi_intermediate_compartment",
       "Endoplasmic_reticulum-Golgi_intermediate_compartment_lumen",
       "Endoplasmic_reticulum-Golgi_intermediate_compartment_membrane", "Endoplasmic_reticulum_lumen",
       "Endoplasmic_reticulum_membrane", "Endosome", "Endosome_lumen", "Endosome_membrane", "Etioplast_membrane",
       "Extracellular_exosome", "Extracellular_matrix", "Extracellular_space", "Extracellular_vesicle",
       "Extracellular_vesicle_membrane", "Gem", "Glyoxysome", "Golgi_apparatus", "Golgi_apparatus_lumen",
       "Golgi_apparatus_membrane", "Golgi_outpost", "Golgi_stack", "Golgi_stack_membrane", "Hydrogenosome",
       "Hydrogenosome_lumen", "Kinetochore", "Late_endosome", "Late_endosome_membrane", "Lipid_droplet", "Membrane",
       "Membrane_raft", "Microsome", "Microsome_membrane", "Microtubule_organizing_center", "Mitochondrion",
       "Mitochondrion_inner_membrane", "Mitochondrion_intermembrane_space", "Mitochondrion_matrix",
       "Mitochondrion_membrane", "Mitochondrion_nucleoid", "Mitochondrion_outer_membrane", "Mitosome",
       "Mitosome_membrane", "Multivesicular_body", "Multivesicular_body_lumen", "Multivesicular_body_membrane",
       "Nuclear_body", "Nuclear_pore_complex", "Nucleolus", "Nucleolus_fibrillar_center", "Nucleoplasm", "Nucleus",
       "Nucleus_envelope", "Nucleus_inner_membrane", "Nucleus_intermembrane_space", "Nucleus_lamina",
       "Nucleus_matrix", "Nucleus_membrane", "Nucleus_outer_membrane", "Nucleus_speckle", "P-body", "PML_body",
       "Perinuclear_region", "Perispore", "Peroxisome", "Peroxisome_matrix", "Peroxisome_membrane", "Phragmoplast",
       "Plasmodesma", "Plastid", "Plastid_membrane", "Plastid_thylakoid_membrane", "Plastoglobule",
       "Preautophagosomal_structure", "Preautophagosomal_structure_membrane", "Prevacuolar_compartment",
       "Prevacuolar_compartment_membrane", "Protein_storage_vacuole", "Protein_storage_vacuole_membrane",
       "Recycling_endosome", "Recycling_endosome_membrane", "Rough_endoplasmic_reticulum",
       "Rough_endoplasmic_reticulum_lumen", "Rough_endoplasmic_reticulum_membrane", "Secreted", "Secretory_vesicle",
       "Secretory_vesicle_lumen", "Secretory_vesicle_membrane", "Smooth_endoplasmic_reticulum_membrane", "Spindle",
       "Spindle_pole", "Spindle_pole_body", "Spore", "Spore_coat", "Spore_core", "Spore_cortex", "Spore_membrane",
       "Spore_outer_membrane", "Spore_wall", "Stress_granule", "Telomere", "Thylakoid", "Vacuole", "Vacuole_lumen",
       "Vacuole_membrane", "Vesicle", "cis-Golgi_network", "cis-Golgi_network_membrane", "trans-Golgi_network",
       "trans-Golgi_network_membrane"
    }, StringComparer.OrdinalIgnoreCase)

    Private ReadOnly AnimalLocations As New HashSet(Of String)({ 
       "A_band", "Acrosome", "Acrosome_inner_membrane", "Acrosome_lumen", "Acrosome_membrane",
       "Acrosome_outer_membrane", "Actin_patch", "Adherens_junction", "Apical_cell_membrane",
       "Apicolateral_cell_membrane", "Autolysosome", "Autolysosome_membrane", "Autophagosome", "Autophagosome_lumen",
       "Autophagosome_membrane", "Axon", "Basal_cell_membrane", "Basement_membrane", "Basolateral_cell_membrane",
       "Bleb", "COPI-coated_vesicle", "COPI-coated_vesicle_membrane", "COPII-coated_vesicle",
       "COPII-coated_vesicle_membrane", "Cajal_body", "Calyx", "Caveola", "Cell_cortex", "Cell_junction",
       "Cell_membrane", "Cell_projection", "Cell_surface", "Cell_tip", "Centriolar_satellite", "Centriole",
       "Centromere", "Centrosome", "Chromaffin_granule", "Chromaffin_granule_lumen", "Chromaffin_granule_membrane",
       "Chromosome", "Cilium", "Cilium_axoneme", "Cilium_basal_body", "Cilium_membrane", "Clathrin-coated_pit",
       "Clathrin-coated_vesicle", "Clathrin-coated_vesicle_membrane", "Cleavage_furrow", "Coated_pit",
       "Cornified_envelope", "Cortical_granule", "Cytolytic_granule", "Cytolytic_granule_membrane", "Cytoplasm",
       "Cytoplasmic_granule", "Cytoplasmic_granule_lumen", "Cytoplasmic_granule_membrane",
       "Cytoplasmic_ribonucleoprotein_granule", "Cytoplasmic_vesicle", "Cytoplasmic_vesicle_lumen",
       "Cytoplasmic_vesicle_membrane", "Cytoskeleton", "Cytosol", "Dendrite", "Dendritic_spine",
       "Dendritic_spine_membrane", "Desmosome", "Dynein_axonemal_particle", "Early_endosome",
       "Early_endosome_membrane", "Endomembrane_system", "Endoplasmic_reticulum",
       "Endoplasmic_reticulum-Golgi_intermediate_compartment",
       "Endoplasmic_reticulum-Golgi_intermediate_compartment_lumen",
       "Endoplasmic_reticulum-Golgi_intermediate_compartment_membrane", "Endoplasmic_reticulum_lumen",
       "Endoplasmic_reticulum_membrane", "Endosome", "Endosome_lumen", "Endosome_membrane", "Extracellular_exosome",
       "Extracellular_matrix", "Extracellular_space", "Extracellular_vesicle", "Extracellular_vesicle_membrane",
       "Filopodium", "Filopodium_membrane", "Filopodium_tip", "Focal_adhesion", "Gap_junction", "Glyoxysome",
       "Golgi_apparatus", "Golgi_apparatus_lumen", "Golgi_apparatus_membrane", "Golgi_outpost", "Golgi_stack",
       "Golgi_stack_membrane", "Growth_cone", "Growth_cone_membrane", "H_zone", "Hemidesmosome", "Hydrogenosome",
       "Hydrogenosome_lumen", "I_band", "Inflammasome", "Interphotoreceptor_matrix", "Invadopodium",
       "Invadopodium_membrane", "Kinetochore", "Kinocilium", "Lamellipodium", "Lamellipodium_membrane",
       "Late_endosome", "Late_endosome_membrane", "Lateral_cell_membrane", "Lipid_droplet", "Lysosome",
       "Lysosome_lumen", "Lysosome_membrane", "M_line", "Melanosome", "Melanosome_membrane", "Membrane",
       "Membrane_raft", "Microsome", "Microsome_membrane", "Microtubule_organizing_center", "Microvillus",
       "Microvillus_membrane", "Midbody", "Midbody_ring", "Mitochondrion", "Mitochondrion_inner_membrane",
       "Mitochondrion_intermembrane_space", "Mitochondrion_matrix", "Mitochondrion_membrane",
       "Mitochondrion_nucleoid", "Mitochondrion_outer_membrane", "Mitosome", "Mitosome_membrane",
       "Multivesicular_body", "Multivesicular_body_lumen", "Multivesicular_body_membrane", "Myelin_membrane",
       "Myofibril", "Neuron_projection", "Neuronal_dense_core_vesicle", "Neuronal_dense_core_vesicle_membrane",
       "Nuclear_body", "Nuclear_pore_complex", "Nucleolus", "Nucleolus_fibrillar_center", "Nucleoplasm", "Nucleus",
       "Nucleus_envelope", "Nucleus_inner_membrane", "Nucleus_intermembrane_space", "Nucleus_lamina",
       "Nucleus_matrix", "Nucleus_membrane", "Nucleus_outer_membrane", "Nucleus_speckle", "P-body", "PML_body",
       "Paranodal_septate_junction", "Perikaryon", "Perinuclear_region", "Perinuclear_theca", "Peroxisome",
       "Peroxisome_matrix", "Peroxisome_membrane", "Phagocytic_cup", "Phagosome", "Phagosome_lumen",
       "Phagosome_membrane", "Photoreceptor_inner_segment", "Photoreceptor_inner_segment_membrane",
       "Photoreceptor_outer_segment", "Photoreceptor_outer_segment_membrane", "Podosome", "Podosome_membrane",
       "Postsynapse", "Postsynaptic_cell_membrane", "Postsynaptic_density", "Postsynaptic_density_membrane",
       "Postsynaptic_recycling_endosome_membrane", "Preautophagosomal_structure",
       "Preautophagosomal_structure_membrane", "Presynapse", "Presynaptic_active_zone", "Presynaptic_cell_membrane",
       "Prevacuolar_compartment", "Prevacuolar_compartment_membrane", "Pseudopodium", "Pseudopodium_membrane",
       "Recycling_endosome", "Recycling_endosome_membrane", "Rhabdomere", "Rhabdomere_membrane",
       "Rough_endoplasmic_reticulum", "Rough_endoplasmic_reticulum_lumen", "Rough_endoplasmic_reticulum_membrane",
       "Ruffle", "Ruffle_membrane", "Sarcolemma", "Sarcomere", "Sarcoplasm", "Sarcoplasmic_reticulum",
       "Sarcoplasmic_reticulum_lumen", "Sarcoplasmic_reticulum_membrane", "Secreted", "Secretory_vesicle",
       "Secretory_vesicle_lumen", "Secretory_vesicle_membrane", "Septate_junction",
       "Smooth_endoplasmic_reticulum_membrane", "Spindle", "Spindle_pole", "Spindle_pole_body", "Stereocilium",
       "Stereocilium_membrane", "Stress_fiber", "Stress_granule", "Synapse", "Synaptic_cell_membrane",
       "Synaptic_cleft", "Synaptic_vesicle", "Synaptic_vesicle_membrane", "Synaptosome", "T-tubule", "Telomere",
       "Tight_junction", "Uropodium", "Vesicle", "Z_line", "Zona_pellucida", "Zymogen_granule",
       "Zymogen_granule_lumen", "Zymogen_granule_membrane", "cis-Golgi_network", "cis-Golgi_network_membrane",
       "trans-Golgi_network", "trans-Golgi_network_membrane"
    }, StringComparer.OrdinalIgnoreCase)

    Private ReadOnly FungiLocations As New HashSet(Of String)({ 
       "Actin_patch", "Ascus_epiplasm", "Autolysosome", "Autolysosome_membrane", "Autophagosome",
       "Autophagosome_lumen", "Autophagosome_membrane", "Bleb", "Bud", "Bud_neck", "COPI-coated_vesicle",
       "COPI-coated_vesicle_membrane", "COPII-coated_vesicle", "COPII-coated_vesicle_membrane", "Cajal_body",
       "Cell_cortex", "Cell_membrane", "Cell_projection", "Cell_septum", "Cell_surface", "Cell_tip", "Cell_wall",
       "Centromere", "Chromosome", "Clathrin-coated_pit", "Clathrin-coated_vesicle",
       "Clathrin-coated_vesicle_membrane", "Coated_pit", "Cytoplasm", "Cytoplasmic_granule",
       "Cytoplasmic_granule_lumen", "Cytoplasmic_granule_membrane", "Cytoplasmic_ribonucleoprotein_granule",
       "Cytoplasmic_vesicle", "Cytoplasmic_vesicle_lumen", "Cytoplasmic_vesicle_membrane", "Cytoskeleton", "Cytosol",
       "Early_endosome", "Early_endosome_membrane", "Endomembrane_system", "Endoplasmic_reticulum",
       "Endoplasmic_reticulum-Golgi_intermediate_compartment",
       "Endoplasmic_reticulum-Golgi_intermediate_compartment_lumen",
       "Endoplasmic_reticulum-Golgi_intermediate_compartment_membrane", "Endoplasmic_reticulum_lumen",
       "Endoplasmic_reticulum_membrane", "Endosome", "Endosome_lumen", "Endosome_membrane", "Extracellular_exosome",
       "Extracellular_matrix", "Extracellular_space", "Extracellular_vesicle", "Extracellular_vesicle_membrane",
       "Forespore", "Forespore_inner_membrane", "Forespore_intermembrane_space", "Forespore_membrane",
       "Forespore_outer_membrane", "Gem", "Glycosome", "Glyoxysome", "Golgi_apparatus", "Golgi_apparatus_lumen",
       "Golgi_apparatus_membrane", "Golgi_outpost", "Golgi_stack", "Golgi_stack_membrane", "Hydrogenosome",
       "Hydrogenosome_lumen", "Kinetochore", "Late_endosome", "Late_endosome_membrane", "Lipid_droplet", "Membrane",
       "Membrane_raft", "Microsome", "Microsome_membrane", "Microtubule_organizing_center", "Mitochondrion",
       "Mitochondrion_inner_membrane", "Mitochondrion_intermembrane_space", "Mitochondrion_matrix",
       "Mitochondrion_membrane", "Mitochondrion_nucleoid", "Mitochondrion_outer_membrane", "Mitosome",
       "Mitosome_membrane", "Multivesicular_body", "Multivesicular_body_lumen", "Multivesicular_body_membrane",
       "Nuclear_body", "Nuclear_pore_complex", "Nucleolus", "Nucleolus_fibrillar_center", "Nucleoplasm", "Nucleus",
       "Nucleus_envelope", "Nucleus_inner_membrane", "Nucleus_intermembrane_space", "Nucleus_lamina",
       "Nucleus_matrix", "Nucleus_membrane", "Nucleus_outer_membrane", "Nucleus_speckle", "P-body", "PML_body",
       "Perinuclear_region", "Peroxisome", "Peroxisome_matrix", "Peroxisome_membrane", "Preautophagosomal_structure",
       "Preautophagosomal_structure_membrane", "Prevacuolar_compartment", "Prevacuolar_compartment_membrane",
       "Prospore", "Prospore_membrane", "Recycling_endosome", "Recycling_endosome_membrane",
       "Rough_endoplasmic_reticulum", "Rough_endoplasmic_reticulum_lumen", "Rough_endoplasmic_reticulum_membrane",
       "Secreted", "Secretory_vesicle", "Secretory_vesicle_lumen", "Secretory_vesicle_membrane",
       "Smooth_endoplasmic_reticulum_membrane", "Spindle", "Spindle_pole", "Spindle_pole_body", "Spore",
       "Spore_coat", "Spore_core", "Spore_cortex", "Spore_membrane", "Spore_outer_membrane", "Spore_wall",
       "Stress_granule", "Telomere", "Vacuole", "Vacuole_lumen", "Vacuole_membrane", "Vesicle", "cis-Golgi_network",
       "cis-Golgi_network_membrane", "trans-Golgi_network", "trans-Golgi_network_membrane"
    }, StringComparer.OrdinalIgnoreCase)

    Private ReadOnly DomainLocations As New Dictionary(Of String, HashSet(Of String))(StringComparer.OrdinalIgnoreCase) From {
        {"bacteria", BacteriaLocations},
        {"bacterial", BacteriaLocations},
        {"plant", PlantLocations},
        {"animal", AnimalLocations},
        {"fungi", FungiLocations},
        {"fungus", FungiLocations}
    }

    ''' <summary>
    ''' Check whether a subcellular localization term is allowed in the specified domain.
    ''' </summary>
    ''' <param name="term">The localization term name.</param>
    ''' <param name="domain">The organism domain (bacteria, plant, animal, fungi).</param>
    ''' <returns><c>True</c> when the term is allowed; unknown domains keep all terms.</returns>
    Public Function IsLocationAllowed(term As String, Optional domain As String = "bacteria") As Boolean
        If String.IsNullOrWhiteSpace(term) Then
            Return False
        End If

        Dim allowed As HashSet(Of String) = Nothing

        If Not String.IsNullOrWhiteSpace(domain) Then
            Call DomainLocations.TryGetValue(domain.Trim(), allowed)
        End If

        If allowed Is Nothing Then
            Return True
        End If

        Return allowed.Contains(term.Trim())
    End Function

    ''' <summary>
    ''' Filter the raw BLASTP hit collections by the localization terms allowed in the given domain.
    ''' </summary>
    ''' <param name="hits">The raw subcellular localization BLASTP hit collections.</param>
    ''' <param name="domain">The organism domain (bacteria, plant, animal, fungi).</param>
    ''' <returns>The filtered hit collections; queries without any allowed term are removed.</returns>
    <Extension>
    Public Function FilterHits(hits As HitCollection(), Optional domain As String = "bacteria") As HitCollection()
        If hits.IsNullOrEmpty Then
            Return New HitCollection() {}
        End If

        Dim result As New List(Of HitCollection)

        For Each collection As HitCollection In hits
            If collection Is Nothing Then
                Continue For
            End If

            Dim allowed As Hit() = collection _
                .AsEnumerable _
                .Where(Function(hit) hit IsNot Nothing AndAlso IsLocationAllowed(hit.hitName, domain)) _
                .ToArray

            If allowed.Length = 0 Then
                Continue For
            End If

            Call result.Add(New HitCollection With {
                .QueryName = collection.QueryName,
                .description = collection.description,
                .hits = allowed
            })
        Next

        Return result.ToArray
    End Function
End Module
