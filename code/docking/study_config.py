# -*- coding: utf-8 -*-
"""=============================================================================
   THE ONLY FILE TO EDIT FOR A NEW STUDY.
   =============================================================================

   Fill in the three sections below and run `python run_all.py`.
   Study: CBD and THC / rat (rotenone-induced Parkinson model).

   Workflow:
     1. Fill in STUDY (compound + species).
     2. Choose a panel of candidate structures (e.g. from the
        SwissTargetPrediction output).
     3. Paste the chosen panel into TARGET_PANEL.
     4. Run `python run_all.py`.
"""

# =============================================================================
# 1. THE STUDY
# =============================================================================
STUDY = dict(
    name="cbd_thc_rato",
    compound="CBD and THC",
    species="Rattus norvegicus",
    taxon=10116,
    tissue="substantia nigra, hippocampus, serum",
    csv_stp=None,
    compounds=[
        dict(tag="cbd", name="Cannabidiol", pubchem_cid=644019,
             smiles="CCCCCC1=CC(=C(C(=C1)O)[C@@H]2C=C(CC[C@H]2C(=C)C)C)O"),
        dict(tag="thc", name="Delta9-tetrahydrocannabinol", pubchem_cid=16078,
             smiles="CCCCCC1=CC(=C2[C@@H]3C=C(CC[C@H]3C(OC2=C1)(C)C)C)O"),
    ],
)

PARAMETERS = dict(
    seeds=[1, 2, 3, 4, 5],
    exhaustiveness=32,
    n_modes=20,
    cpu=16,
    box_padding=5.0,
    box_minimum=30.0,
    rmsd_cutoff=2.0,
    scoring_error=2.0,
    neighbour_radius=6.0,     # A: chains with any atom closer than this to the ligand are included in the receptor
)

TARGET_PANEL = [
    dict(gene="Trpv2", structure_species="Rattus norvegicus", protein="Transient receptor potential cation channel subfamily V member 2",
         pdb="6U88", chain="A", ref="P0T", ref_name="Cannabidiol",
         cofactors=[], uniprot_structure="Q9WUD2", uniprot_native="Q9WUD2",
         source="STP", stp=1.0),
    dict(gene="Enpp2", structure_species="Rattus norvegicus", protein="Autotaxin (ectonucleotide pyrophosphatase/phosphodiesterase 2)",
         pdb="7P4J", chain="A", ref="TCI", ref_name="Tetrahydrocannabinol",
         cofactors=["ZN"], uniprot_structure="Q64610", uniprot_native="Q64610",
         source="Literature", stp=None),
    dict(gene="Cyp3a4", structure_species="Homo sapiens", protein="Cytochrome P450 3A4 (human ortholog of rat Cyp3a1/Cyp3a2)",
         pdb="9PLJ", chain="A", ref="TCI", ref_name="Tetrahydrocannabinol",
         cofactors=["HEM"], uniprot_structure="P08684", uniprot_native="P04800",
         source="Literature", stp=None),
    dict(gene="Cnr1", structure_species="Homo sapiens", protein="Cannabinoid receptor 1",
         pdb="5XRA", chain="A", ref="8D3", ref_name="AM11542",
         cofactors=[], uniprot_structure="P21554", uniprot_native="P20272",
         source="STP", stp=1.0),
    dict(gene="Cnr2", structure_species="Homo sapiens", protein="Cannabinoid receptor 2",
         pdb="5ZTY", chain="A", ref="9JU", ref_name="AM10257",
         cofactors=[], uniprot_structure="P34972", uniprot_native="Q9QZN9",
         source="STP", stp=0.230),
    dict(gene="Cnr2-6KPF", structure_species="Homo sapiens", protein="Cannabinoid receptor 2 (cannabinoid-bound cryo-EM structure)",
         pdb="6KPF", chain="A", ref="E3R", ref_name="AM12033",
         cofactors=[], uniprot_structure="P34972", uniprot_native="Q9QZN9",
         source="STP", stp=0.230),
    dict(gene="Htr1a", structure_species="Homo sapiens", protein="5-hydroxytryptamine receptor 1A",
         pdb="8FYX", chain="R", ref="YLX", ref_name="Buspirone",
         cofactors=[], uniprot_structure="P08908", uniprot_native="P19327",
         source="STP", stp=0.059),
    dict(gene="Maob", structure_species="Homo sapiens", protein="Amine oxidase [flavin-containing] B",
         pdb="2V5Z", chain="A", ref="SAG", ref_name="Safinamide analogue",
         cofactors=["FAD"], uniprot_structure="P27338", uniprot_native="P19643",
         source="STP", stp=0.017),
    dict(gene="Pparg", structure_species="Homo sapiens", protein="Peroxisome proliferator-activated receptor gamma (LBD)",
         pdb="2PRG", chain="A", ref="BRL", ref_name="Rosiglitazone",
         cofactors=[], uniprot_structure="P37231", uniprot_native="O88275",
         source="Literature", stp=0.001),
    dict(gene="Gstp1", structure_species="Homo sapiens", protein="Glutathione S-transferase P",
         pdb="3DGQ", chain="A", ref="EAA", ref_name="Ethacrynic acid",
         cofactors=[], uniprot_structure="P09211", uniprot_native="P04906",
         source="Literature", stp=None),
    dict(gene="ComplexI", structure_species="Sus scrofa", protein="NADH:ubiquinone oxidoreductase (respiratory complex I), quinone site",
         pdb="7W1Z", chain="A", ref="970", ref_name="Rotenone",
         cofactors=[], uniprot_structure="F1S1A8", uniprot_native="Q641Y2",
         per_chain={"Q": ("F1S1A8", "Q641Y2"), "C": ("A0A8D1TL60", "F7ELE5")},
         source="Literature", stp=None),
    dict(gene="Trpv2-8SLX", structure_species="Rattus norvegicus", protein="Transient receptor potential cation channel subfamily V member 2 (one CBD bound)",
         pdb="8SLX", chain="A", ref="P0T", ref_name="Cannabidiol",
         cofactors=[], uniprot_structure="Q9WUD2", uniprot_native="Q9WUD2",
         source="STP", stp=1.0),
    dict(gene="Trpv2-6U8A", structure_species="Rattus norvegicus", protein="Transient receptor potential cation channel subfamily V member 2 (CBD-bound, state 1)",
         pdb="6U8A", chain="A", ref="P0T", ref_name="Cannabidiol",
         cofactors=[], uniprot_structure="Q9WUD2", uniprot_native="Q9WUD2",
         source="STP", stp=1.0),
    dict(gene="Cyp3a4-3UA1", structure_species="Homo sapiens", protein="Cytochrome P450 3A4 (human ortholog of rat Cyp3a1/Cyp3a2; substrate-bound)",
         pdb="3UA1", chain="A", ref="08Y", ref_name="Bromoergocryptine",
         cofactors=["HEM"], uniprot_structure="P08684", uniprot_native="P04800",
         source="Literature", stp=None),
    dict(gene="Pparg-1ZGY", structure_species="Homo sapiens", protein="Peroxisome proliferator-activated receptor gamma (LBD; rosiglitazone complex, 1.8 A)",
         pdb="1ZGY", chain="A", ref="BRL", ref_name="Rosiglitazone",
         cofactors=[], uniprot_structure="P37231", uniprot_native="O88275",
         source="Literature", stp=0.001),
    dict(gene="Pparg-7AWC", structure_species="Homo sapiens", protein="Peroxisome proliferator-activated receptor gamma (LBD; rosiglitazone complex, 1.74 A)",
         pdb="7AWC", chain="A", ref="BRL", ref_name="Rosiglitazone",
         cofactors=[], uniprot_structure="P37231", uniprot_native="O88275",
         source="Literature", stp=0.001),
    dict(gene="Gstp1-5J41", structure_species="Homo sapiens", protein="Glutathione S-transferase P (glutathione and hydrophobic-site ligand, 1.19 A)",
         pdb="5J41", chain="A", ref="3LF", ref_name="3-(3,4,5-trimethoxyphenyl)propanoic acid",
         cofactors=["GSH"], uniprot_structure="P09211", uniprot_native="P04906",
         source="Literature", stp=None),
    dict(gene="Gstp1-3GUS", structure_species="Homo sapiens", protein="Glutathione S-transferase P (glutathione and NBDHEX analogue)",
         pdb="3GUS", chain="A", ref="N11", ref_name="NBDHEX analogue",
         cofactors=["GSH"], uniprot_structure="P09211", uniprot_native="P04906",
         source="Literature", stp=None),
    dict(gene="Trpv2-8SLY", structure_species="Rattus norvegicus", protein="Transient receptor potential cation channel subfamily V member 2 (two CBD bound)",
         pdb="8SLY", chain="A", ref="P0T", ref_name="Cannabidiol",
         cofactors=[], uniprot_structure="Q9WUD2", uniprot_native="Q9WUD2",
         source="STP", stp=1.0),
    dict(gene="Trpv2-7T37", structure_species="Rattus norvegicus", protein="Transient receptor potential cation channel subfamily V member 2 (2-APB and CBD bound)",
         pdb="7T37", chain="A", ref="P0T", ref_name="Cannabidiol",
         cofactors=[], uniprot_structure="Q9WUD2", uniprot_native="Q9WUD2",
         source="STP", stp=1.0),
    dict(gene="Nr3c1", structure_species="Mus musculus", protein="Glucocorticoid receptor (LBD)",
         pdb="3MNE", chain="A", ref="DEX", ref_name="Dexamethasone",
         cofactors=[], uniprot_structure="P06537", uniprot_native="P06536",
         source="Negative control", stp=0.0015),
]

TARGET_DETAIL = None

DISCARD = {
    "HOH", "GOL", "EDO", "PEG", "PGE", "SO4", "PO4", "CL", "NA", "K", "MG", "CA", "ZN",
    "ACT", "DMS", "TRS", "MPD", "BOG", "NAG", "MAN", "BMA", "FUC", "OLC", "OLA", "POV",
    "PLM", "1AG", "LDA", "LMT", "CHD", "CLR", "Y01", "P6G", "1PE", "MES", "EPE", "IMD",
    "FMT", "ACY", "CIT", "TLA", "XYP", "NO3", "BME", "PGO", "MYR", "D12", "UND", "HEX",
    "DD9", "PX4", "PC1", "F09", "CPS", "BNG", "C8E", "SQD", "LI1", "DAO", "PEE", "PLC",
}
