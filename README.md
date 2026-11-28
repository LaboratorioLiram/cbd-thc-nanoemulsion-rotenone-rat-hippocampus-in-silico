# CBD:THC Nanoemulsion Modulates Antioxidant Responses and Hippocampal Neuronal Viability in Rotenone-Exposed Rats

Code, input structures and outputs of the in silico part of the study: target prediction, protein-protein network analysis and molecular docking of cannabidiol (CBD) and delta-9-tetrahydrocannabinol (THC), with rotenone as the toxicant, against rat-relevant targets. Experimental (in vivo) data are not part of this repository.

## Contents

| Folder | Content |
|---|---|
| `code/docking/` | Docking pipeline (receptor preparation, ligand preparation, AutoDock Vina and Vinardo runs, redocking validation, PLIP interaction profiles, conservation, tables and validation figures) |
| `code/network/` | Target network analysis, Cytoscape network and ADMET figure |
| `code/figures/` | Script for the coloured docking figures and the crystallographic ligands it needs |
| `docking_files/` | Prepared receptors, ligands, Vina and Vinardo outputs, best in-site poses and PLIP complexes |
| `cytoscape/` | Cytoscape session and node/edge tables |
| `supplementary_tables/` | Supplementary Tables S1-S21 (CSV/TSV/XLSX) |

## Requirements

Python 3 with `numpy`, `pandas`, `scikit-learn`, `matplotlib`, `requests`, `gemmi`, `rdkit`, `meeko`, `openmm`, `pdbfixer`, `openbabel`, `plip`, `py4cytoscape` and `python-docx`; PyMOL for the pose renderings; Cytoscape (CyREST) for the network session; AutoDock Vina 1.2.x (not included).

## Usage

The docking study is described in `code/docking/study_config.py` (compounds, species, target panel, search-box and sampling parameters).

```
cd code/docking
python run_all.py --check     # validate the configuration
python run_all.py             # run the whole pipeline
```

Steps can be resumed with `--from <step>` and stopped with `--until <step>`. Scripts `16` to `20` (redocking variants, enrichment test, Vinardo runs and validation tables/figures) are run separately.

## Protocol summary

- Rigid receptors prepared at pH 7.4; search box centred on the co-crystallised ligand with 5 Å of padding and a 30 Å minimum edge.
- Exhaustiveness 32, 20 modes, five seeds.
- Redocking validation criterion: heavy-atom RMSD of 2 Å or less.
- Scoring functions: Vina and Vinardo.

## License

The code is released under the MIT License (see `LICENSE`). Structures, tables and other data files derive from public sources (RCSB PDB, UniProt, ChEMBL, STRING, Reactome, CTD) and remain subject to the terms of those resources.
