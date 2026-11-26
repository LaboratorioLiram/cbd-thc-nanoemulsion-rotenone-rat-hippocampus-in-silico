# -*- coding: utf-8 -*-
"""Ligand preparation with Meeko: sildenafil and the co-crystallised reference ligands."""
import os, sys, requests
sys.path.insert(0, os.path.dirname(__file__))
from targets import TARGETS, ROOT, COMPOUNDS
from study_config import STUDY
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
from meeko import MoleculePreparation, PDBQTWriterLegacy

from targets import ROOT
LIG  = os.path.join(ROOT, "ligands"); CCD = os.path.join(LIG, "ccd"); os.makedirs(CCD, exist_ok=True)


prep = MoleculePreparation()

def embed(mol, seed=0xf00d):
    mol = Chem.AddHs(mol, addCoords=True)
    ps = AllChem.ETKDGv3(); ps.randomSeed = seed
    assert AllChem.EmbedMolecule(mol, ps) == 0, "embedding failed"
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    return mol

def write_pdbqt(mol, out):
    setups = prep.prepare(mol)
    s, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    assert ok, err
    open(out, "w").write(s)
    return sum(1 for l in s.splitlines() if l.startswith("BRANCH"))

# --- test compounds ----------------------------------------------------------
for cpd in COMPOUNDS:
    if os.path.exists(os.path.join(LIG, "compound_%s.pdbqt" % cpd["tag"])) and os.path.exists(os.path.join(LIG, "compound_%s.sdf" % cpd["tag"])):
        continue
    m = embed(Chem.MolFromSmiles(cpd["smiles"]))
    nt = write_pdbqt(m, os.path.join(LIG, "compound_%s.pdbqt" % cpd["tag"]))
    Chem.MolToMolFile(m, os.path.join(LIG, "compound_%s.sdf" % cpd["tag"]))
    print(cpd["name"] + "  MW=%.2f  %s  Meeko torsions=%d  heavy atoms=%d  HBD=%d HBA=%d TPSA=%.1f"
          % (Descriptors.MolWt(m), rdMolDescriptors.CalcMolFormula(m), nt, Chem.RemoveHs(m).GetNumAtoms(),
             rdMolDescriptors.CalcNumHBD(m), rdMolDescriptors.CalcNumHBA(m), Descriptors.TPSA(m)))

# --- reference ligands (ideal CCD geometry) ---------------------------------
for t in TARGETS:
    cid = t["ref"]
    sdf = os.path.join(CCD, f"{cid}_ideal.sdf")
    if not os.path.exists(sdf):
        r = requests.get(f"https://files.rcsb.org/ligands/download/{cid}_ideal.sdf", timeout=60)
        r.raise_for_status(); open(sdf, "wb").write(r.content)
    tpl = Chem.MolFromMolFile(sdf, removeHs=False)
    assert tpl is not None, cid
    mm = embed(Chem.RemoveHs(tpl), seed=42)
    nt = write_pdbqt(mm, os.path.join(LIG, f"ref_{t['gene']}_{cid}.pdbqt"))
    print(f"ref {t['gene']:9s} {cid:5s} {t['ref_name'][:28]:28s} MW={Descriptors.MolWt(mm):7.2f} torsions={nt}")
