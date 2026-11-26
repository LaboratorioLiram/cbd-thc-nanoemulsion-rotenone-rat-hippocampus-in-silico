# -*- coding: utf-8 -*-
"""Protonate receptors at pH 7.4 and write rigid-receptor PDBQT files."""
import os, sys, io, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from targets import TARGETS
from pdbfixer import PDBFixer
from openmm.app import PDBFile
from openbabel import pybel
pybel.ob.obErrorLog.SetOutputLevel(0)

from targets import ROOT
REC  = os.path.join(ROOT, "receptors")

def split(path, cofactors):
    prot, cof = [], []
    for ln in open(path):
        if ln.startswith(("ATOM", "HETATM")):
            (cof if ln[17:20].strip() in cofactors else prot).append(ln)
    return prot, cof

for t in TARGETS:
    base = f"{t['gene']}_{t['pdb']}"
    src  = os.path.join(REC, base + "_rec.pdb")
    prot, cof = split(src, set(t["cofactors"]))

    p_in = os.path.join(REC, base + "_prot.pdb")
    open(p_in, "w").writelines(prot + ["END\n"])

    fx = PDBFixer(filename=p_in)
    fx.findMissingResidues(); fx.missingResidues = {}      # no loop modelling
    fx.findNonstandardResidues(); fx.replaceNonstandardResidues()
    fx.findMissingAtoms()
    nheavy = sum(len(v) for v in fx.missingAtoms.values())
    fx.addMissingAtoms()
    fx.addMissingHydrogens(7.4)
    p_h = os.path.join(REC, base + "_prot_H.pdb")
    PDBFile.writeFile(fx.topology, fx.positions, open(p_h, "w"), keepIds=True)

    lines = [l for l in open(p_h) if l.startswith(("ATOM", "HETATM"))]
    if cof:                                                 # protonate cofactors separately
        c_in = os.path.join(REC, base + "_cof.pdb")
        open(c_in, "w").writelines(cof + ["END\n"])
        m = next(pybel.readfile("pdb", c_in)); m.OBMol.AddHydrogens(False, True, 7.4)
        lines += [l for l in m.write("pdb").splitlines(True) if l.startswith(("ATOM", "HETATM"))]

    comb = os.path.join(REC, base + "_recH.pdb")
    open(comb, "w").writelines(lines + ["END\n"])

    m = next(pybel.readfile("pdb", comb))
    m.OBMol.SetAutomaticPartialCharge(False)
    m.write("pdbqt", os.path.join(REC, base + "_rec.pdbqt"), overwrite=True, opt={"r": True, "c": True})

    types = {}
    for ln in open(os.path.join(REC, base + "_rec.pdbqt")):
        if ln.startswith(("ATOM", "HETATM")): types[ln[77:79].strip()] = types.get(ln[77:79].strip(), 0) + 1
    print(f"{t['gene']:9s} {t['pdb']}  missing_heavy_atoms_rebuilt={nheavy:3d}  "
          f"pdbqt_atoms={sum(types.values()):5d}  types={sorted(types)}")
