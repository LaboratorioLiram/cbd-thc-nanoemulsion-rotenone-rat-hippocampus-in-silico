# -*- coding: utf-8 -*-
"""Docking box: centred on the co-crystallised ligand centroid; edge = ligand extent + 2x5 A,
   with a 22.5 A floor so that the box always accommodates ecdysterone."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from targets import TARGETS
from targets import PAD, FLOOR
from targets import ROOT

def ref_coords(gene, ref):
    p = os.path.join(ROOT, "ligands", f"ref_{gene}_{ref}.pdb")
    return np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                     for l in open(p) if l.startswith(("ATOM", "HETATM"))])

def box(t):
    x = ref_coords(t["gene"], t["ref"])
    c = (x.max(0) + x.min(0)) / 2.0
    s = np.maximum(x.max(0) - x.min(0) + 2 * PAD, FLOOR)
    return c, s

if __name__ == "__main__":
    for t in TARGETS:
        c, s = box(t)
        print(f"{t['gene']:9s} center = {c[0]:8.3f} {c[1]:8.3f} {c[2]:8.3f}   "
              f"size = {s[0]:6.2f} {s[1]:6.2f} {s[2]:6.2f}   volume = {np.prod(s):8.0f} A^3")
