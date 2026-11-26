# -*- coding: utf-8 -*-
"""Redocking validation: symmetry-corrected heavy-atom RMSD between the redocked poses of the
   co-crystallised ligand and its crystallographic pose (obrms, no superposition)."""
import os, re, sys, csv, glob, subprocess, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from targets import TARGETS, ROOT, SEEDS

from targets import ROOT
OBBIN = os.path.join(os.path.dirname(__import__("openbabel").__file__), "bin")
OBRMS, OBABEL = os.path.join(OBBIN, "obrms.exe"), os.path.join(OBBIN, "obabel.exe")
TMP = os.path.join(ROOT, "results", "tmp"); os.makedirs(TMP, exist_ok=True)

def rmsd_series(crystal_pdb, pose_pdbqt):
    multi = os.path.join(TMP, os.path.basename(pose_pdbqt).replace(".pdbqt", ".pdb"))
    subprocess.run([OBABEL, pose_pdbqt, "-O", multi], capture_output=True)
    r = subprocess.run([OBRMS, crystal_pdb, multi], capture_output=True, text=True)
    vals = []
    for ln in r.stdout.splitlines():
        m = re.search(r"([-\d.]+|inf|nan)\s*$", ln.strip())
        if m and ln.startswith("RMSD"):
            try: vals.append(float(m.group(1)))
            except ValueError: vals.append(float("nan"))
    return vals

rows = []
print(f"{'Target':10s} {'PDB':5s} {'Ligand':6s} {'top-pose RMSD per seed (A)':38s} {'mean':>6s} {'best-in-20':>11s}")
for t in TARGETS:
    cry = os.path.join(ROOT, "ligands", f"ref_{t['gene']}_{t['ref']}.pdb")
    tops, allv = [], []
    for seed in SEEDS:
        f = os.path.join(ROOT, "results", f"{t['gene']}_ref_{t['ref']}_seed{seed}.pdbqt")
        if not os.path.exists(f): continue
        v = rmsd_series(cry, f)
        if v: tops.append(v[0]); allv += v
    if not tops: print(f"{t['gene']:10s} -- missing --"); continue
    rows.append(dict(gene=t["gene"], pdb=t["pdb"], species=t["species"], ref=t["ref"],
                     ref_name=t["ref_name"], n_seeds=len(tops),
                     rmsd_top_mean=round(st.mean(tops), 2),
                     rmsd_top_sd=round(st.pstdev(tops), 2) if len(tops) > 1 else 0.0,
                     rmsd_top_best=round(min(tops), 2), rmsd_best_any_mode=round(min(allv), 2),
                     passes=st.mean(tops) <= 2.0))
    print(f"{t['gene']:10s} {t['pdb']:5s} {t['ref']:6s} "
          f"{' '.join('%5.2f' % x for x in tops):38s} {st.mean(tops):6.2f} {min(allv):11.2f}"
          f"   {"PASS" if st.mean(tops) <= 2.0 else "FAIL"}")

with open(os.path.join(ROOT, "results", "validation_rmsd.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("\nCriterion: top-ranked redocked pose within 2.0 A of the crystallographic pose.")
