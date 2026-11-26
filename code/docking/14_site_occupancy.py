# -*- coding: utf-8 -*-
"""Classifies every sampled sildenafil binding mode as occupying the orthosteric site or not
   (>= 5 heavy atoms within 2.5 A of the co-crystallised ligand, or >= 25 % of its atoms covered),
   and reports ligand efficiency. Writes results/site_occupancy.csv."""
import os, sys, csv, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from targets import TARGETS, ROOT, SEEDS, COMPOUNDS
from boxes import ref_coords

def heavy_modes(path):
    modes, cur, aff = [], [], None
    for ln in open(path):
        if ln.startswith("REMARK VINA RESULT:"): aff = float(ln.split()[3])
        elif ln.startswith(("ATOM", "HETATM")) and not ln[77:79].strip().startswith("H"):
            cur.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        elif ln.startswith("ENDMDL"):
            modes.append((aff, np.array(cur))); cur = []
    return modes

from rdkit import Chem
NH = {c["tag"]: Chem.MolFromSmiles(c["smiles"]).GetNumHeavyAtoms() for c in COMPOUNDS}
rows = []
for cpd in COMPOUNDS:
  tag = cpd["tag"]
  for t in TARGETS:
    if not os.path.exists(os.path.join(ROOT, "results", f"{t['gene']}_{tag}_seed5.pdbqt")): continue
    ref = ref_coords(t["gene"], t["ref"])
    n_in, n_tot, best_in, best_any = 0, 0, None, None
    per_seed = []
    for s in SEEDS:
        p = os.path.join(ROOT, "results", f"{t['gene']}_{tag}_seed{s}.pdbqt")
        sb = None
        for aff, xyz in heavy_modes(p):
            d = np.linalg.norm(xyz[:, None, :] - ref[None, :, :], axis=2)
            near = int((d.min(1) <= 2.5).sum()); cov = float((d.min(0) <= 2.5).mean())
            ok = near >= 5 or cov >= 0.25
            n_tot += 1; n_in += ok
            best_any = aff if best_any is None else min(best_any, aff)
            if ok:
                best_in = aff if best_in is None else min(best_in, aff)
                sb = aff if sb is None else min(sb, aff)
        per_seed.append(sb)
    top1_in = []
    for s in SEEDS:
        aff, xyz = heavy_modes(os.path.join(ROOT, "results", f"{t['gene']}_{tag}_seed{s}.pdbqt"))[0]
        d = np.linalg.norm(xyz[:, None, :] - ref[None, :, :], axis=2)
        top1_in.append(int((d.min(1) <= 2.5).sum()) >= 5 or float((d.min(0) <= 2.5).mean()) >= 0.25)
    nh = NH[tag]
    rows.append(dict(ligand=tag, gene=t["gene"], pdb=t["pdb"], n_modes=n_tot, n_in_site=n_in,
                     pct_in_site=round(100 * n_in / n_tot, 1),
                     top_pose_in_site_seeds="%d/%d" % (sum(top1_in), len(top1_in)),
                     best_any=best_any, best_in_site=best_in if best_in is not None else "",
                     in_site_mean=(round(float(np.mean([v for v in per_seed if v is not None])), 3) if any(v is not None for v in per_seed) else ""),
                     in_site_sd=(round(float(np.std([v for v in per_seed if v is not None])), 3) if any(v is not None for v in per_seed) else ""),
                     seeds_with_site_mode=sum(v is not None for v in per_seed),
                     n_heavy=nh, ligand_efficiency=round(((best_in if best_in is not None else best_any) / nh), 3)))
with open(os.path.join(ROOT, "results", "site_occupancy.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows: print(r)
