# -*- coding: utf-8 -*-
"""Site occupancy and scores of CBD/THC docked with Vinardo, against the Vinardo redocking of the reference ligand."""
import os, sys, csv, glob
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from targets import TARGETS, COMPOUNDS, ROOT, SEEDS
from boxes import ref_coords
from rdkit import Chem
RES = os.path.join(ROOT, "results_vinardo")
NH = {c["tag"]: Chem.MolFromSmiles(c["smiles"]).GetNumHeavyAtoms() for c in COMPOUNDS}

def modes(path):
    out, cur, aff = [], [], None
    for ln in open(path):
        if ln.startswith("REMARK VINA RESULT:"): aff = float(ln.split()[3])
        elif ln.startswith(("ATOM", "HETATM")) and not ln[77:79].strip().startswith("H"):
            cur.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        elif ln.startswith("ENDMDL"): out.append((aff, np.array(cur))); cur = []
    return out

rows = []
for t in TARGETS:
    g = t["gene"]
    if not os.path.exists(os.path.join(RES, f"{g}_cbd_seed5.pdbqt")): continue
    ref = ref_coords(g, t["ref"])
    refs = [modes(os.path.join(RES, f"{g}_ref_{t['ref']}_seed{s}.pdbqt"))[0][0] for s in SEEDS]
    for c in COMPOUNDS:
        tag = c["tag"]; n_in = n_tot = 0; per_seed = []; best_in = None
        for s in SEEDS:
            sb = None
            for aff, xyz in modes(os.path.join(RES, f"{g}_{tag}_seed{s}.pdbqt")):
                d = np.linalg.norm(xyz[:, None, :] - ref[None, :, :], axis=2)
                ok = int((d.min(1) <= 2.5).sum()) >= 5 or float((d.min(0) <= 2.5).mean()) >= 0.25
                n_tot += 1; n_in += ok
                if ok:
                    best_in = aff if best_in is None else min(best_in, aff); sb = aff if sb is None else min(sb, aff)
            per_seed.append(sb)
        v = [x for x in per_seed if x is not None]
        rows.append(dict(ligand=tag, gene=g, pdb=t["pdb"], pct_in_site=round(100 * n_in / n_tot, 1), best_in_site=best_in if best_in is not None else "",
                         in_site_mean=round(float(np.mean(v)), 3) if v else "", in_site_sd=round(float(np.std(v)), 3) if v else "",
                         ref_mean=round(float(np.mean(refs)), 3), ref_best=min(refs), n_heavy=NH[tag],
                         ligand_efficiency=round(best_in / NH[tag], 3) if best_in is not None else ""))
with open(os.path.join(ROOT, "results_vinardo", "vinardo_site_occupancy.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows: print(r["ligand"], r["gene"], r["pct_in_site"], r["in_site_mean"], r["best_in_site"], "ref", r["ref_mean"], r["ref_best"])
