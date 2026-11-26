# -*- coding: utf-8 -*-
"""Redocking of the co-crystallised ligand with alternative protocols.
   usage: python 16_redock_variants.py VARIANT [gene1,gene2,...]
   variants: vinardo30 | vina_tight | vinardo_tight
   Results: results/<gene>_ref_<ccd>_<variant>_seed<n>.pdbqt ; table: results/redock_<variant>.csv
"""
import os, sys, csv, re, subprocess, time, statistics as st
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from targets import TARGETS, ROOT, VINA, SEEDS, CPU
from boxes import ref_coords

VAR = sys.argv[1]
ONLY = set(sys.argv[2].split(",")) if len(sys.argv) > 2 else None
RES = os.path.join(ROOT, "results"); TMP = os.path.join(RES, "tmp_" + VAR); os.makedirs(TMP, exist_ok=True)
OBBIN = os.path.join(os.path.dirname(__import__("openbabel").__file__), "bin")
OBRMS, OBABEL = os.path.join(OBBIN, "obrms.exe"), os.path.join(OBBIN, "obabel.exe")

CFG = {"vinardo30": dict(scoring="vinardo", tight=False, exh=32),
       "vina_tight": dict(scoring="vina", tight=True, exh=64),
       "vinardo_tight": dict(scoring="vinardo", tight=True, exh=64)}[VAR]


def box_for(t):
    x = ref_coords(t["gene"], t["ref"])
    c = (x.max(0) + x.min(0)) / 2.0
    ext = x.max(0) - x.min(0)
    if CFG["tight"]:
        s = np.maximum(ext + 2 * 4.0, 20.0)
    else:
        s = np.maximum(ext + 2 * 5.0, 30.0)
    return c, s


def rmsd_series(crystal_pdb, pose_pdbqt):
    multi = os.path.join(TMP, os.path.basename(pose_pdbqt).replace(".pdbqt", ".pdb"))
    subprocess.run([OBABEL, pose_pdbqt, "-O", multi], capture_output=True)
    r = subprocess.run([OBRMS, crystal_pdb, multi], capture_output=True, text=True)
    vals = []
    for ln in r.stdout.splitlines():
        m = re.search(r"([-\d.]+|inf|nan)\s*$", ln.strip())
        if m and ln.startswith("RMSD"):
            try: vals.append(float(m.group(1)))
            except ValueError: pass
    return vals


rows = []
for t in TARGETS:
    if ONLY and t["gene"] not in ONLY: continue
    g, ref = t["gene"], t["ref"]
    c, s = box_for(t)
    rec = os.path.join(ROOT, "receptors", f"{g}_{t['pdb']}_rec.pdbqt")
    lig = os.path.join(ROOT, "ligands", f"ref_{g}_{ref}.pdbqt")
    cry = os.path.join(ROOT, "ligands", f"ref_{g}_{ref}.pdb")
    tops, scores = [], []
    for seed in SEEDS:
        out = os.path.join(RES, f"{g}_ref_{ref}_{VAR}_seed{seed}.pdbqt")
        if not os.path.exists(out):
            cmd = [VINA, "--receptor", rec, "--ligand", lig, "--scoring", CFG["scoring"],
                   "--center_x", f"{c[0]:.3f}", "--center_y", f"{c[1]:.3f}", "--center_z", f"{c[2]:.3f}",
                   "--size_x", f"{s[0]:.2f}", "--size_y", f"{s[1]:.2f}", "--size_z", f"{s[2]:.2f}",
                   "--exhaustiveness", str(CFG["exh"]), "--num_modes", "20", "--seed", str(seed), "--cpu", str(CPU), "--out", out]
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode != 0:
                print("FAIL", g, seed, r.stderr[-200:], flush=True); continue
        v = rmsd_series(cry, out)
        sc = [float(l.split()[3]) for l in open(out) if l.startswith("REMARK VINA RESULT:")]
        if v: tops.append(v[0]); scores.append(sc[0])
    if not tops: continue
    rows.append(dict(gene=g, pdb=t["pdb"], ref=ref, variant=VAR, n_seeds=len(tops), rmsd_top_mean=round(st.mean(tops), 2),
                     rmsd_top_sd=round(st.pstdev(tops), 2), rmsd_top_best=round(min(tops), 2), score_mean=round(st.mean(scores), 2),
                     passes=st.mean(tops) <= 2.0))
    print("%-12s %-5s %-14s %5.2f ± %4.2f  best %5.2f  %s" % (g, t["pdb"], VAR, st.mean(tops), st.pstdev(tops), min(tops),
                                                               "PASS" if st.mean(tops) <= 2.0 else "FAIL"), flush=True)
    with open(os.path.join(RES, f"redock_{VAR}.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
