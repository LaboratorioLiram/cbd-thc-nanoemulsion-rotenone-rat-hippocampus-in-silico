# -*- coding: utf-8 -*-
"""Docking of CBD and THC with the Vinardo scoring function (5 seeds), for the structures validated with it.
   Writes results_vinardo/<gene>_<tag>_seed<n>.pdbqt (+ copies of the Vinardo redocking runs of the reference ligand)."""
import os, sys, csv, shutil, subprocess, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from targets import TARGETS, COMPOUNDS, ROOT, VINA, SEEDS, EXH, MODES, CPU
from boxes import box
GENES = sys.argv[1].split(",")
RES = os.path.join(ROOT, "results"); OUT = os.path.join(ROOT, "results_vinardo"); os.makedirs(OUT, exist_ok=True)
for t in TARGETS:
    if t["gene"] not in GENES: continue
    g = t["gene"]; c, s = box(t)
    for sd in SEEDS:   # reference ligand: Vinardo redocking runs
        src = os.path.join(RES, f"{g}_ref_{t['ref']}_vinardo30_seed{sd}.pdbqt")
        dst = os.path.join(OUT, f"{g}_ref_{t['ref']}_seed{sd}.pdbqt")
        if os.path.exists(src) and not os.path.exists(dst): shutil.copy(src, dst)
    for cpd in COMPOUNDS:
        for sd in SEEDS:
            out = os.path.join(OUT, f"{g}_{cpd['tag']}_seed{sd}.pdbqt")
            if os.path.exists(out): continue
            t0 = time.time()
            r = subprocess.run([VINA, "--receptor", os.path.join(ROOT, "receptors", f"{g}_{t['pdb']}_rec.pdbqt"),
                                "--ligand", os.path.join(ROOT, "ligands", f"compound_{cpd['tag']}.pdbqt"), "--scoring", "vinardo",
                                "--center_x", f"{c[0]:.3f}", "--center_y", f"{c[1]:.3f}", "--center_z", f"{c[2]:.3f}",
                                "--size_x", f"{s[0]:.2f}", "--size_y", f"{s[1]:.2f}", "--size_z", f"{s[2]:.2f}",
                                "--exhaustiveness", str(EXH), "--num_modes", str(MODES), "--seed", str(sd), "--cpu", str(CPU), "--out", out],
                               capture_output=True, text=True)
            sc = [float(l.split()[3]) for l in open(out) if l.startswith("REMARK VINA RESULT:")][:1] if os.path.exists(out) else []
            print(f"{g}_{cpd['tag']}_seed{sd} best={sc[0] if sc else 'NA'} {time.time()-t0:.0f}s", flush=True)
print("done")
