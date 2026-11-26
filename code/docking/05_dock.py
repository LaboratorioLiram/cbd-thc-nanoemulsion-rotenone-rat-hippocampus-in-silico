# -*- coding: utf-8 -*-
"""AutoDock Vina 1.2.7 docking: redocking of the co-crystallised ligand (validation)
   and docking of sildenafil, 5 independent runs per ligand/target."""
import os, sys, csv, time, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from targets import TARGETS, COMPOUNDS
from boxes import box

from targets import ROOT
from targets import VINA
RES  = os.path.join(ROOT, "results"); LOGS = os.path.join(ROOT, "logs")
for d in (RES, LOGS): os.makedirs(d, exist_ok=True)
from targets import SEEDS, EXH, MODES, CPU

def modes_from(pdbqt):
    out = []
    for ln in open(pdbqt):
        if ln.startswith("REMARK VINA RESULT:"):
            out.append([float(v) for v in ln.split(":")[1].split()])
    return out

# targets whose reference ligand was not reproduced are not docked with the test compounds (alternatives only)
FAILED = set()
_vp = os.path.join(RES, "validation_rmsd.csv")
if os.path.exists(_vp):
    with open(_vp, encoding="utf-8") as _fh:
        for _r in csv.DictReader(_fh):
            if _r["passes"] != "True":
                FAILED.add(_r["gene"])

rows = []
for t in TARGETS:
    c, s = box(t)
    jobs = [(c["tag"], os.path.join(ROOT, "ligands", "compound_%s.pdbqt" % c["tag"])) for c in COMPOUNDS]
    jobs.append((f"ref_{t['ref']}", os.path.join(ROOT, "ligands", f"ref_{t['gene']}_{t['ref']}.pdbqt")))
    if os.environ.get("REFONLY"):
        jobs = jobs[-1:]
    elif t["gene"] in FAILED and not all(os.path.exists(os.path.join(RES, f"{t['gene']}_{c['tag']}_seed{SEEDS[-1]}.pdbqt")) for c in COMPOUNDS):
        jobs = jobs[-1:]       # failed validation: no compound docking needed
    for lname, lpath in jobs:
        for seed in SEEDS:
            tag = f"{t['gene']}_{lname}_seed{seed}"
            out = os.path.join(RES, tag + ".pdbqt")
            log = os.path.join(LOGS, tag + ".log")
            if not os.path.exists(out):
                cmd = [VINA, "--receptor", os.path.join(ROOT, "receptors", f"{t['gene']}_{t['pdb']}_rec.pdbqt"),
                       "--ligand", lpath,
                       "--center_x", f"{c[0]:.3f}", "--center_y", f"{c[1]:.3f}", "--center_z", f"{c[2]:.3f}",
                       "--size_x", f"{s[0]:.2f}", "--size_y", f"{s[1]:.2f}", "--size_z", f"{s[2]:.2f}",
                       "--exhaustiveness", str(EXH), "--num_modes", str(MODES),
                       "--seed", str(seed), "--cpu", str(CPU), "--out", out]
                t0 = time.time()
                r = subprocess.run(cmd, capture_output=True, text=True)
                open(log, "w").write(r.stdout + "\n" + r.stderr)
                if r.returncode != 0:
                    print("FAIL", tag, r.stderr[-300:], flush=True); continue
                el = time.time() - t0
            else:
                el = float("nan")
            md = modes_from(out)
            for i, (aff, lb, ub) in enumerate(md, 1):
                rows.append(dict(gene=t["gene"], pdb=t["pdb"], species=t["species"], ligand=lname,
                                 seed=seed, mode=i, affinity=aff, rmsd_lb=lb, rmsd_ub=ub))
            print(f"{tag:38s} best={md[0][0]:7.2f} kcal/mol  modes={len(md)}  {el:5.1f}s", flush=True)

if os.environ.get("ONLY"):
    print("partial run (ONLY): all_modes.csv not rewritten"); sys.exit(0)
with open(os.path.join(RES, "all_modes.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("\nwrote", os.path.join(RES, "all_modes.csv"), len(rows), "rows")
