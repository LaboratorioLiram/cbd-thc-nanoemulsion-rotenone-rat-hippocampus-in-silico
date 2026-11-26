# -*- coding: utf-8 -*-
"""PyMOL rendering: top-ranked CBD (orange) and THC (purple) poses together with the
   crystallographic reference ligand (grey) in each receptor.

   pose_<gene>.png     overview: protein as a light cartoon, ligands as sticks, pocket surface
   closeup_<gene>.png  pocket residues as sticks; residues that PLIP reports as hydrogen-bonded to
                       CBD or THC are labelled; hydrogen bonds are dashed lines
   redock_<gene>.png   crystallographic ligand (grey) vs the top-ranked redocked pose (blue)
"""
import os, sys, csv, glob, subprocess, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from targets import TARGETS, COMPOUNDS, ROOT
import pymol
pymol.finish_launching(["pymol", "-qc"])
from pymol import cmd

PNG = os.path.join(ROOT, "figures", "panels")
os.makedirs(PNG, exist_ok=True)
COF = "HEM+FAD+ZN+GSH"
COLOR = {"cbd": [0.835, 0.369, 0.0], "thc": [0.416, 0.239, 0.604], "ref": [0.55, 0.55, 0.55]}

HBRES = collections.defaultdict(set)      # gene -> {(resnr, chain)}
with open(os.path.join(ROOT, "results", "interactions_all.csv"), encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        if r["ligand"] in [c["nome"] for c in COMPOUNDS] and r["kind"] == "Hydrogen bond":
            HBRES[r["gene"]].add((int(r["resnr"]), r["reschain"]))


def setup():
    cmd.reinitialize()
    cmd.bg_color("white")
    for k, v in COLOR.items():
        cmd.set_color("c_" + k, v)
    cmd.set("ray_opaque_background", 1)
    cmd.set("ray_shadows", 0)
    cmd.set("antialias", 2)
    cmd.set("ray_trace_mode", 0)
    cmd.set("depth_cue", 0)
    cmd.set("specular", 0.2)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("cartoon_side_chain_helper", 1)
    cmd.set("stick_radius", 0.16)
    cmd.set("dash_width", 3.0)
    cmd.set("dash_gap", 0.30)
    cmd.set("label_size", 18)
    cmd.set("label_color", "black")
    cmd.set("label_font_id", 7)
    cmd.set("label_outline_color", "white")
    cmd.set("label_position", [0.0, 2.0, 12.0])
    cmd.set("label_z_target", 0)
    cmd.set("surface_quality", 1)
    cmd.set("transparency_mode", 2)
    cmd.set("valence", 0)
    cmd.set("two_sided_lighting", 1)


def load(t, closeup=False):
    g = t["gene"]
    cmd.load(os.path.join(ROOT, "receptors", "%s_%s_recH.pdb" % (g, t["pdb"])), "rec")
    for c in COMPOUNDS:
        cmd.load(os.path.join(ROOT, "results", "complexes", "%s_%s_lig.pdb" % (g, c["tag"])), c["tag"])
    cmd.load(os.path.join(ROOT, "ligands", "ref_%s_%s.pdb" % (g, t["ref"])), "ref")
    cmd.hide("everything")
    cmd.show("cartoon", "rec and polymer")
    cmd.color("0xDCE6F2", "rec and polymer")
    cmd.set("cartoon_transparency", 0.35 if not closeup else 0.6)

    for tag in ("cbd", "thc", "ref"):
        cmd.show("sticks", tag)
        cmd.color("c_" + tag, "%s and elem C" % tag)
        cmd.util.cnc(tag)
        cmd.set("stick_radius", 0.27 if tag != "ref" else 0.17, tag)
    cmd.hide("everything", "hydro")

    if cmd.count_atoms("rec and resn %s" % COF):
        cmd.show("sticks", "rec and resn %s" % COF)
        cmd.color("grey40", "rec and resn %s and elem C" % COF)
        cmd.util.cnc("rec and resn %s" % COF)
        cmd.set("stick_radius", 0.12, "rec and resn %s" % COF)

    cmd.select("pocket", "byres (rec and polymer within 4.5 of (cbd or thc or ref))")
    cmd.show("sticks", "pocket and sidechain")
    cmd.color("grey75", "pocket and elem C")
    cmd.set("stick_radius", 0.12, "pocket")
    cmd.hide("everything", "hydro")
    if not closeup:
        cmd.select("surfsel", "byres (rec and polymer within 7 of (cbd or thc or ref))")
        cmd.show("surface", "surfsel")
        cmd.set("surface_color", "white", "surfsel")
        cmd.set("transparency", 0.62, "surfsel")
    for tag in ("cbd", "thc"):
        nm = "hb_" + tag
        cmd.distance(nm, tag, "rec and (elem N+O)", 3.5, mode=2)
        cmd.hide("labels", nm)
        cmd.color("c_" + tag, nm)


for t in TARGETS:
    g = t["gene"]
    needed = [os.path.join(ROOT, "results", "complexes", "%s_%s_lig.pdb" % (g, c["tag"])) for c in COMPOUNDS]
    if not all(os.path.exists(p) for p in needed):
        print("skip", g, "(no poses)"); continue
    setup(); load(t)
    cmd.orient("cbd or thc or ref")
    cmd.zoom("cbd or thc or ref", 9.0)
    cmd.clip("slab", 40, "cbd or thc or ref")
    cmd.ray(1500, 1250)
    cmd.png(os.path.join(PNG, "pose_%s.png" % g), dpi=300)

    setup(); load(t, closeup=True)
    for n, ch in sorted(HBRES[g]):
        sel = "rec and chain %s and resi %d and (elem N+O) and (all within 3.7 of (cbd or thc))" % (ch, n)
        if cmd.count_atoms(sel) == 0:
            sel = "rec and chain %s and resi %d and name CA" % (ch, n)
        cmd.select("lblsel", sel)
        cmd.label("(first lblsel)", '"%s%s" % (resn.title(), resi)')
    cmd.orient("cbd or thc or ref")
    cmd.zoom("cbd or thc or ref", 6.0)
    cmd.clip("slab", 20, "cbd or thc or ref")
    cmd.ray(1600, 1350)
    cmd.png(os.path.join(PNG, "closeup_%s.png" % g), dpi=300)
    print("rendered", g, len(HBRES[g]), "H-bond residues labelled", flush=True)

# ---- redocking validation overlays ------------------------------------------
OB = os.path.join(os.path.dirname(__import__("openbabel").__file__), "bin", "obabel.exe")
for t in TARGETS:
    g = t["gene"]
    best, bf = 1e9, None
    for f in glob.glob(os.path.join(ROOT, "results", "%s_ref_%s_seed*.pdbqt" % (g, t["ref"]))):
        for ln in open(f):
            if ln.startswith("REMARK VINA RESULT:"):
                a = float(ln.split(":")[1].split()[0])
                if a < best:
                    best, bf = a, f
                break
    if bf is None:
        continue
    out = os.path.join(ROOT, "results", "complexes", "%s_refdock_top.pdb" % g)
    subprocess.run([OB, bf, "-O", out, "-f", "1", "-l", "1"], capture_output=True)
    setup()
    cmd.load(os.path.join(ROOT, "ligands", "ref_%s_%s.pdb" % (g, t["ref"])), "cry")
    cmd.load(out, "dock")
    cmd.hide("everything")
    cmd.show("sticks", "cry or dock")
    cmd.color("grey50", "cry and elem C")
    cmd.color("marine", "dock and elem C")
    cmd.util.cnc("cry or dock")
    cmd.set("stick_radius", 0.14)
    cmd.hide("everything", "hydro")
    cmd.orient("cry")
    cmd.zoom("cry", 1.8)
    cmd.ray(1200, 1000)
    cmd.png(os.path.join(PNG, "redock_%s.png" % g), dpi=300)
    print("overlay", g, flush=True)
print("done")
