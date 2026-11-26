# -*- coding: utf-8 -*-
"""Docking / redocking figures with COLOURED PROTEINS (PyMOL + matplotlib).

Inputs (all inside the repository root):
  supplementary_tables/     tables S11 (redocking), S13/S14 (docking, PLIP), S15 (PLIP), S18 (reference scores)
  docking_files/            receptors_prepared, poses_best_in_site, vina_outputs

Outputs (in this folder):
  panels/pose_<gene>.png      overview: protein as rainbow cartoon (N-term blue -> C-term red),
                              coloured pocket surface, CBD (orange), THC (purple), crystallographic ligand (grey)
  panels/closeup_<gene>.png   pocket residues as coloured sticks; H-bonded residues (PLIP) labelled
  panels/redock_<gene>.png    crystallographic ligand (grey) vs best redocked pose (magenta) inside the coloured protein
  Figure12_docking_poses_coloured.*  /  Figure13_binding_site_detail_coloured.*  /  FigureS1_redocking_overlays_coloured.*

Usage:  python make_color_figures.py [render|assemble|all] [gene ...]
"""
import os, sys, csv, glob, subprocess, collections

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
SUP = os.path.join(ROOT, "supplementary_tables")
DOCK = os.path.join(ROOT, "docking_files")
REC = os.path.join(DOCK, "receptors_prepared")
POSES = os.path.join(DOCK, "poses_best_in_site")
VINA = os.path.join(DOCK, "vina_outputs")
PAN = os.path.join(HERE, "panels")
LIGX = os.path.join(HERE, "crystal_ligands")   # crystallographic ligands extracted from RCSB (variants without a pose in the package)
os.makedirs(PAN, exist_ok=True)

# ligand colours (same as in the manuscript figures)
COLOR = {"cbd": [0.835, 0.369, 0.0], "thc": [0.416, 0.239, 0.604], "ref": [0.55, 0.55, 0.55],
         "cry": [0.55, 0.55, 0.55], "dock": [0.90, 0.10, 0.62]}
# soft rainbow for the protein (blue -> cyan -> green -> yellow -> red)
SPECTRUM = ["p_blue", "p_cyan", "p_green", "p_lime", "p_yellow", "p_orange", "p_red"]
PALETTE = {"p_blue": [0.20, 0.35, 0.80], "p_cyan": [0.15, 0.70, 0.80], "p_green": [0.25, 0.72, 0.40],
           "p_lime": [0.62, 0.80, 0.25], "p_yellow": [0.96, 0.80, 0.25], "p_orange": [0.93, 0.55, 0.25],
           "p_red": [0.82, 0.25, 0.28]}
COF = "HEM+FAD+ZN+GSH"


def read(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


S11 = read(os.path.join(SUP, "TableS11_redocking_validation_all_structures.csv"))
S13 = {(r["ligand"], r["gene"]): r for r in read(os.path.join(SUP, "TableS13_docking_site_occupancy_and_scores.csv"))}
S14 = {(r["ligand"], r["gene"]): r for r in read(os.path.join(SUP, "TableS14_PLIP_interaction_summary.csv"))}
S18 = {r["gene"]: r for r in read(os.path.join(SUP, "TableS18_docking_scores_Vina_and_Vinardo.csv"))}
S15 = read(os.path.join(SUP, "TableS15_PLIP_all_interactions.csv"))
INFO = {r["gene"]: r for r in S11}
GENES = [r["gene"] for r in S11]                                            # manuscript order (21 structures)
VALID = [g for g in GENES if INFO[g]["validated_with_code"] in ("A", "B")]  # validated with Vina (= Figure 12)
POSE_GENES = [g for g in GENES if os.path.exists(os.path.join(POSES, "%s_cbd_lig.pdb" % g))]
NM = lambda g: g.split("-")[0]

HBRES = collections.defaultdict(set)    # gene -> {(resnr, chain)}
for r in S15:
    if r["ligand"] in ("Cannabidiol", "Delta9-tetrahydrocannabinol") and r["kind"] == "Hydrogen bond":
        HBRES[r["gene"]].add((int(r["resnr"]), r["reschain"]))


# ============================================================ PyMOL
def pymol_start():
    import pymol
    pymol.finish_launching(["pymol", "-qc"])
    from pymol import cmd
    return cmd


def setup(cmd):
    cmd.reinitialize()
    cmd.bg_color("white")
    for k, v in COLOR.items():
        cmd.set_color("c_" + k, v)
    for k, v in PALETTE.items():
        cmd.set_color(k, v)
    for k, v in dict(ray_opaque_background=1, ray_shadows=0, antialias=2, ray_trace_mode=0, depth_cue=0,
                     specular=0.25, cartoon_fancy_helices=1, cartoon_smooth_loops=1, cartoon_side_chain_helper=1,
                     stick_radius=0.16, dash_width=3.0, dash_gap=0.30, label_size=22, label_color="black",
                     label_font_id=7, label_outline_color="white", label_z_target=0, surface_quality=1,
                     transparency_mode=2, valence=0, two_sided_lighting=1, cartoon_oval_length=1.4,
                     cartoon_loop_radius=0.28).items():
        cmd.set(k, v)
    cmd.set("label_position", [0.0, 2.0, 12.0])


def load_receptor(cmd, g):
    cmd.load(os.path.join(REC, "%s_%s_recH.pdb" % (g, INFO[g]["pdb"])), "rec")
    cmd.hide("everything")
    cmd.show("cartoon", "rec and polymer")
    cmd.spectrum("count", " ".join(SPECTRUM), "rec")      # proteina colorida N->C
    cmd.util.cnc("rec")                                   # heteroatoms by element, carbons keep their colour


def style_ligand(cmd, name, key, radius):
    cmd.show("sticks", name)
    cmd.color("c_" + key, "%s and elem C" % name)
    cmd.util.cnc(name)
    cmd.set("stick_radius", radius, name)


def cofactors(cmd):
    if cmd.count_atoms("rec and resn %s" % COF):
        cmd.show("sticks", "rec and resn %s" % COF)
        cmd.color("grey40", "rec and resn %s and elem C" % COF)
        cmd.util.cnc("rec and resn %s" % COF)
        cmd.set("stick_radius", 0.12, "rec and resn %s" % COF)


def load_poses(cmd, g, closeup=False):
    load_receptor(cmd, g)
    for tag in ("cbd", "thc", "ref"):
        cmd.load(os.path.join(POSES, "%s_%s_lig.pdb" % (g, tag)), tag)
    cmd.set("cartoon_transparency", 0.35 if not closeup else 0.5)
    for tag in ("cbd", "thc", "ref"):
        style_ligand(cmd, tag, tag, 0.27 if tag != "ref" else 0.17)
    cofactors(cmd)
    cmd.select("pocket", "byres (rec and polymer within 4.5 of (cbd or thc or ref))")
    cmd.show("sticks", "pocket and sidechain")
    cmd.set("stick_radius", 0.13, "pocket")
    if not closeup:
        cmd.select("surfsel", "byres (rec and polymer within 7 of (cbd or thc or ref))")
        cmd.show("surface", "surfsel")
        cmd.set("surface_color", "white", "surfsel")
        cmd.set("transparency", 0.78, "surfsel")
    cmd.hide("everything", "hydro")
    for tag in ("cbd", "thc"):
        nm = "hb_" + tag
        cmd.distance(nm, tag, "rec and (elem N+O)", 3.5, mode=2)
        cmd.hide("labels", nm)
        cmd.color("c_" + tag, nm)


def render_pose(cmd, g):
    setup(cmd); load_poses(cmd, g)
    cmd.orient("cbd or thc or ref")
    cmd.zoom("cbd or thc or ref", 9.0)
    cmd.clip("slab", 26, "cbd or thc or ref")
    cmd.ray(1800, 1500)
    cmd.png(os.path.join(PAN, "pose_%s.png" % g), dpi=300)


def render_closeup(cmd, g):
    setup(cmd); load_poses(cmd, g, closeup=True)
    for n, ch in sorted(HBRES[g]):
        sel = "rec and chain %s and resi %d and (elem N+O) and (all within 3.7 of (cbd or thc))" % (ch, n)
        if cmd.count_atoms(sel) == 0:
            sel = "rec and chain %s and resi %d and name CA" % (ch, n)
        cmd.select("lblsel", sel)
        cmd.label("(first lblsel)", '"%s%s" % (resn.title(), resi)')
    cmd.orient("cbd or thc or ref")
    cmd.zoom("cbd or thc or ref", 6.0)
    cmd.clip("slab", 18, "cbd or thc or ref")
    cmd.ray(1800, 1500)
    cmd.png(os.path.join(PAN, "closeup_%s.png" % g), dpi=300)


def best_redock_file(g):
    ref = INFO[g]["ref"]
    best, bf = 1e9, None
    for f in glob.glob(os.path.join(VINA, "%s_ref_%s_seed*.pdbqt" % (g, ref))):
        for ln in open(f):
            if ln.startswith("REMARK VINA RESULT:"):
                a = float(ln.split(":")[1].split()[0])
                if a < best:
                    best, bf = a, f
                break
    return bf


def crystal_file(g):
    for d in (POSES, LIGX):
        p = os.path.join(d, "%s_ref_lig.pdb" % g)
        if os.path.exists(p):
            return p
    return None


def render_redock(cmd, g):
    bf = best_redock_file(g)
    cf = crystal_file(g)
    if bf is None or cf is None:
        print("skip redock", g, "(no crystallographic ligand in receptor coordinates)"); return
    setup(cmd); load_receptor(cmd, g)
    cmd.load(cf, "cry")                                             # pose cristalografica
    cmd.load(bf, "dock")                                            # best redocked pose (1st model)
    cmd.set("cartoon_transparency", 0.55)
    style_ligand(cmd, "cry", "cry", 0.22)
    style_ligand(cmd, "dock", "dock", 0.22)
    cofactors(cmd)
    cmd.select("pocket", "byres (rec and polymer within 5 of (cry or dock))")
    cmd.show("sticks", "pocket and sidechain")
    cmd.set("stick_radius", 0.10, "pocket")
    cmd.hide("everything", "hydro")
    cmd.orient("cry or dock")
    cmd.zoom("cry or dock", 7.0)
    cmd.clip("slab", 18, "cry or dock")
    cmd.ray(1800, 1500)
    cmd.png(os.path.join(PAN, "redock_%s.png" % g), dpi=300)


def render(genes=None):
    cmd = pymol_start()
    for g in (genes or GENES):
        if g in POSE_GENES:
            render_pose(cmd, g); render_closeup(cmd, g)
        render_redock(cmd, g)
        print("rendered", g, flush=True)


# ============================================================ matplotlib (montagem)
def assemble():
    import numpy as np
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.image as mpimg
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                         "font.size": 9, "text.color": "#111111", "savefig.dpi": 300, "figure.dpi": 150})
    C = {"cbd": "#D55E00", "thc": "#6A3D9A", "ref": "#8c8c8c", "dock": "#E61A9E"}

    def save(fig, name):
        for ext in ("png", "tiff", "pdf"):
            kw = dict(bbox_inches="tight")
            if ext == "tiff":
                kw["pil_kwargs"] = {"compression": "tiff_lzw"}
            fig.savefig(os.path.join(HERE, "%s.%s" % (name, ext)), dpi=300, **kw)
        print("saved", name)

    def grid(genes, prefix, ncols, figw, rowh, titlefn, fs=8.2):
        nrows = int(np.ceil(len(genes) / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(figw, rowh * nrows), layout="constrained")
        axes = np.atleast_1d(axes).ravel()
        for a in axes:
            a.set_axis_off()
        for k, (a, g) in enumerate(zip(axes, genes)):
            p = os.path.join(PAN, "%s_%s.png" % (prefix, g))
            if os.path.exists(p):
                a.imshow(mpimg.imread(p))
            a.set_title(chr(65 + k) + "  " + titlefn(g), fontsize=fs, loc="left", pad=3)
        return fig

    f1 = lambda x: ("%.1f" % x).replace("-", "−")
    short = {"Tetrahydrocannabinol": "THC (crystal)", "Cannabidiol": "CBD (crystal)", "Safinamide analogue": "safinamide analog"}

    def t12(g):
        sc = lambda tag: f1(float(S13[(tag, g)]["best_in_site"])) if S13[(tag, g)]["best_in_site"] != "" else "n/a"
        nm = INFO[g]["ref_name"]
        return "%s (%s)\nCBD %s · THC %s · %s %s kcal mol$^{-1}$" % (
            NM(g), INFO[g]["pdb"], sc("cbd"), sc("thc"), short.get(nm, nm), f1(float(S18[g]["ref_vina_best"])))

    leg_lig = [Patch(fc=C["cbd"], label="CBD (best mode in the site)"), Patch(fc=C["thc"], label="THC (best mode in the site)"),
               Patch(fc=C["ref"], label="Co-crystallized ligand")]
    rainbow = np.linspace(0, 1, 256)[None, :]
    from matplotlib.colors import LinearSegmentedColormap
    cm = LinearSegmentedColormap.from_list("p", [PALETTE[k] for k in SPECTRUM])

    def add_legend(fig, extra):
        fig.legend(handles=leg_lig + extra, loc="outside lower center", ncol=4, frameon=False, fontsize=9)
        # N->C bar of the protein
        ax = fig.add_axes([0.80, 0.003, 0.17, 0.006]); ax.imshow(rainbow, aspect="auto", cmap=cm)
        ax.set_axis_off(); fig.text(0.795, 0.0055, "N", ha="right", va="center", fontsize=8)
        fig.text(0.975, 0.0055, "C", ha="left", va="center", fontsize=8)

    # --- Figure 12 (poses in the validated receptors)
    V = [g for g in VALID if g in POSE_GENES]
    fig = grid(V, "pose", 3, 15.5, 5.0, t12)
    add_legend(fig, [Patch(fc=cm(0.5), label="Receptor, rainbow cartoon (N → C)")])
    save(fig, "Figure12_docking_poses_coloured"); plt.close(fig)

    # --- Figure 13 (binding-site detail; same 6 targets chosen by shared residues)
    sc_g = lambda g: max(float(S14[(t, g)]["pct_shared"]) for t in ("cbd", "thc") if (t, g) in S14)
    DET = sorted(V, key=lambda g: -sc_g(g))[:6]

    def t13(g):
        out = []
        for tag, lab in (("cbd", "CBD"), ("thc", "THC")):
            s = S14[(tag, g)]
            out.append("%s: %s H-bonds, %s/%s ref. residues" % (lab, s["hbonds"], s["n_shared"], s["n_res_ref"]))
        return "%s (%s)\n%s" % (NM(g), INFO[g]["pdb"], " · ".join(out))
    fig = grid(DET, "closeup", 3, 15.5, 5.4, t13)
    fig.legend(handles=[Patch(fc=C["cbd"], label="CBD"), Patch(fc=C["thc"], label="THC"), Patch(fc=C["ref"], label="Co-crystallized ligand"),
                        Line2D([], [], color="#111111", ls=":", label="hydrogen bond (≤ 3.5 Å); residues labelled")],
               loc="outside lower center", ncol=4, frameon=False, fontsize=9)
    save(fig, "Figure13_binding_site_detail_coloured"); plt.close(fig)

    # --- Figure S1 (redocking, with protein)
    R = [g for g in GENES if os.path.exists(os.path.join(PAN, "redock_%s.png" % g))]

    def ts1(g):
        r = INFO[g]
        return "%s (%s) · %s\nRMSD = %.2f ± %.2f Å%s" % (
            NM(g), r["pdb"], r["ref"], float(r["rmsd_vina_mean_A"]), float(r["rmsd_vina_sd_A"]),
            "" if r["validated_with_code"] in ("A", "B") else "  (not validated)")
    fig = grid(R, "redock", 3, 15.5, 5.0, ts1, fs=8.2)
    fig.legend(handles=[Patch(fc=C["ref"], label="crystallographic pose"), Patch(fc=C["dock"], label="top-ranked redocked pose"),
                        Patch(fc=cm(0.5), label="receptor, rainbow cartoon (N → C)")],
               loc="outside lower center", ncol=3, frameon=False, fontsize=9)
    save(fig, "FigureS1_redocking_overlays_coloured"); plt.close(fig)
    print("Fig12:", V, "| Fig13:", DET, "| S1:", R)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    genes = sys.argv[2:] or None
    if mode in ("render", "all"):
        render(genes)
    if mode in ("assemble", "all"):
        assemble()
