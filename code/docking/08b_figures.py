# -*- coding: utf-8 -*-
"""Docking figures for CBD and THC (English labels, 300 dpi TIFF/PNG/PDF).
   Figure 11  redocking validation, scores, site occupancy
   Figure 12  poses of CBD, THC and the reference ligand in the validated receptors
   Figure 13  binding-site detail
   Figure 14  interaction profile
   Figure S1  redocking overlays
"""
import os, sys, csv, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from targets import TARGETS, COMPOUNDS, ROOT
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import matplotlib.image as mpimg
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

RES, FIG = os.path.join(ROOT, "results"), os.path.join(ROOT, "figures")
PAN = os.path.join(FIG, "panels"); os.makedirs(FIG, exist_ok=True)
INK, INK2, MUTED, GRID = "#111111", "#4d4d4d", "#8a8a8a", "#e3e3e3"
C = {"cbd": "#D55E00", "thc": "#6A3D9A", "ref": "#8c8c8c"}
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#b0b0b0",
                     "axes.linewidth": 0.7, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "savefig.dpi": 300, "figure.dpi": 150})


def read(p):
    with open(os.path.join(RES, p), encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def save(fig, name):
    for ext in ("png", "tiff", "pdf"):
        kw = dict(bbox_inches="tight")
        if ext == "tiff": kw["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), dpi=300, **kw)
    print("saved", name)


def plabel(ax, s, dx=-0.08, dy=1.05):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="left")


modes = read("all_modes.csv")
val = {v["gene"]: v for v in read("validation_rmsd.csv")}
occ = {(r["ligand"], r["gene"]): r for r in read("site_occupancy.csv")}
isum = {(r["ligand"], r["gene"]): r for r in read("interactions_summary.csv")}
TMAP = {t["gene"]: t for t in TARGETS}
GENES = [t["gene"] for t in TARGETS]
OK = [g for g in GENES if g in val and val[g]["passes"] == "True"]
NM = lambda g: g.split("-")[0]
LBL = lambda g: "%s\n%s" % (NM(g), TMAP[g]["pdb"])


def top_per_seed(gene, ligand):
    d = {}
    for r in modes:
        if r["gene"] == gene and r["ligand"] == ligand and int(r["mode"]) == 1:
            d[int(r["seed"])] = float(r["affinity"])
    return np.array([d[k] for k in sorted(d)])


# ============================================================ Figure 11
fig = plt.figure(figsize=(13.5, 10.5), layout="constrained")
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05])
x = np.arange(len(GENES))

ax = fig.add_subplot(gs[0, :])
m = np.array([float(val[g]["rmsd_top_mean"]) for g in GENES]); e = np.array([float(val[g]["rmsd_top_sd"]) for g in GENES])
cols = ["#2a78d6" if g in OK else "#c0392b" for g in GENES]
ax.bar(x, m, 0.62, color=cols, zorder=3)
ax.errorbar(x, m, yerr=e, fmt="none", ecolor=INK2, elinewidth=0.9, capsize=2.5, zorder=4)
ax.axhline(2.0, color=MUTED, lw=1.1, ls=(0, (4, 2)), zorder=2)
ax.text(3.0, 2.08, "2.0 Å acceptance criterion", ha="left", va="bottom", fontsize=8, color=INK2)
for i in range(len(GENES)):
    ax.text(i, m[i] + e[i] + 0.08, "%.2f" % m[i], ha="center", va="bottom", fontsize=8)
ax.set_xticks(x); ax.set_xticklabels([LBL(g) + "\n" + TMAP[g]["ref"] for g in GENES], fontsize=8)
ax.set_ylabel("Redocking RMSD (Å)"); ax.set_ylim(0, max(2.6, float((m + e).max()) * 1.25))
ax.yaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
ax.legend(handles=[Patch(fc="#2a78d6", label="validated (RMSD ≤ 2.0 Å)"), Patch(fc="#c0392b", label="not validated")], frameon=False, loc="upper left")
ax.set_title("Redocking of the co-crystallized ligand (mean ± SD of five runs)", loc="left", fontsize=10, fontweight="bold", pad=6)
plabel(ax, "A", dx=-0.04)

ax = fig.add_subplot(gs[1, 0])
G = OK
xx = np.arange(len(G)); w = 0.27
def inscore(tag, g):
    r = occ[(tag, g)]
    return (float(r["in_site_mean"]), float(r["in_site_sd"])) if r["in_site_mean"] != "" else (np.nan, 0.0)
for k, (tag, lab) in enumerate((("cbd", "CBD"), ("thc", "THC"))):
    v = np.array([inscore(tag, g)[0] for g in G]); s = np.array([inscore(tag, g)[1] for g in G])
    ax.bar(xx + (k - 1) * w, v, w, yerr=s, color=C[tag], label=lab, error_kw=dict(ecolor=INK2, elinewidth=0.8, capsize=2), zorder=3)
rv = np.array([top_per_seed(g, "ref_" + TMAP[g]["ref"]).mean() for g in G]); rs = np.array([top_per_seed(g, "ref_" + TMAP[g]["ref"]).std() for g in G])
ax.bar(xx + w, rv, w, yerr=rs, color=C["ref"], label="Co-crystallized ligand", error_kw=dict(ecolor=INK2, elinewidth=0.8, capsize=2), zorder=3)
ax.set_xticks(xx); ax.set_xticklabels([LBL(g) for g in G], fontsize=7.5)
ax.set_ylabel("Vina score (kcal mol$^{-1}$)"); ax.yaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, fontsize=8)
ax.set_title("Scores of the best mode in the site (validated receptors)", loc="left", fontsize=10, fontweight="bold", pad=6)
plabel(ax, "B", dx=-0.14)

ax = fig.add_subplot(gs[1, 1])
for k, (tag, lab) in enumerate((("cbd", "CBD"), ("thc", "THC"))):
    v = np.array([float(occ[(tag, g)]["pct_in_site"]) for g in G])
    ax.bar(xx + (k - 0.5) * 0.36, v, 0.36, color=C[tag], label=lab, zorder=3)
ax.set_xticks(xx); ax.set_xticklabels([LBL(g) for g in G], fontsize=7.5)
ax.set_ylabel("Sampled modes in the binding site (%)"); ax.set_ylim(0, 105)
ax.yaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
ax.legend(frameon=False, loc="upper right", fontsize=8)
ax.set_title("Site occupancy of all sampled modes", loc="left", fontsize=10, fontweight="bold", pad=6)
plabel(ax, "C", dx=-0.14)
save(fig, "Figure11_docking_validation_scores")
plt.close(fig)


# ============================================================ Figure 12 (poses, validated receptors)
def grid(genes, prefix, ncols, name, figw, rowh, titlefn, fs=8.2):
    nrows = int(np.ceil(len(genes) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(figw, rowh * nrows), layout="constrained")
    axes = np.atleast_1d(axes).ravel()
    for a in axes: a.set_axis_off()
    for k, (a, g) in enumerate(zip(axes, genes)):
        p = os.path.join(PAN, "%s_%s.png" % (prefix, g))
        if os.path.exists(p):
            im = mpimg.imread(p)
            _m = im[..., :3].min(axis=2) < 0.97
            ys, xs = np.where(_m)
            if len(ys):
                im = im[max(ys.min() - 15, 0):ys.max() + 15, max(xs.min() - 15, 0):xs.max() + 15]
            a.imshow(im)
        a.set_title(chr(65 + k) + "  " + titlefn(g), fontsize=fs, loc="left", pad=3)
    return fig


def t12(g):
    c, t_ = occ[("cbd", g)], occ[("thc", g)]
    sc = lambda r: r["best_in_site"] if r["best_in_site"] != "" else "n/a"
    rv = top_per_seed(g, "ref_" + TMAP[g]["ref"]).min()
    short = {"Tetrahydrocannabinol": "THC (crystal)", "Cannabidiol": "CBD (crystal)", "Safinamide analogue": "safinamide analog"}.get(TMAP[g]["ref_name"], TMAP[g]["ref_name"])
    f1 = lambda x: ("%.1f" % x).replace("-", "−")
    return "%s (%s)\nCBD %s · THC %s · %s %s kcal mol$^{-1}$" % (NM(g), TMAP[g]["pdb"], f1(float(sc(c))) if sc(c) != "n/a" else "n/a", f1(float(sc(t_))) if sc(t_) != "n/a" else "n/a", short, f1(rv))
fig = grid(OK, "pose", 3, "Figure12", 15.5, 5.0, t12)
fig.legend(handles=[Patch(fc=C["cbd"], label="CBD (best mode in the site)"), Patch(fc=C["thc"], label="THC (best mode in the site)"),
                    Patch(fc=C["ref"], label="Co-crystallized ligand"), Patch(fc="#DCE6F2", label="Receptor (cartoon); pocket surface in white")],
           loc="outside lower center", ncol=4, frameon=False, fontsize=9)
save(fig, "Figure12_docking_poses"); plt.close(fig)

# ============================================================ Figure 13 (close-ups; choose by shared contacts)
def score_g(g):
    return max(float(isum[(t_, g)]["pct_shared"]) for t_ in ("cbd", "thc") if (t_, g) in isum)
DET = sorted(OK, key=lambda g: -score_g(g))[:6]
def t13(g):
    out = []
    for tag, lab in (("cbd", "CBD"), ("thc", "THC")):
        s = isum[(tag, g)]
        out.append("%s: %s H-bonds, %s/%s ref. residues" % (lab, s["hbonds"], s["n_shared"], s["n_res_ref"]))
    return "%s (%s)\n%s" % (NM(g), TMAP[g]["pdb"], " · ".join(out))
fig = grid(DET, "closeup", 3, "Figure13", 15.5, 5.4, t13, fs=8.2)
fig.legend(handles=[Patch(fc=C["cbd"], label="CBD"), Patch(fc=C["thc"], label="THC"), Patch(fc=C["ref"], label="Co-crystallized ligand"),
                    Line2D([], [], color=INK, ls=":", label="hydrogen bond (≤ 3.5 Å); residues labelled")],
           loc="outside lower center", ncol=4, frameon=False, fontsize=9)
save(fig, "Figure13_binding_site_detail"); plt.close(fig)
json.dump(DET, open(os.path.join(RES, "figure13_targets.json"), "w"))

# ============================================================ Figure 14 (interactions)
fig = plt.figure(figsize=(13.5, 5.8), layout="constrained")
gs = fig.add_gridspec(1, 3)
y = np.arange(len(OK))[::-1]
for j, (key, ttl) in enumerate((("hbonds", "Hydrogen bonds"), ("hydrophobic", "Hydrophobic contacts"))):
    ax = fig.add_subplot(gs[0, j])
    for k, (tag, lab) in enumerate((("cbd", "CBD"), ("thc", "THC"))):
        v = np.array([int(isum[(tag, g)][key]) for g in OK])
        ax.barh(y + (0.19 if k == 0 else -0.19), v, 0.36, color=C[tag], label=lab, zorder=3)
        for yy, vv in zip(y + (0.19 if k == 0 else -0.19), v):
            ax.text(vv + 0.15, yy, str(vv), va="center", fontsize=7.5, color=INK2)
    ax.set_yticks(y); ax.set_yticklabels(["%s (%s)" % (NM(g), TMAP[g]["pdb"]) for g in OK], fontsize=8.5)
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    ax.xaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
    ax.set_xlabel("Contacts in the pose (n)"); ax.set_title(ttl, loc="left", fontsize=10, fontweight="bold", pad=6)
    if j == 0: ax.legend(frameon=False, loc="lower right"); plabel(ax, "A", dx=-0.32)
    else: ax.set_yticklabels([]); plabel(ax, "B", dx=-0.08)
ax = fig.add_subplot(gs[0, 2])
for k, (tag, lab) in enumerate((("cbd", "CBD"), ("thc", "THC"))):
    v = np.array([float(isum[(tag, g)]["pct_shared"]) for g in OK])
    ax.barh(y + (0.19 if k == 0 else -0.19), v, 0.36, color=C[tag], label=lab, zorder=3)
    for yy, vv in zip(y + (0.19 if k == 0 else -0.19), v):
        ax.text(vv + 1.5, yy, "%.0f%%" % vv, va="center", fontsize=7.5, color=INK2)
ax.set_yticks(y); ax.set_yticklabels([]); ax.set_xlim(0, 112)
ax.xaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
ax.set_xlabel("Residues of the reference ligand also contacted (%)")
ax.set_title("Overlap with the co-crystallized ligand", loc="left", fontsize=10, fontweight="bold", pad=6); plabel(ax, "C", dx=-0.08)
save(fig, "Figure14_interactions"); plt.close(fig)

# ============================================================ Figure S1 (redocking overlays, all receptors)
def ts1(g):
    return "%s (%s) · %s\nRMSD = %.2f ± %.2f Å%s" % (NM(g), TMAP[g]["pdb"], TMAP[g]["ref"], float(val[g]["rmsd_top_mean"]),
                                                    float(val[g]["rmsd_top_sd"]), "" if g in OK else "  (not validated)")
fig = grid(GENES, "redock", 4, "FigureS1", 15.5, 4.0, ts1, fs=8)
fig.legend(handles=[Patch(fc="#7f7f7f", label="crystallographic pose"), Patch(fc="#1f5fb4", label="top-ranked redocked pose")],
           loc="outside lower center", ncol=2, frameon=False, fontsize=9)
save(fig, "FigureS1_redocking_overlays"); plt.close(fig)
print("figures written; validated:", OK, "| detail:", DET)
