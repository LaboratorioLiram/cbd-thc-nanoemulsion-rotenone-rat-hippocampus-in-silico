# -*- coding: utf-8 -*-
"""Figure 9 (targets, Reactome, Cytoscape network, Parkinson association) and Figure 10 (ADMET)."""
import os, csv, json
import numpy as np, pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import matplotlib.image as mpimg

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "figures_final")
os.makedirs(OUT, exist_ok=True)

INK, INK2, MUTED, GRID = "#111111", "#4d4d4d", "#8a8a8a", "#e3e3e3"
CBD_C, THC_C = "#D55E00", "#6A3D9A"
CLS = {"GPCR": "#0072B2", "Ion channel": "#E69F00", "Nuclear receptor": "#CC79A7", "Enzyme": "#009E73", "Other": "#999999"}
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#b0b0b0", "axes.linewidth": 0.7, "text.color": INK,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "savefig.dpi": 300, "figure.dpi": 150})

def plabel(ax, s, dx=-0.08, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="left")

def save(fig, name):
    for ext in ("png", "tiff", "pdf"):
        kw = dict(bbox_inches="tight")
        if ext == "tiff": kw["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), dpi=300, **kw)
    print("saved", name)

tab = pd.read_csv(os.path.join(HERE, "targets_union.csv"))
cl = pd.read_csv(os.path.join(HERE, "reactome_clusters.csv"))
met = pd.read_csv(os.path.join(HERE, "string_metrics.csv"))
def coarse(c):
    c = str(c)
    if "G protein" in c: return "GPCR"
    if "Voltage-gated" in c or "Ligand-gated" in c: return "Ion channel"
    if "Nuclear" in c: return "Nuclear receptor"
    if any(k in c for k in ("Oxidoreductase", "Hydrolase", "Enzyme", "Phosphodiesterase", "Transferase", "Cytochrome")): return "Enzyme"
    return "Other"
tab["class"] = tab["cls"].map(coarse)
tab.loc[tab.gene == "Trpv3", "class"] = "Ion channel"
tab["max_prob"] = tab[["cbd_prob", "thc_prob"]].max(axis=1)

# =========================================================== FIGURE 9
fig = plt.figure(figsize=(15.5, 11.5), layout="constrained")
gs = fig.add_gridspec(2, 3, width_ratios=[1.0, 1.15, 1.15], height_ratios=[1.35, 1.0])

# ---- A: STP probabilities
axA = fig.add_subplot(gs[0, 0])
top = tab.sort_values(["max_prob", "cbd_prob"], ascending=[False, False]).head(20).iloc[::-1]
y = np.arange(len(top)); h = 0.38
axA.barh(y + h / 2, top["cbd_prob"].fillna(0), h, color=CBD_C, label="CBD")
axA.barh(y - h / 2, top["thc_prob"].fillna(0), h, color=THC_C, label="THC")
axA.set_yticks(y); axA.set_yticklabels(top["gene"], fontsize=8.5)
axA.set_xlim(0, 1.05); axA.set_xlabel("SwissTargetPrediction probability")
axA.xaxis.grid(True, color=GRID, lw=0.6); axA.set_axisbelow(True)
axA.legend(frameon=False, loc="lower right")
axA.set_title("Top predicted targets (rat)", loc="left", fontsize=10, fontweight="bold", pad=6)
plabel(axA, "A", dx=-0.22)

# ---- B: Cytoscape network
axB = fig.add_subplot(gs[0, 1:]); axB.axis("off")
img = mpimg.imread(os.path.join(HERE, "cytoscape", "Fig_network_cytoscape.png"))
_m = (img[..., :3].min(axis=2) < 0.97) if img.shape[2] >= 3 else img[..., 0] < 0.97
_ys, _xs = np.where(_m)
img = img[max(_ys.min() - 25, 0):_ys.max() + 25, max(_xs.min() - 25, 0):_xs.max() + 25]
axB.imshow(img, interpolation="lanczos")
axB.set_title("Cytoscape network of the 33 predicted targets (STRING ≥ 0.40)", loc="left", fontsize=10, fontweight="bold", pad=6)
plabel(axB, "B", dx=-0.02)
handles = [Patch(fc=c, ec="none", label=k) for k, c in CLS.items() if k != "Other"] + [
    Line2D([], [], marker="o", ls="", mfc="white", mec="#222", mew=3.2, ms=9, label="docked target"),
    Line2D([], [], marker="o", ls="", mfc="white", mec=CBD_C, mew=2.2, ms=9, label="predicted for CBD only"),
    Line2D([], [], marker="o", ls="", mfc="white", mec=THC_C, mew=2.2, ms=9, label="predicted for THC only")]
axB.legend(handles=handles, loc="lower right", bbox_to_anchor=(1.0, 0.13), frameon=True, framealpha=0.95, edgecolor="#ddd", fontsize=8,
           title="Color: target class" + chr(10) + "Size: highest probability", title_fontsize=8)

# ---- C: Reactome
axC = fig.add_subplot(gs[1, 0:2])
c = cl.sort_values("rep_fdr").head(12).iloc[::-1].copy()
c["lab"] = c.apply(lambda r: f"{r.representative}", axis=1).map(lambda s: s if len(s) < 62 else s[:60] + "…")
x = -np.log10(c["rep_fdr"].astype(float))
axC.scatter(x, np.arange(len(c)), s=c["rep_found"] * 38, c="#3a6ea5", edgecolor="k", lw=0.5, zorder=3)
axC.set_yticks(np.arange(len(c))); axC.set_yticklabels(c["lab"], fontsize=8.5)
axC.axvline(-np.log10(0.05), color="k", ls=":", lw=0.8)
axC.xaxis.grid(True, color=GRID, lw=0.6); axC.set_axisbelow(True)
axC.set_xlabel("−log10 FDR (Benjamini–Hochberg), representative pathway of each cluster")
axC.set_xlim(0, x.max() * 1.1 + 0.4)
for s_, lbl in ((3, "3 genes"), (6, "6 genes"), (12, "12 genes")):
    axC.scatter([], [], s=s_ * 38, c="#3a6ea5", edgecolor="k", lw=0.5, label=lbl)
axC.legend(title="Query genes in pathway", frameon=False, loc="lower right", labelspacing=1.3, borderpad=0.8, fontsize=8, title_fontsize=8)
axC.set_title("Reactome over-representation (12 clusters; dotted line = FDR 0.05)", loc="left", fontsize=10, fontweight="bold", pad=6)
plabel(axC, "C", dx=-0.02)

# ---- D: Parkinson association
axD = fig.add_subplot(gs[1, 2])
d = tab.sort_values("pd_score", ascending=False).head(18).iloc[::-1]
cols = [CLS.get(k, "#999") for k in d["class"]]
axD.barh(np.arange(len(d)), d["pd_score"], color=cols, edgecolor="none")
axD.set_yticks(np.arange(len(d))); axD.set_yticklabels(d["gene"], fontsize=8.5)
for i, (g, s) in enumerate(zip(d["gene"], d["pd_score"])):
    axD.text(s + 0.01, i, f"{s:.2f}", va="center", fontsize=7.5, color=INK2)
axD.set_xlim(0, d["pd_score"].max() * 1.15); axD.set_xlabel("Open Targets association score with Parkinson disease")
axD.xaxis.grid(True, color=GRID, lw=0.6); axD.set_axisbelow(True)
axD.set_title("Association with Parkinson disease", loc="left", fontsize=10, fontweight="bold", pad=6)
plabel(axD, "D", dx=-0.22)
save(fig, "Figure9_targets_network")
plt.close(fig)

# =========================================================== FIGURE 10 (ADMET)
a = list(csv.DictReader(open(os.path.join(HERE, "..", "admet", "admetlab3_CBD_THC_raw.csv"), encoding="utf-8-sig")))
cbd, thc = a[0], a[1]
f = lambda r, k: float(r[k])
fig = plt.figure(figsize=(14.5, 8.6))
gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.75], wspace=0.62, left=0.04, right=0.985, top=0.9, bottom=0.08)

# A: physicochemical properties vs rule thresholds (one mini-axis per property)
props = [("Molecular weight (g/mol)", "MW", 500, 0, 560), ("log P", "logP", 5, 0, 7), ("TPSA (Å²)", "TPSA", 140, 0, 160),
         ("H-bond donors", "nHD", 5, 0, 6), ("H-bond acceptors", "nHA", 10, 0, 12), ("Rotatable bonds", "nRot", 10, 0, 12)]
gsA = gs[0, 0].subgridspec(len(props), 1, hspace=0.9)
for i, (lab, k, lim, lo, hi) in enumerate(props):
    ax = fig.add_subplot(gsA[i, 0])
    ax.barh(0, hi - lo, left=lo, height=0.6, color="#f0f0ee", zorder=1)
    ax.barh(0, lim - lo, left=lo, height=0.6, color="#dcebd6", zorder=2)
    ax.plot([lim, lim], [-0.38, 0.38], color="#444", lw=1.4, zorder=3)
    for val, col, off in ((f(cbd, k), CBD_C, 0.14), (f(thc, k), THC_C, -0.14)):
        ax.scatter([val], [off], s=80, color=col, edgecolor="k", lw=0.5, zorder=5)
        ax.text(val + 0.025 * (hi - lo), off, f"{val:.1f}" if k not in ("nHD", "nHA", "nRot") else f"{val:.0f}",
                ha="left", va="center", fontsize=7.5, color=col, fontweight="bold")
    ax.set_xlim(lo, hi); ax.set_ylim(-0.9, 0.9); ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_title(f"{lab}  (limit {lim})", loc="left", fontsize=8.5, pad=1, color=INK2)
    ax.tick_params(axis="x", labelsize=7.5)
    if i == 0:
        ax.text(-0.02, 1.9, "A", transform=ax.transAxes, fontsize=13, fontweight="bold")
fig.text(0.02, 0.01, "Green band = within the Lipinski/Veber limit; vertical line = limit", fontsize=7.5, color=MUTED)

# B: probability heat-strip
ax = fig.add_subplot(gs[0, 1])
endpoints = [
 ("Absorption / distribution", [("BBB penetration", "BBB"), ("HIA (probability of < 30 %)", "hia"), ("Caco-2 permeability (log)", None),
                                ("P-gp substrate", "pgp_sub"), ("P-gp inhibitor", "pgp_inh"), ("Plasma protein binding (%)", None)]),
 ("Metabolism", [("CYP3A4 substrate", "CYP3A4-sub"), ("CYP3A4 inhibitor", "CYP3A4-inh"), ("CYP2C9 substrate", "CYP2C9-sub"),
                 ("CYP2C19 substrate", "CYP2C19-sub"), ("CYP2D6 inhibitor", "CYP2D6-inh")]),
 ("Toxicity", [("Neurotoxicity", "Neurotoxicity-DI"), ("Hepatotoxicity (H-HT)", "H-HT"), ("DILI", "DILI"), ("Nephrotoxicity", "Nephrotoxicity-DI"),
               ("hERG blocker", "hERG"), ("Ames mutagenicity", "Ames"), ("Carcinogenicity", "Carcinogenicity"), ("Rat oral acute toxicity", "ROA"),
               ("Skin sensitization", "SkinSen")]),
]
rows = []
for grp, items in endpoints:
    for lab, k in items:
        if k is None: continue
        rows.append((grp, lab, f(cbd, k), f(thc, k)))
ylab, gcol = [], []
cmapg = {"Absorption / distribution": "#4c78a8", "Metabolism": "#59a14f", "Toxicity": "#b07aa1"}
for i, (g_, lab, vc, vt) in enumerate(rows[::-1]):
    ax.barh(i + 0.19, vc, 0.34, color=CBD_C); ax.barh(i - 0.19, vt, 0.34, color=THC_C)
    ax.text(vc + 0.012, i + 0.19, f"{vc:.2f}", va="center", fontsize=7, color=INK2)
    ax.text(vt + 0.012, i - 0.19, f"{vt:.2f}", va="center", fontsize=7, color=INK2)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[1] for r in rows[::-1]], fontsize=8.5)
for t_, r in zip(ax.get_yticklabels(), rows[::-1]):
    t_.set_color(cmapg[r[0]])
ax.set_xlim(0, 1.12); ax.set_xlabel("Model probability of the positive class (0–1)")
ax.axvline(0.5, color="k", ls=":", lw=0.7)
ax.xaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
ax.legend(handles=[Patch(fc=CBD_C, label="CBD"), Patch(fc=THC_C, label="THC")] +
          [Patch(fc="none", ec=c, label=g) for g, c in cmapg.items()], frameon=False, loc="lower center",
          bbox_to_anchor=(0.5, 1.0), ncol=5, fontsize=8, handlelength=1.4)
ax.set_title("Predicted ADMET endpoints (ADMETlab 3.0)", loc="left", fontsize=10, fontweight="bold", pad=30)
plabel(ax, "B", dx=-0.45, dy=1.09)
save(fig, "Figure10_ADMET")
plt.close(fig)
