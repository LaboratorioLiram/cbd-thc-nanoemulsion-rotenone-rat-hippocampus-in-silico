# -*- coding: utf-8 -*-
"""Merge the original Vina results with the Vinardo / tight-box / enrichment results into tidy tables, and draw the new figures."""
import os, json, csv
import numpy as np, pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from sklearn.metrics import roc_auc_score, roc_curve

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out"); os.makedirs(OUT, exist_ok=True)
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SUP = os.path.join(REPO, "supplementary_tables") + os.sep
DOCK = os.path.join(REPO, "docking_files") + os.sep

# ------------------------------------------------------------------ validation (three protocols)
v = pd.read_csv(SUP + "TableS11_redocking_validation_all_structures.csv")
n = pd.read_csv(DOCK + "redock_vinardo30.csv"); t = pd.read_csv(DOCK + "redock_vina_tight.csv")
val = v[["gene", "pdb", "ref", "ref_name", "rmsd_top_mean", "rmsd_top_sd"]].rename(columns={"rmsd_top_mean": "vina_mean", "rmsd_top_sd": "vina_sd"})
val = val.merge(n[["gene", "rmsd_top_mean", "rmsd_top_sd"]].rename(columns={"rmsd_top_mean": "vinardo_mean", "rmsd_top_sd": "vinardo_sd"}), on="gene", how="left")
val = val.merge(t[["gene", "rmsd_top_mean", "rmsd_top_sd"]].rename(columns={"rmsd_top_mean": "tight_mean", "rmsd_top_sd": "tight_sd"}), on="gene", how="left")
def tier(r):
    a, b, c = r.vina_mean <= 2, r.vinardo_mean <= 2, (pd.notna(r.tight_mean) and r.tight_mean <= 2)
    if a and b: return "A"          # consensus: Vina and Vinardo
    if a: return "B"                # Vina only
    if b: return "C"                # Vinardo only (PPARg 1ZGY) or Vinardo + tight-box Vina (7AWC)
    return "D"                      # not validated (tight-box Vina alone, e.g. TRPV2 8SLX, is not interpreted)
val["tier"] = val.apply(tier, axis=1)
val.to_csv(OUT + "/validation_all_protocols.csv", index=False)
print(val[["gene", "pdb", "vina_mean", "vinardo_mean", "tight_mean", "tier"]].to_string(index=False))

# ------------------------------------------------------------------ scores
occ = pd.read_csv(SUP + "TableS13_docking_site_occupancy_and_scores.csv")
modes = pd.read_csv(SUP + "TableS12_docking_all_modes.csv")
vref = modes[(modes.ligand.str.startswith("ref_")) & (modes["mode"] == 1)].groupby("gene").affinity.agg(["mean", "std", "min"]).rename(columns={"mean": "ref_vina_mean", "std": "ref_vina_sd", "min": "ref_vina_best"})
vo = pd.read_csv(SUP + "TableS21_Vinardo_site_occupancy.csv")
rows = []
for _, r in val.iterrows():
    g = r.gene; d = dict(gene=g, pdb=r.pdb, tier=r.tier, ref_name=r.ref_name)
    if g in vref.index: d.update(ref_vina=vref.loc[g, "ref_vina_mean"], ref_vina_best=vref.loc[g, "ref_vina_best"])
    for tag in ("cbd", "thc"):
        o = occ[(occ.gene == g) & (occ.ligand == tag)]
        if len(o):
            o = o.iloc[0]; d.update({f"{tag}_vina_best": o.best_in_site, f"{tag}_vina_mean": o.in_site_mean, f"{tag}_vina_sd": o.in_site_sd, f"{tag}_vina_pct": o.pct_in_site, f"{tag}_vina_le": abs(o.ligand_efficiency)})
        x = vo[(vo.gene == g) & (vo.ligand == tag)]
        if len(x):
            x = x.iloc[0]; d.update({f"{tag}_vinardo_best": x.best_in_site, f"{tag}_vinardo_mean": x.in_site_mean, f"{tag}_vinardo_sd": x.in_site_sd, f"{tag}_vinardo_pct": x.pct_in_site, f"{tag}_vinardo_le": abs(x.ligand_efficiency) if x.ligand_efficiency != "" else np.nan})
            d["ref_vinardo"] = x.ref_mean; d["ref_vinardo_best"] = x.ref_best
    rows.append(d)
sc = pd.DataFrame(rows); sc.to_csv(OUT + "/scores_both_functions.csv", index=False)

# ------------------------------------------------------------------ enrichment
E = []
rng = np.random.default_rng(3)
rocs = {}
ENR = pd.read_csv(SUP + "TableS20_enrichment_test_scores_per_ligand.csv")
for g in ("Cnr1", "Cnr2", "Htr1a", "Maob"):
    e = ENR[ENR.gene == g].reset_index(drop=True)
    y = e.label.values
    def auc_ci(score):
        a = roc_auc_score(y, score); bs = []
        for _ in range(2000):
            i = rng.integers(0, len(y), len(y))
            if y[i].sum() in (0, len(y)): continue
            bs.append(roc_auc_score(y[i], score[i]))
        return a, np.percentile(bs, 2.5), np.percentile(bs, 97.5)
    av = auc_ci(-e.vina.values); ar = auc_ci(-e.vinardo.values); asz = auc_ci(e.heavy.values.astype(float))
    ef = lambda s: (y[np.argsort(s)[:max(1, round(.1 * len(y)))]].mean() / y.mean())
    E.append(dict(gene=g, pdb=e.gene.map({"Cnr1": "5XRA", "Cnr2": "5ZTY", "Htr1a": "8FYX", "Maob": "2V5Z"}).iloc[0], n_act=int(y.sum()), n_inact=int((1 - y).sum()),
                  med_h_act=float(np.median(e.heavy[y == 1])), med_h_inact=float(np.median(e.heavy[y == 0])),
                  auc_vina=av[0], lo_vina=av[1], hi_vina=av[2], auc_vinardo=ar[0], lo_vinardo=ar[1], hi_vinardo=ar[2], auc_size=asz[0], lo_size=asz[1], hi_size=asz[2],
                  ef10_vina=ef(e.vina.values), ef10_vinardo=ef(e.vinardo.values)))
    rocs[g] = (y, -e.vina.values, -e.vinardo.values)
    e.to_csv(OUT + f"/enrichment_scores_{g}.csv", index=False)
E = pd.DataFrame(E); E.to_csv(OUT + "/enrichment_summary.csv", index=False)
print(E.round(2).to_string(index=False))

# ------------------------------------------------------------------ figures
INK, INK2, GRID = "#111111", "#4d4d4d", "#e3e3e3"
C = {"cbd": "#D55E00", "thc": "#6A3D9A", "ref": "#8c8c8c"}
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#b0b0b0", "axes.linewidth": 0.7, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "savefig.dpi": 300, "figure.dpi": 150})
def save(fig, name):
    for ext in ("png", "tiff"):
        kw = dict(bbox_inches="tight")
        if ext == "tiff": kw["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), dpi=300, **kw)
def plabel(ax, s, dx=-0.08, dy=1.05): ax.text(dx, dy, s, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="left")
NM = lambda g: g.split("-")[0]

# Figure 11: validation with two scoring functions, scores and occupancy
fig = plt.figure(figsize=(14, 11.5), layout="constrained")
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05])
ax = fig.add_subplot(gs[0, :])
x = np.arange(len(val)); w = 0.38
ax.bar(x - w / 2, val.vina_mean, w, yerr=val.vina_sd, color="#2a78d6", error_kw=dict(ecolor=INK2, elinewidth=0.8, capsize=2), label="Vina", zorder=3)
ax.bar(x + w / 2, val.vinardo_mean, w, yerr=val.vinardo_sd, color="#2a9d8f", error_kw=dict(ecolor=INK2, elinewidth=0.8, capsize=2), label="Vinardo", zorder=3)
ax.axhline(2.0, color="#898781", lw=1.1, ls=(0, (4, 2)), zorder=2)
ax.text(len(val) - 0.4, 2.5, "2.0 Å acceptance criterion", ha="right", fontsize=8, color=INK2)
tcol = {"A": "#1b7f3b", "B": "#b5179e", "C": "#e07a00", "D": "#c0392b"}
ax.set_xticks(x); ax.set_xticklabels([f"{NM(g)}\n{p}\n{r}" for g, p, r in zip(val.gene, val.pdb, val.ref)], fontsize=7.5)
for tl, tr in zip(ax.get_xticklabels(), val.tier): tl.set_color(tcol[tr])
ax.set_ylabel("Redocking RMSD (Å)"); ax.set_ylim(0, 14.5); ax.yaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
ax.legend(handles=[Patch(fc="#2a78d6", label="Vina"), Patch(fc="#2a9d8f", label="Vinardo")] + [Line2D([], [], color=tcol[k], lw=0, marker="s", ms=8, label=l) for k, l in
          (("A", "validated with both"), ("B", "Vina only"), ("C", "Vinardo only"), ("D", "not validated"))], frameon=False, ncol=6, loc="upper left", fontsize=8)
ax.set_title("Redocking of the co-crystallized ligand (mean ± SD of five runs); label color = evidence group", loc="left", fontsize=10, fontweight="bold", pad=6)
plabel(ax, "A", dx=-0.04)
for k, (fn, sub, ttl, L) in enumerate((("vina", ("A", "B"), "Vina: score of the best mode in the site", "B"), ("vinardo", ("A", "C"), "Vinardo: score of the best mode in the site", "C"))):
    ax = fig.add_subplot(gs[1, k])
    d = sc[sc.tier.isin(sub) & sc[f"cbd_{fn}_best"].notna()].reset_index(drop=True)
    xx = np.arange(len(d)); w = 0.27
    for j, tag in enumerate(("cbd", "thc")):
        ax.bar(xx + (j - 1) * w, d[f"{tag}_{fn}_mean"], w, yerr=d[f"{tag}_{fn}_sd"].fillna(0), color=C[tag], label=tag.upper(), error_kw=dict(ecolor=INK2, elinewidth=0.8, capsize=2), zorder=3)
    ax.bar(xx + w, d["ref_" + fn], w, color=C["ref"], label="Co-crystallized ligand", zorder=3)
    ax.set_xticks(xx); ax.set_xticklabels([f"{NM(g)}\n{p}" for g, p in zip(d.gene, d.pdb)], fontsize=7.5)
    ax.set_ylabel("Score (kcal mol$^{-1}$)"); ax.yaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, fontsize=8)
    ax.set_title(ttl, loc="left", fontsize=10, fontweight="bold", pad=6); plabel(ax, L, dx=-0.14)
save(fig, "Figure11_docking_validation_scores"); plt.close(fig)

# Figure 15: enrichment
fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2), layout="constrained", gridspec_kw=dict(width_ratios=[1, 1.15]))
ax = axes[0]
for g, col in zip(rocs, ("#0072B2", "#E69F00", "#CC79A7", "#009E73")):
    y, sv, sr = rocs[g]; fpr, tpr, _ = roc_curve(y, sv)
    ax.plot(fpr, tpr, color=col, lw=2, label=f"{NM(g)} (AUC {E.set_index('gene').loc[g, 'auc_vina']:.2f})")
ax.plot([0, 1], [0, 1], color="#898781", ls=":", lw=1)
ax.set_xlabel("False positive rate"); ax.set_ylabel("True positive rate"); ax.legend(frameon=False, loc="lower right")
ax.set_title("ROC curves of the Vina score", loc="left", fontsize=10, fontweight="bold", pad=6); plabel(ax, "A", dx=-0.1)
ax = axes[1]; xx = np.arange(len(E)); w = 0.26
for j, (k, col, lab) in enumerate((("vina", "#2a78d6", "Vina"), ("vinardo", "#2a9d8f", "Vinardo"), ("size", "#8c8c8c", "Heavy-atom count"))):
    a = E[f"auc_{k}"].values; lo = a - E[f"lo_{k}"].values; hi = E[f"hi_{k}"].values - a
    ax.bar(xx + (j - 1) * w, a, w, yerr=[lo, hi], color=col, label=lab, error_kw=dict(ecolor=INK2, elinewidth=0.8, capsize=2), zorder=3)
ax.axhline(0.5, color="#898781", ls=":", lw=1)
ax.set_xticks(xx); ax.set_xticklabels([f"{NM(g)}\n{p}\n{a} actives / {i} inactives" for g, p, a, i in zip(E.gene, E.pdb, E.n_act, E.n_inact)], fontsize=8)
ax.set_ylabel("ROC AUC (95% bootstrap interval)"); ax.set_ylim(0, 1.0); ax.yaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True); ax.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.2))
ax.set_title("Actives versus size-matched inactives", loc="left", fontsize=10, fontweight="bold", pad=6); plabel(ax, "B", dx=-0.1)
save(fig, "Figure15_enrichment"); plt.close(fig)
print("figures ok")
