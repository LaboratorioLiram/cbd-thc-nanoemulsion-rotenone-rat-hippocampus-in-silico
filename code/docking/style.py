# -*- coding: utf-8 -*-
"""Shared figure style. Light/print surface; validated categorical palette."""
import matplotlib as mpl
import matplotlib.pyplot as plt

SURFACE   = "#fcfcfb"
INK       = "#0b0b0b"
INK_2     = "#52514e"
MUTED     = "#898781"
GRID      = "#e1e0d9"
AXIS      = "#c3c2b7"
S1, S2    = "#2a78d6", "#eb6834"          # categorical slots 1-2 (validated pair)
SEQ = ["#cde2fb", "#b7d3f6", "#9ec5f4", "#86b6ef", "#6da7ec", "#5598e7",
       "#3987e5", "#2a78d6", "#256abf", "#1c5cab", "#184f95", "#104281", "#0d366b"]

def apply():
    mpl.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8.5, "axes.titlesize": 9.5, "axes.labelsize": 9,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
        "text.color": INK, "axes.labelcolor": INK, "axes.titlecolor": INK,
        "xtick.color": MUTED, "ytick.color": MUTED,
        "axes.edgecolor": AXIS, "axes.linewidth": 0.7,
        "axes.spines.top": False, "axes.spines.right": False,
        "grid.color": GRID, "grid.linewidth": 0.6,
        "xtick.major.width": 0.7, "ytick.major.width": 0.7,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "legend.frameon": False, "savefig.dpi": 300, "figure.dpi": 150,
    })

def panel_label(ax, s, dx=-0.12, dy=1.06):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=11, fontweight="bold",
            va="top", ha="left", color=INK)

def tick_ink(ax):
    for t in ax.get_xticklabels() + ax.get_yticklabels():
        t.set_color(INK_2)

def save_tiff(fig, path, dpi=300):
    fig.savefig(path, dpi=dpi, format="tiff", bbox_inches="tight",
                pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(path.replace(".tiff", ".png"), dpi=dpi, bbox_inches="tight")
    print("saved", path)
