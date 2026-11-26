# -*- coding: utf-8 -*-
"""Build the docking tables as .docx files, matching the formatting of Tables 1-4
   (Times New Roman 10 pt, three-line academic rules, no vertical rules)."""
import os, sys, csv, json, requests, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from targets import TARGETS
from boxes import box
import docx
from docx.shared import Pt, Twips
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

from targets import ROOT
RES = os.path.join(ROOT, "results")
OUT = os.path.join(ROOT, "tables")
GENES = [t["gene"] for t in TARGETS]
TMAP = {t["gene"]: t for t in TARGETS}


def read(p):
    with open(os.path.join(RES, p), encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


modes = read("all_modes.csv")
VAL = {v["gene"]: v for v in read("validation_rmsd.csv")}
ISUM = {v["gene"]: v for v in read("interactions_summary.csv")}


def seeds(gene, ligand):
    d = {}
    for r in modes:
        if r["gene"] == gene and r["ligand"] == ligand and int(r["mode"]) == 1:
            d[int(r["seed"])] = float(r["affinity"])
    return np.array([d[k] for k in sorted(d)])


# ---- structure metadata from RCSB -------------------------------------------
META = {}
cache = os.path.join(RES, "pdb_meta.json")
if os.path.exists(cache):
    META = json.load(open(cache))
else:
    for t in TARGETS:
        e = requests.get("https://data.rcsb.org/rest/v1/core/entry/%s" % t["pdb"], timeout=60).json()
        ei = e["rcsb_entry_info"]
        m = ei.get("experimental_method")
        META[t["pdb"]] = dict(
            resolution=(ei.get("resolution_combined") or [None])[0],
            method={"X-ray": "X-ray diffraction", "EM": "Cryo-EM"}.get(m, m),
            released=(e["rcsb_accession_info"]["initial_release_date"] or "")[:10])
    json.dump(META, open(cache, "w"), indent=1)


# ---- docx helpers -----------------------------------------------------------
def _b(el, tag, val, sz, color="000000"):
    e = OxmlElement("w:" + tag)
    e.set(qn("w:val"), val)
    e.set(qn("w:sz"), str(sz))
    e.set(qn("w:color"), color)
    el.append(e)


def cell_borders(cell, top=0, bottom=0):
    tcPr = cell._tc.get_or_add_tcPr()
    bd = OxmlElement("w:tcBorders")
    _b(bd, "top", "single" if top else "none", top or 0, "000000" if top else "FFFFFF")
    _b(bd, "left", "none", 0, "FFFFFF")
    _b(bd, "bottom", "single" if bottom else "none", bottom or 0, "000000" if bottom else "FFFFFF")
    _b(bd, "right", "none", 0, "FFFFFF")
    tcPr.append(bd)


def build(path, header, rows, widths, landscape=False):
    d = docx.Document()
    sec = d.sections[0]
    if landscape:
        from docx.enum.section import WD_ORIENT
        sec.page_width, sec.page_height = sec.page_height, sec.page_width
        sec.orientation = WD_ORIENT.LANDSCAPE
    t = d.add_table(rows=1, cols=len(header))
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    t.autofit = False
    total = sum(widths)
    for j, cell in enumerate(t.rows[0].cells):
        cell.width = Twips(int(widths[j]))
        p = cell.paragraphs[0]
        p.paragraph_format.space_before = Pt(2)
        p.paragraph_format.space_after = Pt(2)
        r = p.add_run(header[j])
        r.bold = True
        r.font.name = "Times New Roman"
        r.font.size = Pt(10)
        cell_borders(cell, top=12, bottom=6)
    for i, row in enumerate(rows):
        cells = t.add_row().cells
        last = (i == len(rows) - 1)
        for j, v in enumerate(row):
            cells[j].width = Twips(int(widths[j]))
            p = cells[j].paragraphs[0]
            p.paragraph_format.space_before = Pt(1)
            p.paragraph_format.space_after = Pt(1)
            r = p.add_run(str(v))
            r.font.name = "Times New Roman"
            r.font.size = Pt(10)
            cell_borders(cells[j], bottom=12 if last else 0)
    tblPr = t._tbl.tblPr
    w = OxmlElement("w:tblW")
    w.set(qn("w:type"), "dxa")
    w.set(qn("w:w"), str(int(total)))
    tblPr.append(w)
    d.save(path)
    print("wrote", os.path.basename(path), "(%d rows)" % len(rows))


# ---- Table 5: receptor structures and grid definition -----------------------
CONS = {}
_cp = os.path.join(RES, "pocket_conservation.json")
if os.path.exists(_cp):
    for r in json.load(open(_cp, encoding="utf-8")):
        CONS[r["gene"]] = r

rows = []
for t in TARGETS:
    g = t["gene"]
    c, s = box(t)
    mt = META[t["pdb"]]
    cv = CONS.get(g, {})
    if cv.get("n_identical") in (None, "n.a."):
        cons = "– (murine structure)"
    else:
        cons = "%s/%s (%s%%)" % (cv["n_identical"], cv["n_pocket"], cv["pct_identical"])
    rows.append([g, t["protein"], t["species"], t["pdb"], mt["method"],
                 "%.2f" % mt["resolution"] if mt["resolution"] else "n.a.",
                 "%s (%s)" % (t["ref_name"], t["ref"]),
                 "%.1f, %.1f, %.1f" % (c[0], c[1], c[2]),
                 "%.1f × %.1f × %.1f" % (s[0], s[1], s[2]),
                 t["source"],
                 cons])
build(os.path.join(OUT, "Table5_docking_receptors.docx"),
      ["Target", "Protein", "Structure species", "PDB ID", "Method",
       "Resolution (Å)", "Co-crystallised ligand",
       "Grid centre x, y, z (Å)", "Grid size (Å)", "Source of the target",
       "Binding-site residues conserved in mouse"],
      rows, [850, 2500, 1700, 750, 1300, 950, 2100, 1700, 1600, 1500, 1700], landscape=True)

# ---- Table 6: validation and binding affinities -----------------------------
from rdkit import Chem
NHEAVY_ECD = Chem.RemoveHs(Chem.MolFromMolFile(
    os.path.join(ROOT, "ligands", "composto.sdf"))).GetNumAtoms()

rows = []
for g in GENES:
    v = VAL[g]
    e, rf = seeds(g, "sildenafil"), seeds(g, "ref_" + TMAP[g]["ref"])
    nref = Chem.MolFromMolFile(os.path.join(ROOT, "ligands", "ccd",
                                            "%s_ideal.sdf" % TMAP[g]["ref"]),
                               removeHs=True).GetNumAtoms()
    rows.append([g, TMAP[g]["pdb"],
                 "%s ± %s" % (v["rmsd_top_mean"], v["rmsd_top_sd"]),
                 v["rmsd_best_any_mode"],
                 "%.2f ± %.2f" % (e.mean(), e.std()),
                 "%.2f" % e.min(),
                 "%.3f" % (-e.min() / NHEAVY_ECD),
                 "%.2f ± %.2f" % (rf.mean(), rf.std()),
                 "%.3f" % (-rf.min() / nref),
                 "%+.2f" % (e.min() - rf.min())])
build(os.path.join(OUT, "Table6_docking_scores.docx"),
      ["Target", "PDB ID", "Redocking RMSD, top pose (Å)",
       "Best RMSD among 20 modes (Å)",
       "Sildenafil, mean ± SD (kcal mol⁻¹)",
       "Sildenafil, best (kcal mol⁻¹)",
       "Sildenafil LE (kcal mol⁻¹ per heavy atom)",
       "Reference ligand, mean ± SD (kcal mol⁻¹)",
       "Reference LE (kcal mol⁻¹ per heavy atom)",
       "Δ (sildenafil − reference)"],
      rows, [900, 750, 1450, 1300, 1450, 1150, 1450, 1450, 1400, 1300], landscape=True)

# ---- Table 7: interaction profile -------------------------------------------
rows = []
for g in GENES:
    s = ISUM[g]
    rows.append([g, TMAP[g]["pdb"], "%.2f" % float(s["affinity"]),
                 s["hbonds"], s["hydrophobic"], s["n_res_ecdy"],
                 "%s/%s (%s%%)" % (s["n_shared"], s["n_res_ref"], s["pct_shared"]),
                 s["residues_ecdy"]])
build(os.path.join(OUT, "Table7_interaction_profile.docx"),
      ["Target", "PDB ID", "Affinity (kcal mol⁻¹)", "H-bonds (n)",
       "Hydrophobic contacts (n)", "Contacted residues (n)",
       "Residues shared with the reference ligand", "Residues contacted by sildenafil"],
      rows, [900, 800, 1300, 900, 1400, 1200, 1900, 5800], landscape=True)
print("tables written to", OUT)
