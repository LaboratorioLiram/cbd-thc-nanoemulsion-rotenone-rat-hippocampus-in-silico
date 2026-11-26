# -*- coding: utf-8 -*-
"""Protein-ligand interaction profiling with PLIP for the top-ranked sildenafil pose
   and, for comparison, the crystallographic reference ligand in the same prepared receptor.

   PLIP is driven through its Python API. The bundled Open Babel build has no InChI
   support, so Molecule.write('inchikey') is stubbed out; it is only used by PLIP for
   reporting metadata and plays no part in interaction detection.
"""
import os, sys, csv, glob, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from targets import TARGETS, COMPOUNDS

from openbabel import pybel
_orig_write = pybel.Molecule.write


def _write(self, format="smi", filename=None, overwrite=False, opt=None, **kw):
    if format in ("inchi", "inchikey"):
        return ""
    return _orig_write(self, format, filename, overwrite, opt, **kw)


pybel.Molecule.write = _write

from plip.basic import config
config.NOHYDRO = True          # keep the pH 7.4 protonation prepared upstream
from plip.structure.preparation import PDBComplex

from targets import ROOT
OBABEL = os.path.join(os.path.dirname(pybel.__file__), "bin", "obabel.exe")
CPLX = os.path.join(ROOT, "results", "complexes")
os.makedirs(CPLX, exist_ok=True)

KINDS = [("hydrophobic_contacts", "Hydrophobic"),
         ("hbonds_pdon", "Hydrogen bond"),
         ("hbonds_ldon", "Hydrogen bond"),
         ("water_bridges", "Water bridge"),
         ("saltbridge_lneg", "Salt bridge"),
         ("saltbridge_pneg", "Salt bridge"),
         ("pistacking", "pi-Stacking"),
         ("pication_laro", "pi-Cation"),
         ("pication_paro", "pi-Cation"),
         ("halogen_bonds", "Halogen bond"),
         ("metal_complexes", "Metal coordination")]


def best_pose_pdb(gene, out_pdb, tag):
    """Best-scoring mode that occupies the binding site (>= 5 heavy atoms within 2.5 A of the
    co-crystallised ligand or >= 25 % of it covered) over the five runs; if no mode does, the top-ranked one.
    Returns (affinity, file, in_site)."""
    import numpy as np
    from boxes import ref_coords
    tgt = [t for t in TARGETS if t["gene"] == gene][0]
    ref = ref_coords(gene, tgt["ref"])
    cands = []                      # (affinity, file, model_index, in_site)
    for f in glob.glob(os.path.join(ROOT, "results", "%s_%s_seed*.pdbqt" % (gene, tag))):
        idx, cur, aff = 0, [], None
        for ln in open(f):
            if ln.startswith("REMARK VINA RESULT:"):
                aff = float(ln.split()[3]); idx += 1; cur = []
            elif ln.startswith(("ATOM", "HETATM")) and not ln[77:79].strip().startswith("H"):
                cur.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
            elif ln.startswith("ENDMDL"):
                xyz = np.array(cur)
                d = np.linalg.norm(xyz[:, None, :] - ref[None, :, :], axis=2)
                ok = int((d.min(1) <= 2.5).sum()) >= 5 or float((d.min(0) <= 2.5).mean()) >= 0.25
                cands.append((aff, f, idx, ok))
    inside = [c for c in cands if c[3]]
    pick = min(inside) if inside else min(cands)
    best, bestf, mi, ok = pick
    tmp = out_pdb + ".tmp.pdb"
    subprocess.run([OBABEL, bestf, "-O", tmp, "-f", str(mi), "-l", str(mi), "-h"], capture_output=True)
    with open(out_pdb, "w") as fh:
        for ln in open(tmp):
            if ln.startswith(("ATOM", "HETATM")):
                fh.write("HETATM" + ln[6:17] + "LIG Z 901" + ln[26:])
    os.remove(tmp)
    return best, bestf, ok


def make_complex(rec_pdb, lig_pdb, out):
    with open(out, "w") as fh:
        for ln in open(rec_pdb):
            if ln.startswith(("ATOM", "HETATM")):
                fh.write(ln)
        fh.write("TER\n")
        for ln in open(lig_pdb):
            if ln.startswith("HETATM"):
                fh.write(ln)
        fh.write("END\n")


def profile(cplx_pdb, resname):
    m = PDBComplex()
    m.load_pdb(cplx_pdb)
    for lig in m.ligands:
        if lig.hetid == resname:
            m.characterize_complex(lig)
    out = []
    for key, s in m.interaction_sets.items():
        if not key.startswith(resname + ":"):
            continue
        for attr, label in KINDS:
            for it in getattr(s, attr, []) or []:
                d = None
                for f in ("distance", "distance_ad", "distance_ah", "distance_aw", "distance",
                          "centdist", "dist"):
                    if hasattr(it, f):
                        d = getattr(it, f)
                        break
                out.append(dict(kind=label,
                                resnr=getattr(it, "resnr", ""),
                                restype=getattr(it, "restype", ""),
                                reschain=getattr(it, "reschain", ""),
                                dist=("%.2f" % d) if isinstance(d, float) else ""))
    return out


rows, summary = [], []
for t in TARGETS:
    g = t["gene"]
    if not all(os.path.exists(os.path.join(ROOT, "results", "%s_%s_seed5.pdbqt" % (g, c["tag"]))) for c in COMPOUNDS):
        print("skip (docking not finished):", g); continue
    recH = os.path.join(ROOT, "receptors", "%s_%s_recH.pdb" % (g, t["pdb"]))
    rp = os.path.join(CPLX, "%s_ref_lig.pdb" % g)
    with open(rp, "w") as fh:
        for ln in open(os.path.join(ROOT, "ligands", "ref_%s_%s.pdb" % (g, t["ref"]))):
            if ln.startswith("HETATM"):
                fh.write("HETATM" + ln[6:17] + "REF Z 902" + ln[26:])
    cxr = os.path.join(CPLX, "%s_ref_complex.pdb" % g)
    make_complex(recH, rp, cxr)
    ref = profile(cxr, "REF")
    rf_set = {(i["restype"], i["resnr"], i["reschain"]) for i in ref}
    for i in ref:
        rows.append(dict(gene=g, pdb=t["pdb"], ligand=t["ref_name"], **i))
    for cpd in COMPOUNDS:
        tag = cpd["tag"]
        lp = os.path.join(CPLX, "%s_%s_lig.pdb" % (g, tag))
        aff, src, in_site = best_pose_pdb(g, lp, tag)
        cx = os.path.join(CPLX, "%s_%s_complex.pdb" % (g, tag))
        make_complex(recH, lp, cx)
        ecd = profile(cx, "LIG")
        for i in ecd:
            rows.append(dict(gene=g, pdb=t["pdb"], ligand=cpd["nome"], **i))
        re_set = {(i["restype"], i["resnr"], i["reschain"]) for i in ecd}
        shared = re_set & rf_set
        key = lambda x: (x[2], int(x[1]))
        lab = lambda a, b, c: "%s%s%s" % (a, b, ("" if c in ("A", "") else "/" + c))
        summary.append(dict(
            ligand=tag, gene=g, pdb=t["pdb"], affinity=aff, pose_in_site=in_site,
            n_contacts=len(ecd), n_res=len(re_set), n_res_ref=len(rf_set),
            n_shared=len(shared), pct_shared=round(100.0 * len(shared) / max(len(rf_set), 1), 1),
            hbonds=sum(1 for i in ecd if i["kind"] == "Hydrogen bond"),
            hydrophobic=sum(1 for i in ecd if i["kind"] == "Hydrophobic"),
            residues="; ".join(lab(*x) for x in sorted(re_set, key=key)),
            residues_shared="; ".join(lab(*x) for x in sorted(shared, key=key))))
        print("%-9s %s aff=%7.2f: %2d contacts / %2d residues (%d H-bonds) | shared with %-14s: %d/%d"
              % (g, tag, aff, len(ecd), len(re_set), sum(1 for i in ecd if i["kind"] == "Hydrogen bond"),
                 t["ref_name"][:14], len(shared), len(rf_set)), flush=True)

for name, data in (("interactions_all.csv", rows), ("interactions_summary.csv", summary)):
    with open(os.path.join(ROOT, "results", name), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)
print("\nwrote interactions_all.csv / interactions_summary.csv")
