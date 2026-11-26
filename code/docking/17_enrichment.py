# -*- coding: utf-8 -*-
"""Retrospective enrichment test of a validated receptor: ChEMBL actives vs measured inactives docked with Vina and Vinardo.
   Inactives are sampled to match the heavy-atom distribution of the actives, so that molecular size alone does not separate them.
   usage: python 17_enrichment.py GENE   (GENE in the table below)
"""
import os, sys, json, csv, urllib.request, subprocess, random, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from targets import TARGETS, ROOT, VINA
from boxes import box
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from meeko import MoleculePreparation, PDBQTWriterLegacy
from openbabel import pybel
pybel.ob.obErrorLog.SetOutputLevel(0)
from sklearn.metrics import roc_auc_score

CH = {"Cnr1": ("CHEMBL218", 7.5), "Cnr2": ("CHEMBL253", 7.5), "Htr1a": ("CHEMBL214", 7.5), "Maob": ("CHEMBL2039", 7.5)}
GENE = sys.argv[1]
chembl, act_cut = CH[GENE]
INACT_CUT = 5.5
N_ACT = int(os.environ.get("N_ACT", 25))
OUT = os.path.join(ROOT, "enrichment", GENE); os.makedirs(OUT, exist_ok=True)
t = [x for x in TARGETS if x["gene"] == GENE][0]
c, s = box(t)
rec = os.path.join(ROOT, "receptors", f"{GENE}_{t['pdb']}_rec.pdbqt")


def get(u):
    for i in range(4):
        try:
            return json.load(urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "Mozilla/5.0"}), timeout=120))
        except Exception:
            time.sleep(5)
    raise RuntimeError(u)

cache = os.path.join(OUT, "chembl_activities.json")
if os.path.exists(cache):
    acts = json.load(open(cache))
else:
    acts, u = [], f"https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={chembl}&pchembl_value__isnull=false&limit=1000"
    while u:
        d = get(u); acts += [dict(m=a["molecule_chembl_id"], smi=a.get("canonical_smiles"), p=a["pchembl_value"], rel=a.get("standard_relation"), typ=a.get("standard_type")) for a in d["activities"]]
        u = d["page_meta"]["next"]
        if u: u = "https://www.ebi.ac.uk" + u
    json.dump(acts, open(cache, "w"))
best = {}
for a in acts:
    if a["rel"] not in ("=", None) or not a["smi"] or a["typ"] not in ("Ki", "IC50", "Kd", "EC50"): continue
    best.setdefault(a["m"], (a["smi"], []))[1].append(float(a["p"]))
mols = {k: (smi, sorted(v)[len(v) // 2]) for k, (smi, v) in best.items()}


def main_frag(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None: return None
    return max(Chem.GetMolFrags(m, asMols=True), key=lambda x: x.GetNumHeavyAtoms())

info = {}
for k, (smi, p) in mols.items():
    m = main_frag(smi)
    if m is None: continue
    h = m.GetNumHeavyAtoms()
    if 15 <= h <= 45: info[k] = (m, p, h)
act = [k for k, (m, p, h) in info.items() if p >= act_cut]; ina = [k for k, (m, p, h) in info.items() if p <= INACT_CUT]
print(GENE, "compounds", len(info), "actives", len(act), "inactives", len(ina), flush=True)
rnd = random.Random(11)
act = rnd.sample(act, min(N_ACT, len(act)))
# inactives matched to the heavy-atom histogram of the actives (2 per active)
bins = lambda h: h // 3
need = {}
for k in act: need[bins(info[k][2])] = need.get(bins(info[k][2]), 0) + 2
pool = {}
for k in ina: pool.setdefault(bins(info[k][2]), []).append(k)
sel = []
for b, n in need.items():
    cand = pool.get(b, []); rnd.shuffle(cand); sel += cand[:n]
ina = sel
print("selected actives", len(act), "inactives", len(ina), flush=True)


def prep(k, m):
    try:
        pm = pybel.readstring("smi", Chem.MolToSmiles(m)); pm.OBMol.AddHydrogens(False, True, 7.4)
        mm = Chem.MolFromMolBlock(pm.write("mol"), removeHs=False)
        mh = Chem.AddHs(mm, addCoords=True) if mm is not None else Chem.AddHs(m)
        if AllChem.EmbedMolecule(mh, randomSeed=7) != 0: return None
        AllChem.MMFFOptimizeMolecule(mh, maxIters=1000)
        ps = MoleculePreparation().prepare(mh)
        return PDBQTWriterLegacy.write_string(ps[0])[0]
    except Exception:
        return None


def dock(lp, tag, scoring):
    op = os.path.join(OUT, f"{tag}_{scoring}_out.pdbqt")
    if not os.path.exists(op):
        subprocess.run([VINA, "--receptor", rec, "--ligand", lp, "--scoring", scoring, "--center_x", f"{c[0]:.3f}", "--center_y", f"{c[1]:.3f}",
                        "--center_z", f"{c[2]:.3f}", "--size_x", f"{s[0]:.2f}", "--size_y", f"{s[1]:.2f}", "--size_z", f"{s[2]:.2f}",
                        "--exhaustiveness", "8", "--num_modes", "3", "--seed", "1", "--cpu", "16", "--out", op], capture_output=True, text=True)
    try:
        return [float(l.split()[3]) for l in open(op) if l.startswith("REMARK VINA RESULT:")][0]
    except Exception:
        return None

rows = []
for label, ids in ((1, act), (0, ina)):
    for k in ids:
        m, p, h = info[k]
        lp = os.path.join(OUT, k + ".pdbqt")
        if not os.path.exists(lp):
            pq = prep(k, m)
            if pq is None: print("prep fail", k); continue
            open(lp, "w").write(pq)
        v1, v2 = dock(lp, k, "vina"), dock(lp, k, "vinardo")
        if v1 is None or v2 is None: print("dock fail", k); continue
        rows.append(dict(chembl=k, label=label, pchembl=p, vina=v1, vinardo=v2, heavy=h))
        print(k, label, p, v1, v2, flush=True)
with open(os.path.join(OUT, "enrichment_scores.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
y = np.array([r["label"] for r in rows]); H = np.array([r["heavy"] for r in rows]); V = np.array([r["vina"] for r in rows]); R = np.array([r["vinardo"] for r in rows])


def ef(score, frac=0.1):
    n = max(1, int(round(frac * len(y)))); idx = np.argsort(score)[:n]
    return (y[idx].mean() / y.mean()) if y.mean() > 0 else float("nan")

res = dict(gene=GENE, pdb=t["pdb"], chembl=chembl, n_act=int(y.sum()), n_inact=int((1 - y).sum()),
           auc_vina=roc_auc_score(y, -V), auc_vinardo=roc_auc_score(y, -R), auc_consensus=roc_auc_score(y, -(V + R) / 2),
           auc_size=roc_auc_score(y, H), ef10_vina=ef(V), ef10_vinardo=ef(R),
           median_heavy_act=float(np.median(H[y == 1])), median_heavy_inact=float(np.median(H[y == 0])))
json.dump(res, open(os.path.join(OUT, "enrichment_summary.json"), "w"), indent=1)
print(json.dumps(res, indent=1))
