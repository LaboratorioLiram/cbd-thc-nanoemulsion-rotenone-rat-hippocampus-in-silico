# -*- coding: utf-8 -*-
"""Binding-site conservation in the study species (Rattus norvegicus) for targets docked into an
   orthologue, and engineered substitutions in the crystallised constructs.

   For every chain that contributes residues to the pocket (any atom within 4.5 A of the
   co-crystallised ligand) the observed residues are aligned to the UniProt sequence of the
   protein in the structure (so author numbering offsets and fusion partners do not matter),
   and then to the rat ortholog.  Writes results/pocket_conservation.json and .csv.
"""
import os, sys, json, csv, requests, gemmi, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from targets import TARGETS, ROOT
from Bio import Align

RAW = os.path.join(ROOT, "receptors", "raw")
REC = os.path.join(ROOT, "receptors")
OUT = os.path.join(ROOT, "results")
SEQ_CACHE = {}


def seq(acc):
    if acc not in SEQ_CACHE:
        r = requests.get("https://rest.uniprot.org/uniprotkb/%s.fasta" % acc, timeout=60)
        r.raise_for_status()
        SEQ_CACHE[acc] = "".join(r.text.split("\n")[1:])
    return SEQ_CACHE[acc]


def one(resname):
    i = gemmi.find_tabulated_residue(resname)
    return i.one_letter_code.upper() if i else "X"


def aln_map(a, b):
    """index map a->b from a global BLOSUM62 alignment, plus identity over the shorter sequence."""
    al = Align.PairwiseAligner(scoring="blastp", mode="global", open_gap_score=-11, extend_gap_score=-1)
    x = al.align(a, b)[0]
    m = {}
    for (a0, a1), (b0, b1) in zip(x.aligned[0], x.aligned[1]):
        for k in range(a1 - a0):
            m[a0 + k] = b0 + k
    ident = sum(1 for p, q in zip(x[0], x[1]) if p == q and p != "-")
    return m, ident / min(len(a), len(b))


rows = []
for t in TARGETS:
    g = t["gene"]
    st = gemmi.read_structure(os.path.join(RAW, "%s.cif" % t["pdb"]))
    st.setup_entities(); st.remove_alternative_conformations(); st.remove_hydrogens()
    model = st[0]
    chains_file = os.path.join(REC, "%s_%s_chains.txt" % (g, t["pdb"]))
    lines = open(chains_file).read().split("\n")
    main = lines[0].split("=")[1]
    chains_use = [l.split("->")[0] for l in lines[1:] if "->" in l]
    lig = [a.pos for c in model for r in c if r.name == t["ref"] and c.name == main for a in r]
    if not lig:
        lig = [a.pos for c in model for r in c if r.name == t["ref"] for a in r]

    per_chain = t.get("per_chain") or {}
    total, same, diff, pocket_all, notes = 0, 0, [], [], []
    for c in model:
        if c.name not in chains_use:
            continue
        obs = []
        for r in c:
            info = gemmi.find_tabulated_residue(r.name)
            if info and info.is_amino_acid():
                obs.append((r.seqid.num, one(r.name), r))
        pocket_idx = [i for i, (n, aa, r) in enumerate(obs) if any(a.pos.dist(p) < 4.5 for a in r for p in lig)]
        if not pocket_idx:
            continue
        s_acc, n_acc = per_chain.get(c.name, (t["uniprot"], t["uniprot_native"]))
        for i in pocket_idx:
            pocket_all.append("%s%d%s" % (obs[i][1], obs[i][0], "" if len(chains_use) == 1 else "/" + c.name))
        if s_acc == n_acc:
            continue   # structure is already from the study species
        obs_seq = "".join(aa for _, aa, _ in obs)
        us, ns = seq(s_acc), seq(n_acc)
        m1, id1 = aln_map(obs_seq, us)          # observed residues -> structure protein (UniProt)
        m2, id2 = aln_map(us, ns)               # structure protein -> rat ortholog
        notes.append("%s: %s vs rat %s, full-length identity %.1f%%" % (c.name, s_acc, n_acc, 100 * id2))
        for i in pocket_idx:
            total += 1
            u = m1.get(i)
            label = "%s%d" % (obs[i][1], obs[i][0])
            if u is None or us[u] != obs[i][1]:
                diff.append(label + "(unmapped)"); continue
            r_ = m2.get(u)
            if r_ is None:
                diff.append(label + "(gap)"); continue
            if ns[r_] == us[u]:
                same += 1
            else:
                diff.append("%s%d%s" % (us[u], obs[i][0], ns[r_]))
    native = (total == 0)
    rows.append(dict(gene=g, pdb=t["pdb"], species=t["species"],
                     basis=("Rattus norvegicus structure" if native else "; ".join(notes)),
                     n_pocket=len(pocket_all) if native else total,
                     n_identical="n.a." if native else same,
                     pct_identical="n.a." if native else round(100.0 * same / max(total, 1), 1),
                     differences="; ".join(diff), pocket="; ".join(pocket_all)))
    r = rows[-1]
    print("%-10s %-5s %-26s pocket=%2s identical=%s (%s%%) diff: %s" % (g, t["pdb"], t["species"], r["n_pocket"],
                                                                      r["n_identical"], r["pct_identical"], r["differences"] or "none"),
          flush=True)

json.dump(rows, open(os.path.join(OUT, "pocket_conservation.json"), "w"), indent=1)
with open(os.path.join(OUT, "pocket_conservation.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

# ---- engineered substitutions in the crystallised constructs ----------------
print("\nEngineered substitutions and distance to the reference ligand:")
eng = []
for t in TARGETS:
    cif = os.path.join(RAW, "%s.cif" % t["pdb"])
    blk = gemmi.cif.read(cif).sole_block()
    tab = blk.find("_struct_ref_seq_dif.", ["mon_id", "seq_num", "pdbx_seq_db_seq_num", "details",
                                            "pdbx_pdb_strand_id", "db_mon_id", "pdbx_auth_seq_num"])
    st = gemmi.read_structure(cif); st.setup_entities()
    lig = [a.pos for c in st[0] for r in c if r.name == t["ref"] for a in r]
    found = False
    for row in tab:
        det = (row.str(3) or "").upper()
        if "MUTATION" not in det and "CONFLICT" not in det and "ENGINEERED" not in det:
            continue
        num = row.str(6)
        try:
            num = int(num)
        except ValueError:
            continue
        d = None
        for c in st[0]:
            if c.name != row.str(4):
                continue
            for r in c:
                if r.seqid.num == num and lig:
                    d = min(a.pos.dist(p) for a in r for p in lig)
        eng.append(dict(gene=t["gene"], pdb=t["pdb"], change="%s%d>%s" % (row.str(5), num, row.str(0)),
                        detail=det.lower()[:30], distance=("%.1f" % d) if d is not None else "not modelled"))
        found = True
    if not found:
        eng.append(dict(gene=t["gene"], pdb=t["pdb"], change="none recorded", detail="", distance=""))
for e in eng:
    print("   %-10s %-5s %-14s %-28s %s" % (e["gene"], e["pdb"], e["change"], e["detail"], e["distance"]))
with open(os.path.join(OUT, "engineered_substitutions.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(eng[0])); w.writeheader(); w.writerows(eng)
