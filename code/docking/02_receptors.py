# -*- coding: utf-8 -*-
"""Download PDB entries, split receptor / reference ligand, protonate at pH 7.4, write PDBQT."""
import os, sys, subprocess, numpy as np, requests, gemmi
sys.path.insert(0, os.path.dirname(__file__))
from targets import TARGETS, JUNK

from targets import ROOT
RAW  = os.path.join(ROOT, "receptors", "raw");  os.makedirs(RAW, exist_ok=True)
REC  = os.path.join(ROOT, "receptors");         LIG = os.path.join(ROOT, "ligands")
os.makedirs(LIG, exist_ok=True)

def fetch(pdb):
    p = os.path.join(RAW, f"{pdb}.cif")
    if not os.path.exists(p):
        r = requests.get(f"https://files.rcsb.org/download/{pdb}.cif", timeout=120); r.raise_for_status()
        open(p, "wb").write(r.content)
    return p

rows = []
for t in TARGETS:
    pdb, ch, ref = t["pdb"], t["chain"], t["ref"]
    st = gemmi.read_structure(fetch(pdb))
    st.setup_entities(); st.remove_alternative_conformations(); st.remove_hydrogens()
    model = st[0]

    # locate the reference ligand: first copy found in the requested chain, else any chain
    found = None
    for c in model:
        for r in c:
            if r.name == ref and (c.name == ch or found is None):
                found = (c.name, r)
                if c.name == ch: break
        if found and found[0] == ch: break
    assert found, f"{pdb}: reference ligand {ref} not found"
    ch_use, refres = found

    # reference ligand -> PDB
    lig_pdb = os.path.join(LIG, f"ref_{t['gene']}_{ref}.pdb")
    with open(lig_pdb, "w") as fh:
        for i, a in enumerate(refres, 1):
            fh.write("HETATM%5d %-4s %3s A%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n"
                     % (i, a.name[:4], ref, 1, a.pos.x, a.pos.y, a.pos.z, a.element.name.upper()))
    xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in refres])

    # receptor = protein of the chain carrying the ligand + every chain that touches it
    # (within NEIGH angstrom), plus the retained cofactors of the main chain
    from targets import NEIGH
    ns = gemmi.NeighborSearch(model, st.cell, 6).populate()
    chains_use = [ch_use]
    for a in refres:
        for mk in ns.find_atoms(a.pos, "\0", radius=NEIGH):
            cra = mk.to_cra(model)
            info = gemmi.find_tabulated_residue(cra.residue.name)
            if info and info.is_amino_acid() and cra.chain.name not in chains_use:
                chains_use.append(cra.chain.name)
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    cmap = {c: letters[i] for i, c in enumerate(chains_use)}
    out = os.path.join(REC, f"{t['gene']}_{pdb}_rec.pdb")
    keep = set(t["cofactors"])
    with open(out, "w") as fh:
        n = 0
        for c in model:
            if c.name not in cmap: continue
            for r in c:
                info = gemmi.find_tabulated_residue(r.name)
                is_aa = info.is_amino_acid() if info else False
                if not (is_aa or (r.name in keep and c.name == ch_use)): continue
                if r.name in JUNK and r.name not in keep: continue
                tag = "ATOM  " if is_aa else "HETATM"
                for a in r:
                    n += 1
                    fh.write("%s%5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n"
                             % (tag, n % 100000, a.name[:4], r.name[:3], cmap[c.name], r.seqid.num,
                                a.pos.x, a.pos.y, a.pos.z, a.element.name.upper()))
        fh.write("END\n")
    open(os.path.join(REC, f"{t['gene']}_{pdb}_chains.txt"), "w").write(
        "main=%s\n" % ch_use + "\n".join("%s->%s" % (k, v) for k, v in cmap.items()) + "\n")
    rows.append((t["gene"], pdb, "+".join(chains_use) if len(chains_use) < 4 else "%dch" % len(chains_use), ref, len(refres), n,
                 xyz.mean(0), xyz.max(0) - xyz.min(0)))

for g, pdb, c, ref, nl, na, cen, ext in rows:
    print(f"{g:9s} {pdb} ch{c} ref={ref:5s} lig_atoms={nl:3d} rec_atoms={na:5d} "
          f"center=({cen[0]:7.2f},{cen[1]:7.2f},{cen[2]:7.2f}) extent=({ext[0]:5.1f},{ext[1]:5.1f},{ext[2]:5.1f})")
