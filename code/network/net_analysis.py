# -*- coding: utf-8 -*-
"""Target set (SwissTargetPrediction, Rattus norvegicus) -> Reactome -> STRING -> Parkinson association.
Run:  python -I -X utf8 net_analysis.py
"""
import csv, json, os, sys, time, datetime, urllib.request, urllib.parse
import numpy as np, pandas as pd, networkx as nx
from sklearn.cluster import AgglomerativeClustering

HERE = os.path.dirname(os.path.abspath(__file__))
STP = os.path.join(HERE, "..", "stp")
TODAY = datetime.date.today().isoformat()
TOPN = 25
FDR_MAX, MIN_GENES, MAX_SIZE, JACCARD = 0.05, 2, 500, 0.5
STRING_SCORE = 400
UA = {"User-Agent": "Mozilla/5.0"}


def http(url, data=None, headers=None, tries=4):
    h = {**UA, **(headers or {})}
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=h)
            return urllib.request.urlopen(req, timeout=180).read()
        except Exception as e:
            if i == tries - 1:
                raise
            time.sleep(4)


# ---------------------------------------------------------------- 1. targets
def load(name):
    df = pd.read_csv(os.path.join(STP, f"STP_{name}_Rattus_norvegicus.tsv"), sep="\t", dtype=str)
    df["Rank"] = df["Rank"].astype(int)
    df["Probability"] = df["Probability"].astype(float)
    return df

cbd, thc = load("CBD"), load("THC")
rows = []
for comp, df in (("CBD", cbd), ("THC", thc)):
    for _, r in df[df.Rank <= TOPN].iterrows():
        for acc in r["UniProt"].split("&"):
            rows.append(dict(compound=comp, rank=r["Rank"], prob=r["Probability"], uniprot=acc, stp_gene=r["Gene"],
                             chembl=r["ChEMBL"], cls=r["Class"], name=r["Target"]))
t = pd.DataFrame(rows)

# gene symbols for every accession (UniProt, rat)
accs = sorted(t.uniprot.unique())
txt = http("https://rest.uniprot.org/uniprotkb/accessions?accessions=" + ",".join(accs) +
           "&fields=accession,gene_primary,protein_name,organism_id,reviewed&format=tsv&size=500").decode()
um = pd.read_csv(pd.io.common.StringIO(txt), sep="\t")
um.columns = ["uniprot", "gene_primary", "protein", "organism_id", "reviewed"]
t = t.merge(um[["uniprot", "gene_primary", "reviewed"]], on="uniprot", how="left")
t["gene"] = t["gene_primary"].fillna(t["stp_gene"])
# TRPV3 appears twice (two rat accessions); merge on the symbol
tab = (t.groupby("gene").apply(lambda g: pd.Series(dict(
    uniprot="; ".join(sorted(set(g.uniprot))),
    name=g["name"].iloc[0],
    cls=g["cls"].iloc[0],
    cbd_rank=g[g.compound == "CBD"]["rank"].min() if (g.compound == "CBD").any() else np.nan,
    cbd_prob=g[g.compound == "CBD"]["prob"].max() if (g.compound == "CBD").any() else np.nan,
    thc_rank=g[g.compound == "THC"]["rank"].min() if (g.compound == "THC").any() else np.nan,
    thc_prob=g[g.compound == "THC"]["prob"].max() if (g.compound == "THC").any() else np.nan,
)), include_groups=False).reset_index())
tab["compounds"] = np.where(tab.cbd_prob.notna() & tab.thc_prob.notna(), "CBD+THC",
                            np.where(tab.cbd_prob.notna(), "CBD", "THC"))
print("targets (union of top-%d):" % TOPN, len(tab), tab.compounds.value_counts().to_dict())

# ---------------------------------------------------------------- 2. Parkinson association (Open Targets)
OT = "https://api.platform.opentargets.org/api/v4/graphql"
def ot_disease(efo):
    q = """query($efo:String!,$i:Int!){disease(efoId:$efo){id name associatedTargets(page:{index:$i,size:500}){count rows{target{approvedSymbol id} score}}}}"""
    out, i = [], 0
    while True:
        body = json.dumps({"query": q, "variables": {"efo": efo, "i": i}}).encode()
        j = json.loads(http(OT, data=body, headers={"Content-Type": "application/json"}))
        d = j["data"]["disease"]
        if not d:
            return None, []
        rws = d["associatedTargets"]["rows"]
        out += [(r["target"]["approvedSymbol"], r["score"]) for r in rws]
        if len(rws) < 500 or i >= 19:
            break
        i += 1
    return d["name"], out

dname, pd_rows = None, []
for efo in ("MONDO_0005180", "EFO_0002508"):
    dname, pd_rows = ot_disease(efo)
    if pd_rows:
        pd_efo = efo
        break
pd_df = pd.DataFrame(pd_rows, columns=["symbol", "score"])
print("Open Targets:", dname, pd_efo, len(pd_df), "associated genes")
pd_df.to_csv(os.path.join(HERE, "OpenTargets_Parkinson_associations.csv"), index=False)
pd_map = {s.upper(): v for s, v in zip(pd_df.symbol, pd_df.score)}
rank_map = {s.upper(): i + 1 for i, s in enumerate(pd_df.symbol)}
tab["pd_score"] = tab.gene.str.upper().map(pd_map)
tab["pd_rank"] = tab.gene.str.upper().map(rank_map)
tab["pd_assoc"] = tab.pd_score.notna()
print("targets with a Parkinson association record:", int(tab.pd_assoc.sum()), "of", len(tab))

# ---------------------------------------------------------------- 3. Reactome
RH = {"Accept": "application/json"}
def reactome(ids):
    body = "\n".join(["#cbd_thc"] + list(ids)).encode()
    j = json.loads(http("https://reactome.org/AnalysisService/identifiers/projection?interactors=false&pageSize=1000&page=1"
                        "&sortBy=ENTITIES_FDR&order=ASC&resource=TOTAL&includeDisease=false",
                        data=body, headers={**RH, "Content-Type": "text/plain"}))
    tok = j["summary"]["token"]
    sig = [p for p in j["pathways"] if p["entities"]["fdr"] <= FDR_MAX and p["entities"]["found"] >= MIN_GENES
           and p["entities"]["total"] <= MAX_SIZE]
    out = []
    for p in sig:
        f = json.loads(http(f"https://reactome.org/AnalysisService/token/{tok}/found/all/{p['stId']}", headers=RH))
        out.append(dict(pathway_id=p["stId"], pathway=p["name"], genes_found=p["entities"]["found"],
                        pathway_size=p["entities"]["total"], p_value=p["entities"]["pValue"], fdr=p["entities"]["fdr"],
                        genes=sorted({e["id"] for e in f["entities"]})))
    nf = [x["id"] for x in json.loads(http(f"https://reactome.org/AnalysisService/token/{tok}/notFound", headers=RH))]
    return pd.DataFrame(out), nf, j["summary"], j["pathwaysFound"]

def cluster(enr):
    if len(enr) < 2:
        enr = enr.copy(); enr["cluster"] = 1; return enr
    sets = [set(g) for g in enr["genes"]]
    n = len(sets); D = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            u = len(sets[i] | sets[j]); D[i, j] = 1 - (len(sets[i] & sets[j]) / u if u else 0)
    lab = AgglomerativeClustering(n_clusters=None, metric="precomputed", linkage="average",
                                  distance_threshold=JACCARD).fit_predict(D)
    enr = enr.copy(); enr["cluster_raw"] = lab
    order = enr.sort_values(["fdr", "pathway_size"]).drop_duplicates("cluster_raw")["cluster_raw"].tolist()
    enr["cluster"] = enr["cluster_raw"].map({c: i + 1 for i, c in enumerate(order)})
    return enr.drop(columns="cluster_raw").sort_values(["cluster", "fdr"]).reset_index(drop=True)

ids = sorted({a for s in tab.uniprot for a in s.split("; ")})
enr, nf, summ, tot = reactome(ids)
print("Reactome: pathways found", tot, "| significant:", len(enr), "| not mapped:", nf)
enr = cluster(enr) if len(enr) else enr
cs = []
for c, g in enr.groupby("cluster") if len(enr) else []:
    rep = g.sort_values(["fdr", "pathway_size"]).iloc[0]
    cs.append(dict(cluster=c, n_pathways=len(g), representative=rep.pathway, rep_id=rep.pathway_id,
                   rep_fdr=rep.fdr, rep_found=rep.genes_found, rep_size=rep.pathway_size,
                   genes=", ".join(sorted(set().union(*map(set, g.genes)))), pathways="; ".join(g.pathway)))
cs = pd.DataFrame(cs)
# gene -> cluster (lowest-FDR significant pathway containing it); Reactome returns UniProt accessions here
acc2gene = {a: g for g, s in zip(tab.gene, tab.uniprot) for a in s.split("; ")}
gcl = {}
for _, r in (enr.sort_values("fdr").iterrows() if len(enr) else []):
    for a in r.genes:
        g = acc2gene.get(a, a)
        gcl.setdefault(g, int(r.cluster))
tab["reactome_cluster"] = tab.gene.map(gcl)

# ---------------------------------------------------------------- 4. STRING (rat)
syms = list(tab.gene)
sp = dict(species=10116, required_score=STRING_SCORE, network_type="functional", caller_identity="cbd_thc_insilico")
def post(ep, **kw):
    data = urllib.parse.urlencode({"identifiers": "\r".join(syms), **sp, **kw}).encode()
    return json.loads(http(f"https://string-db.org/api/json/{ep}", data=data))
idmap = {x["queryItem"]: x["preferredName"] for x in post("get_string_ids", echo_query=1, limit=1)}
missing = [s for s in syms if s not in idmap]
net = post("network")
enrich = post("ppi_enrichment")[0]
edges = pd.DataFrame(net)[["preferredName_A", "preferredName_B", "score"]].drop_duplicates()
edges["pair"] = edges.apply(lambda r: tuple(sorted((r.preferredName_A, r.preferredName_B))), axis=1)
edges = edges.drop_duplicates("pair").drop(columns="pair").reset_index(drop=True)
G = nx.Graph(); G.add_nodes_from(idmap.values()); G.add_edges_from(zip(edges.preferredName_A, edges.preferredName_B))
deg = dict(G.degree())
tab["string_name"] = tab.gene.map(idmap)
tab["degree"] = tab.string_name.map(deg)
comps = sorted(nx.connected_components(G), key=len, reverse=True)
metrics = pd.DataFrame([
    ("STRING query date", TODAY), ("species / min. combined score", f"Rattus norvegicus (10116) / {STRING_SCORE/1000:.3f}"),
    ("input symbols not found", ", ".join(missing) or "none"), ("nodes", G.number_of_nodes()), ("edges", G.number_of_edges()),
    ("density", round(nx.density(G), 3)), ("mean degree", round(2 * G.number_of_edges() / max(G.number_of_nodes(), 1), 2)),
    ("connected components", len(comps)), ("largest component (nodes)", len(comps[0])),
    ("isolated nodes", ", ".join(sorted(n for c in comps if len(c) == 1 for n in c))),
    ("top degree", ", ".join(f"{n} ({d})" for n, d in sorted(deg.items(), key=lambda x: -x[1])[:6])),
    ("expected edges (same-size random set)", enrich["expected_number_of_edges"]),
    ("PPI enrichment p-value", enrich["p_value"]),
], columns=["metric", "value"])
print(metrics.to_string(index=False))

# ---------------------------------------------------------------- 5. outputs
tab.sort_values(["compounds", "cbd_rank"]).to_csv(os.path.join(HERE, "targets_union.csv"), index=False, encoding="utf-8")
edges.to_csv(os.path.join(HERE, "string_edges.csv"), index=False, encoding="utf-8")
with pd.ExcelWriter(os.path.join(HERE, "network_tables.xlsx")) as w:
    tab.to_excel(w, sheet_name="targets", index=False)
    if len(enr):
        enr.assign(genes=enr.genes.map(", ".join)).to_excel(w, sheet_name="Reactome_pathways", index=False)
        cs.to_excel(w, sheet_name="Reactome_clusters", index=False)
    edges.to_excel(w, sheet_name="STRING_edges", index=False)
    metrics.to_excel(w, sheet_name="STRING_metrics", index=False)
enr.assign(genes=enr.genes.map(", ".join)).to_csv(os.path.join(HERE, "reactome_pathways.csv"), index=False, encoding="utf-8") if len(enr) else None
cs.to_csv(os.path.join(HERE, "reactome_clusters.csv"), index=False, encoding="utf-8") if len(cs) else None
metrics.to_csv(os.path.join(HERE, "string_metrics.csv"), index=False, encoding="utf-8")
json.dump(dict(reactome_summary=summ, not_mapped=nf, string_missing=missing, opentargets_disease=dname, opentargets_id=pd_efo,
               date=TODAY), open(os.path.join(HERE, "net_params.json"), "w"), indent=1)
print(cs[["cluster", "n_pathways", "representative", "rep_fdr", "rep_found", "rep_size"]].to_string(index=False) if len(cs) else "no significant Reactome pathways")
print(tab.sort_values("cbd_prob", ascending=False).head(40)[["gene", "compounds", "cbd_prob", "thc_prob", "pd_score", "reactome_cluster", "degree"]].to_string(index=False))
