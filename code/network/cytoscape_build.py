# -*- coding: utf-8 -*-
"""Builds the compound-target-PPI network in Cytoscape (CyREST / py4cytoscape), styles it,
runs NetworkAnalyzer and exports PNG/PDF/SVG + session.  Cytoscape must be running."""
import os, sys, time
import pandas as pd, numpy as np
import py4cytoscape as p4c

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "cytoscape")
os.makedirs(OUT, exist_ok=True)

for i in range(60):
    try:
        p4c.cytoscape_ping(); break
    except Exception:
        time.sleep(5)
else:
    sys.exit("Cytoscape did not answer")
print(p4c.cytoscape_version_info())

tab = pd.read_csv(os.path.join(HERE, "targets_union.csv"))
edges = pd.read_csv(os.path.join(HERE, "string_edges.csv"))
DOCKED = {"Trpv2", "Enpp2", "Cnr1", "Cnr2", "Htr1a", "Maob", "Pparg", "Gstp1", "Nr3c1"}  # Cyp3a4 / ComplexI have no STP node
tab["label"] = tab["string_name"].fillna(tab["gene"])
tab["docked"] = tab["gene"].isin(DOCKED)

# target class (coarse, for colour)
def coarse(c):
    c = str(c)
    if "G protein" in c: return "GPCR"
    if "Voltage-gated" in c or "Ligand-gated" in c: return "Ion channel"
    if "Nuclear" in c: return "Nuclear receptor"
    if any(k in c for k in ("Oxidoreductase", "Hydrolase", "Enzyme", "Phosphodiesterase", "Transferase", "Cytochrome")): return "Enzyme"
    return "Other"
tab["class"] = tab["cls"].map(coarse)
tab.loc[tab["gene"] == "Trpv3", "class"] = "Ion channel"
tab["max_prob"] = tab[["cbd_prob", "thc_prob"]].max(axis=1)

tab["in_cbd"] = tab["cbd_prob"].notna().astype(int)
tab["in_thc"] = tab["thc_prob"].notna().astype(int)
nodes = pd.DataFrame(dict(
    id=list(tab["label"]),
    target_class=list(tab["class"]),
    predicted_by=list(tab["compounds"]),
    cbd_prob=list(tab["cbd_prob"].fillna(0)),
    thc_prob=list(tab["thc_prob"].fillna(0)),
    max_prob=list(tab["max_prob"]),
    pd_score=list(tab["pd_score"]),
    reactome_cluster=list(tab["reactome_cluster"].fillna(0).astype(int)),
    in_cbd=list(tab["in_cbd"]), in_thc=list(tab["in_thc"]),
    docked=[str(bool(x)) for x in tab["docked"]],
))
alle = edges.rename(columns={"preferredName_A": "source", "preferredName_B": "target"})
alle["interaction"] = "STRING"; alle["weight"] = alle["score"]
alle = alle[["source", "target", "interaction", "weight"]]

p4c.close_session(False)
suid = p4c.create_network_from_data_frames(nodes=nodes, edges=alle, title="CBD-THC predicted targets (Rattus norvegicus)",
                                           collection="CBD_THC_rotenone")
print("network SUID", suid)
try:
    p4c.analyze_network(directed=False)
except Exception as ex:
    print("analyze_network failed:", ex)
nt = p4c.get_table_columns(table="node")
nt.to_csv(os.path.join(OUT, "cytoscape_node_table.csv"), index=False, encoding="utf-8")
et = p4c.get_table_columns(table="edge")
et.to_csv(os.path.join(OUT, "cytoscape_edge_table.csv"), index=False, encoding="utf-8")

# ---------- layout (computed on the STRING graph, then applied in Cytoscape)
import networkx as nx
G = nx.Graph(); G.add_nodes_from(nodes["id"])
for _, r in alle.iterrows(): G.add_edge(r["source"], r["target"], w=float(r["weight"]))
iso = [n for n in G.nodes if G.degree(n) == 0]
core = G.subgraph([n for n in G.nodes if G.degree(n) > 0])
pos = nx.kamada_kawai_layout(core, weight=None, scale=1.0)
pos = {k: np.array(v) * 520 for k, v in pos.items()}
# spread overlapping nodes
names = list(pos)
for it in range(400):
    moved = False
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            d = pos[names[i]] - pos[names[j]]; dist = np.linalg.norm(d) + 1e-6
            if dist < 105:
                push = d / dist * (105 - dist) / 2; pos[names[i]] += push; pos[names[j]] -= push; moved = True
    if not moved: break
ymax = max(v[1] for v in pos.values()) if pos else 0
for i, n in enumerate(sorted(iso)):
    pos[n] = np.array([-300 + i * 130, ymax + 190])

# ---------- style
style = "CBD_THC"
defaults = dict(NODE_SHAPE="ELLIPSE", NODE_SIZE=60, NODE_FILL_COLOR="#BBBBBB", NODE_BORDER_WIDTH=2.0,
                NODE_BORDER_PAINT="#444444", NODE_LABEL_COLOR="#000000", NODE_LABEL_FONT_SIZE=14,
                EDGE_WIDTH=1.5, EDGE_TRANSPARENCY=140, EDGE_STROKE_UNSELECTED_PAINT="#7F7F7F",
                NETWORK_BACKGROUND_PAINT="#FFFFFF", NODE_LABEL_POSITION="C,C,c,0.00,0.00")
p4c.create_visual_style(style, defaults=defaults)
OKI = {"GPCR": "#0072B2", "Ion channel": "#E69F00", "Nuclear receptor": "#CC79A7", "Enzyme": "#009E73", "Other": "#999999"}
p4c.set_node_color_mapping("target_class", list(OKI.keys()), list(OKI.values()), mapping_type="d", style_name=style)
p4c.set_node_size_mapping("max_prob", [0.0, 1.0], [50, 92], mapping_type="c", style_name=style)
p4c.set_node_label_mapping("name", style_name=style)
p4c.set_node_label_color_mapping("target_class", ["GPCR", "Ion channel", "Nuclear receptor", "Enzyme", "Other"],
                                 ["#FFFFFF", "#000000", "#000000", "#FFFFFF", "#000000"], mapping_type="d", style_name=style)
p4c.set_node_border_width_mapping("docked", ["True", "False"], [9.0, 4.0], mapping_type="d", style_name=style)
p4c.set_node_border_color_mapping("predicted_by", ["CBD+THC", "CBD", "THC"], ["#222222", "#D55E00", "#6A3D9A"], mapping_type="d", style_name=style)
p4c.set_edge_line_width_mapping("weight", [0.4, 1.0], [1.0, 6.0], mapping_type="c", style_name=style)
p4c.set_visual_style(style)
p4c.set_node_property_bypass  # (positions below)
ids = list(pos.keys())
p4c.set_node_property_bypass(ids, [float(pos[n][0]) for n in ids], "NODE_X_LOCATION")
p4c.set_node_property_bypass(ids, [float(pos[n][1]) for n in ids], "NODE_Y_LOCATION")
time.sleep(2)
p4c.fit_content()

# ---------- exports
base = os.path.join(OUT, "Fig_network_cytoscape")
p4c.export_image(base, type="PNG", resolution=300, zoom=500, overwrite_file=True)
p4c.export_image(base, type="PDF", overwrite_file=True)
p4c.export_image(base, type="SVG", overwrite_file=True)
p4c.save_session(os.path.join(OUT, "CBD_THC_network.cys"))
print("exported ->", OUT, os.listdir(OUT))
