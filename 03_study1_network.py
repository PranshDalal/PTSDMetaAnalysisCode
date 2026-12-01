"""Study 1b: network analysis of the PTSD trial evidence graph.

Nodes = interventions and comparison conditions (trt_label / ctl_label).
Edges = pairs compared in at least one trial (weight = number of trials).
Questions: how centralized is the evidence on inactive comparators? Which nodes
bridge communities? Is the community structure stronger than in degree-preserving
random graphs?                                         python3 03_study1_network.py
"""
import numpy as np, pandas as pd, networkx as nx
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from s1_common import OUT, SEED, load_all, ph_tags, primary, save_json

rng = np.random.default_rng(SEED)
p = primary(load_all())
p = p.dropna(subset=["trt_label", "ctl_label"])
edges = (p.drop_duplicates(["study_id", "trt_label", "ctl_label"])
          .groupby(["trt_label", "ctl_label"]).agg(trials=("study_id", "nunique"),
                                                   comparator_type=("comparator_type", "first"))
          .reset_index())
G = nx.Graph()
from collections import Counter, defaultdict
votes = defaultdict(Counter)   # node role = the role it plays in most trials
for _, r in edges.iterrows():
    a, b = r.trt_label, r.ctl_label
    if a == b:
        continue
    w = G[a][b]["weight"] + r.trials if G.has_edge(a, b) else r.trials
    G.add_edge(a, b, weight=w)
    votes[a]["treatment"] += r.trials
    votes[b][{"inactive": "inactive comparator", "active": "active comparator"}.get(r.comparator_type, "treatment")] += r.trials
role = {v: c.most_common(1)[0][0] for v, c in votes.items()}
nx.set_node_attributes(G, role, "role")

# --- centrality -----------------------------------------------------------
dist = {(u, v): 1 / d["weight"] for u, v, d in G.edges(data=True)}
nx.set_edge_attributes(G, dist, "dist")
cent = pd.DataFrame({
    "role": pd.Series(role),
    "degree": pd.Series(dict(G.degree())),
    "strength_trials": pd.Series(dict(G.degree(weight="weight"))),
    "betweenness": pd.Series(nx.betweenness_centrality(G, weight="dist", normalized=True)),
    "eigenvector": pd.Series(nx.eigenvector_centrality_numpy(G.subgraph(max(nx.connected_components(G), key=len)), weight="weight")),
}).sort_values("strength_trials", ascending=False)
cent.to_csv(f"{OUT}/S1b_network_centrality.csv")

# share of trial-edges touching an inactive comparator
tot = sum(d["weight"] for _, _, d in G.edges(data=True))
inact = sum(d["weight"] for u, v, d in G.edges(data=True)
            if role.get(u, "") == "inactive comparator" or role.get(v, "") == "inactive comparator")
# Freeman degree centralization
deg = np.array([d for _, d in G.degree()]); n = len(deg)
centralization = (deg.max() - deg).sum() / ((n - 1) * (n - 2)) if n > 2 else np.nan

# --- communities vs degree-preserving null --------------------------------
comms = nx.community.louvain_communities(G, weight="weight", seed=SEED)
Q = nx.community.modularity(G, comms, weight="weight")
nullQ = []
for i in range(200):
    H = G.copy()
    try:
        nx.double_edge_swap(H, nswap=2 * H.number_of_edges(), max_tries=20 * H.number_of_edges(), seed=int(rng.integers(1e9)))
    except nx.NetworkXAlgorithmError:
        pass
    nullQ.append(nx.community.modularity(H, nx.community.louvain_communities(H, seed=SEED)))
pQ = (1 + np.sum(np.array(nullQ) >= Q)) / (1 + len(nullQ))
comm_tab = pd.DataFrame([{"community": i, "size": len(c), "members": "; ".join(sorted(c))} for i, c in enumerate(comms)])
comm_tab.to_csv(f"{OUT}/S1b_network_communities.csv", index=False)

summ = dict(nodes=G.number_of_nodes(), edges=G.number_of_edges(), density=nx.density(G),
            share_trial_edges_inactive=inact / tot, degree_centralization=centralization,
            modularity=Q, null_modularity_mean=float(np.mean(nullQ)), modularity_p=pQ,
            n_communities=len(comms), connected_components=nx.number_connected_components(G),
            giant_component_nodes=len(max(nx.connected_components(G), key=len)))
save_json(summ, "S1b_network_summary.json")
top = cent.head(3)
ph_tags({"S1_NET_NODES": summ["nodes"], "S1_NET_EDGES": summ["edges"],
         "S1_NET_SHARE_INACTIVE": f"{100 * summ['share_trial_edges_inactive']:.1f}%",
         "S1_NET_TOP_NODES": "; ".join(f"{i} (strength {r.strength_trials:.0f})" for i, r in top.iterrows()),
         "S1_NET_TOP_BETWEENNESS": "; ".join(cent.sort_values('betweenness', ascending=False).head(3).index),
         "S1_NET_MODULARITY": f"Q = {Q:.2f} (degree-preserving null mean {np.mean(nullQ):.2f}, p = {pQ:.3f})"})

# --- figure ----------------------------------------------------------------
col = {"treatment": "#4C72B0", "inactive comparator": "#C44E52", "active comparator": "#DD8452"}
import re as _re
Gc = G.subgraph(max(nx.connected_components(G), key=len)).copy()   # plot the giant component
pos = nx.kamada_kawai_layout(Gc, weight=None)
fig, ax = plt.subplots(figsize=(11, 10))
nx.draw_networkx_edges(Gc, pos, ax=ax, alpha=.3, width=[.4 + np.log1p(d["weight"]) for _, _, d in Gc.edges(data=True)])
nx.draw_networkx_nodes(Gc, pos, ax=ax, node_color=[col[role[v]] for v in Gc],
                       node_size=[20 + 12 * Gc.degree(v, weight="weight") for v in Gc], alpha=.9)
lab = [v for v in cent.head(10).index if v in Gc]
import textwrap as _tw
def short(v):
    m = _re.search(r"\(([^)]*)\)", v)               # use the abbreviation if the name carries one
    if m: return m.group(1)
    return {"Internet-based facilitated self-help": "Guided internet\nself-help"}.get(v, "\n".join(_tw.wrap(v, 18)))
ctr = np.mean([pos[v] for v in Gc], axis=0)
texts = []
for v in lab:                                          # push each label outward from the core, with a leader line
    d = pos[v] - ctr; d = d / (np.linalg.norm(d) + 1e-9)
    xy = pos[v] + 0.22 * d
    texts.append(ax.annotate(short(v), xy=pos[v], xytext=xy, fontsize=11, zorder=6, ha="center", va="center",
                 bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.6", lw=.6),
                 arrowprops=dict(arrowstyle="-", color="black", lw=.7, shrinkA=0, shrinkB=4)))
try:
    from adjustText import adjust_text
    adjust_text(texts, ax=ax, only_move={"text": "xy"}, expand=(1.25, 1.6), ensure_inside_axes=True, max_move=None)
except ImportError:
    pass
for k, c in col.items():
    ax.scatter([], [], c=c, label=k, s=60)
ax.legend(frameon=False, loc="lower left", fontsize=12); ax.axis("off")
fig.tight_layout(); fig.savefig(f"{OUT}/Figure2_evidence_network.png", dpi=300)
print("03 done", summ)
