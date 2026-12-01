"""Study 1c: topological data analysis of the design/sample feature space.

Unit = trial x comparator category (treatment-vs-control comparisons), see s1_common.units().
Features are standardized design and sample characteristics; NO analyst-chosen weights,
and the effect size g is never part of the feature space.

(1) Mapper (KeplerMapper): PCA(2) lens, cubical cover, DBSCAN clustering.
    Test: does effect size vary across Mapper nodes more than expected by chance?
    Statistic T = size-weighted variance of node-mean g. The Mapper graph depends only
    on X, so the null is obtained by permuting g across units (999 permutations).
    Run for raw g and for g residualized on comparator type, over a 4 x 3 grid of
    cover parameters to show (in)stability.
(2) Persistent homology (Ripser, Vietoris-Rips, H0 and H1).
    Null A: features permuted independently by column (destroys dependence between
            features): is there more topological structure than in structureless data?
    Null B: do units with large vs small effects (top vs bottom tertile of g) occupy
            differently shaped regions? Wasserstein distance between their diagrams
            vs random splits of the same sizes.
                                                   python3 04_study1_tda.py
"""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, networkx as nx
import kmapper as km
from sklearn.decomposition import PCA
from sklearn.cluster import DBSCAN
from sklearn.neighbors import NearestNeighbors
from ripser import ripser
from persim import wasserstein
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import os
from s1_common import OUT, SEED, feature_matrix, load_all, ph_tags, save_json, units

rng = np.random.default_rng(SEED)
N_PERM = int(os.environ.get("N_PERM", 999))
N_PERM_PH = int(os.environ.get("N_PERM_PH", 199))

u = units(load_all())
X = feature_matrix(u, include_comparator=True)
u = u.loc[X.index].reset_index(drop=True); X = X.reset_index(drop=True)
g = u.g.values
# residualize g on comparator type (inverse-variance weighted means)
w = 1 / u.var_g.values
g_res = g.copy()
for c in u.comparator_type.unique():
    m = (u.comparator_type == c).values
    g_res[m] = g[m] - np.average(g[m], weights=w[m])
ph_tags({"S1_TDA_UNITS": len(u), "S1_TDA_FEATURES": X.shape[1]})

# ------------------------------------------------------------------ Mapper ---
lens = PCA(n_components=2, random_state=SEED).fit_transform(X.values)
kd = NearestNeighbors(n_neighbors=6).fit(X.values).kneighbors(X.values)[0][:, -1]
EPS = float(np.percentile(kd, 75))
mapper = km.KeplerMapper(verbose=0)

def node_stat(graph, y):
    members = graph["nodes"]
    sizes = np.array([len(v) for v in members.values()])
    means = np.array([y[v].mean() for v in members.values()])
    return np.average((means - np.average(means, weights=sizes)) ** 2, weights=sizes)

grid = []
best = None
for n_cubes in [6, 8, 10, 12]:
    for ov in [0.3, 0.4, 0.5]:
        graph = mapper.map(lens, X.values, cover=km.Cover(n_cubes=n_cubes, perc_overlap=ov),
                           clusterer=DBSCAN(eps=EPS, min_samples=3))
        if len(graph["nodes"]) < 3:
            continue
        row = dict(n_cubes=n_cubes, overlap=ov, nodes=len(graph["nodes"]),
                   edges=sum(len(v) for v in graph["links"].values()),
                   coverage=len(set(i for v in graph["nodes"].values() for i in v)) / len(u))
        for lab, y in [("g", g), ("g_resid", g_res)]:
            T = node_stat(graph, y)
            null = np.array([node_stat(graph, rng.permutation(y)) for _ in range(N_PERM)])
            row[f"T_{lab}"] = T; row[f"p_{lab}"] = (1 + (null >= T).sum()) / (1 + N_PERM)
        grid.append(row)
        if n_cubes == 8 and ov == 0.5:
            best = graph
grid = pd.DataFrame(grid); grid.to_csv(f"{OUT}/S1c_mapper_grid.csv", index=False)
ph_tags({"S1_MAPPER_P_RAW": f"{(grid.p_g < .05).sum()} of {len(grid)} cover settings p < .05 (median p = {grid.p_g.median():.3f})",
         "S1_MAPPER_P_RESID": f"{(grid.p_g_resid < .05).sum()} of {len(grid)} cover settings p < .05 (median p = {grid.p_g_resid.median():.3f})",
         "S1_MAPPER_EPS": f"{EPS:.2f}"})

# node profiles for the reference cover (8 cubes, 50% overlap)
if best is not None:
    prof = []
    for nid, mem in best["nodes"].items():
        mem = np.array(mem)
        prof.append(dict(node=nid, size=len(mem), mean_g=g[mem].mean(), mean_g_resid=g_res[mem].mean(),
                         pct_active_comparator=u.active_comparator.values[mem].mean(),
                         top_modality=(lambda m: m.iloc[0] if len(m) else None)(pd.Series(u.treatment_modality.values[mem]).dropna().mode()),
                         **{f"z_{c}": X[c].values[mem].mean() for c in X.columns}))
    prof = pd.DataFrame(prof).sort_values("mean_g"); prof.to_csv(f"{OUT}/S1c_mapper_node_profiles.csv", index=False)
    mapper.visualize(best, path_html=f"{OUT}/S1c_mapper_reference.html", title="PTSD trial feature space",
                     color_values=g, color_function_name="Hedges g")
    H = nx.Graph()
    for nid, mem in best["nodes"].items():
        H.add_node(nid, size=len(mem), mg=g[np.array(mem)].mean())
    for a, bs in best["links"].items():
        for b in bs:
            H.add_edge(a, b)
    pos = nx.spring_layout(H, seed=SEED)
    fig, ax = plt.subplots(figsize=(8, 7))
    nc = [H.nodes[v]["mg"] for v in H]
    nx.draw_networkx_edges(H, pos, ax=ax, alpha=.4)
    sc = nx.draw_networkx_nodes(H, pos, ax=ax, node_color=nc, cmap="RdBu", vmin=-1.2, vmax=0.2,
                                node_size=[20 + 6 * H.nodes[v]["size"] for v in H])
    fig.colorbar(sc, ax=ax, label="Node mean Hedges' g (negative = larger benefit)")
    ax.axis("off"); fig.tight_layout(); fig.savefig(f"{OUT}/Figure3_mapper.png", dpi=300)

# ----------------------------------------------------- persistent homology ---
def diagrams(A):
    dg = ripser(A, maxdim=1)["dgms"]
    return [d[np.isfinite(d[:, 1])] for d in dg]

def tot_pers(d):
    return float((d[:, 1] - d[:, 0]).sum()) if len(d) else 0.0

Xv = X.values
if len(Xv) > 800:
    Xv = Xv[rng.choice(len(Xv), 800, replace=False)]
obs = diagrams(Xv)
obs_stats = dict(H0_total=tot_pers(obs[0]), H1_total=tot_pers(obs[1]), H1_n=len(obs[1]),
                 H1_max=float((obs[1][:, 1] - obs[1][:, 0]).max()) if len(obs[1]) else 0.0)
null = []
for _ in range(N_PERM_PH):
    Xn = np.column_stack([rng.permutation(Xv[:, j]) for j in range(Xv.shape[1])])
    dn = diagrams(Xn)
    null.append(dict(H0_total=tot_pers(dn[0]), H1_total=tot_pers(dn[1]), H1_n=len(dn[1]),
                     H1_max=float((dn[1][:, 1] - dn[1][:, 0]).max()) if len(dn[1]) else 0.0))
null = pd.DataFrame(null)
phA = pd.DataFrame([{"statistic": k, "observed": v, "null_mean": null[k].mean(), "null_sd": null[k].std(),
                     "p_lower": (1 + (null[k] <= v).sum()) / (1 + len(null)),
                     "p_upper": (1 + (null[k] >= v).sum()) / (1 + len(null))} for k, v in obs_stats.items()])
phA.to_csv(f"{OUT}/S1c_ph_structure_vs_null.csv", index=False)

# Null B: large- vs small-effect units
q1, q2 = np.quantile(g, [1 / 3, 2 / 3])
big, small = np.where(g <= q1)[0], np.where(g >= q2)[0]   # negative g = larger benefit
def wdist(i, j):
    a, b = diagrams(X.values[i]), diagrams(X.values[j])
    return wasserstein(a[0], b[0]), wasserstein(a[1], b[1])
W0, W1 = wdist(big, small)
pool = np.concatenate([big, small]); nb = len(big)
nullB = []
for _ in range(N_PERM_PH):
    perm = rng.permutation(pool)
    nullB.append(wdist(perm[:nb], perm[nb:]))
nullB = np.array(nullB)
phB = dict(W_H0=W0, W_H0_p=(1 + (nullB[:, 0] >= W0).sum()) / (1 + len(nullB)),
           W_H1=W1, W_H1_p=(1 + (nullB[:, 1] >= W1).sum()) / (1 + len(nullB)), n_each=nb)
save_json({"structure_vs_null": phA.to_dict("records"), "large_vs_small_effect": phB}, "S1c_ph_summary.json")
a = phA.set_index("statistic")
ph_tags({"S1_PH_H0": f"H0 total persistence {a.loc['H0_total','observed']:.1f} vs null {a.loc['H0_total','null_mean']:.1f} (p = {min(a.loc['H0_total','p_lower'], a.loc['H0_total','p_upper']) * 2:.3f}, two-sided)",
         "S1_PH_H1": f"{obs_stats['H1_n']} H1 features, max lifetime {obs_stats['H1_max']:.2f} vs null {null.H1_max.mean():.2f} (p = {a.loc['H1_max','p_upper']:.3f})",
         "S1_PH_BIGSMALL": f"Wasserstein H0 = {W0:.2f} (p = {phB['W_H0_p']:.3f}), H1 = {W1:.2f} (p = {phB['W_H1_p']:.3f})"})

fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
for k, d in enumerate(obs):
    ax[0].scatter(d[:, 0], d[:, 1], s=8, label=f"H{k}")
lim = max(1e-9, max(d[:, 1].max() for d in obs if len(d)))
ax[0].plot([0, lim], [0, lim], "k--", lw=.8); ax[0].set_xlabel("Birth"); ax[0].set_ylabel("Death"); ax[0].legend()
ax[0].set_title("Observed persistence diagram")
ax[1].hist(null.H0_total, bins=30, color="grey", alpha=.7, label="column-shuffled null")
ax[1].axvline(obs_stats["H0_total"], color="C3", lw=2, label="observed")
ax[1].set_xlabel("H0 total persistence"); ax[1].legend(); ax[1].set_title("Observed vs. column-shuffled null")
fig.tight_layout(); fig.savefig(f"{OUT}/FigureS2_persistent_homology.png", dpi=300)
print("04 done")
