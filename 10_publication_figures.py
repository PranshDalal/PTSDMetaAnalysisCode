"""
10_publication_figures.py
Draws manuscript Figures 1, 4, 5 and 6 and Supplementary Figure S1 (Figures 2, 3 and S2 are drawn
by 03 and 04). Reads only files already written by earlier scripts; changes no estimates.
  Figure 1: flow diagram                    <- data/missing_crosstabs.json ("flow")
  Figure 4: ML permutation importance      <- output/study1/S1d_ml_importance_rank.csv
  Figure 5: pooled g by comparator         <- output/study2/Table1_category_specific_estimates.csv,
                                              output/study2/Table_S_inactive_split.csv
  Figure 6: unadjusted vs bias-adjusted    <- output/study2/Table4_bias_adjusted_estimates.csv,
                                              output/study2/placeholder_values_robma.csv (if present)
  Figure S1: correlation structure         <- output/study1/S1a_spearman.csv
"""
import os, re
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

O1 = os.environ.get("PTSD_OUT", "output/study1")
O2 = os.environ.get("PTSD_OUT2", "output/study2")
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
BLUE, RED, ORANGE, GREY = "#4C72B0", "#C44E52", "#DD8452", "#555555"

# ---------- Figure 4 ----------
NICE = {"active_comparator": "Active (vs. inactive) comparator", "mod_psychotherapy": "Psychotherapy",
        "military_pct": "Military / veteran sample", "mod_pharmacotherapy": "Pharmacotherapy",
        "mod_other": "Other modality", "duration_weeks": "Planned duration (weeks)",
        "mod_CIH": "Complementary / integrative health", "individual_format": "Individual format",
        "mod_combined": "Combined treatment", "female_pct": "Proportion female",
        "rob_ord": "Risk of bias (ordinal)", "log_n": "Log sample size", "pub_year": "Publication year",
        "age_mean": "Mean age"}
r = pd.read_csv(f"{O1}/S1d_ml_importance_rank.csv", index_col=0).iloc[:, 0].head(12)[::-1]
fig, ax = plt.subplots(figsize=(7.5, 5))
ax.barh([NICE.get(k, k) for k in r.index], r.values, color=[BLUE if v >= 0 else "#B0B0B0" for v in r.values])
ax.axvline(0, color=GREY, lw=.8)
ax.set_xlabel("Permutation importance\n(increase in weighted MSE on held-out folds)")
fig.tight_layout(); fig.savefig(f"{O1}/Figure4_ml_importance.png", dpi=300); plt.close(fig)

# ---------- Figure 5 ----------
cat = pd.read_csv(f"{O2}/Table1_category_specific_estimates.csv").set_index("category")
sub = pd.read_csv(f"{O2}/Table_S_inactive_split.csv").set_index("category")
rows = [("Inactive control", cat.loc["inactive"], True, RED),
        ("Waitlist / no treatment", sub.loc["waitlist_none"], False, RED),
        ("Treatment-as-usual", sub.loc["TAU"], False, RED),
        ("Other inactive", sub.loc["other_inactive"], False, RED),
        ("Pill placebo", sub.loc["pill_placebo"], False, RED),
        ("Active control", cat.loc["active"], True, ORANGE),
        ("Head-to-head", cat.loc["head_to_head"], True, GREY)]
fig, ax = plt.subplots(figsize=(7.5, 4.2))
for i, (lab, d, main, c) in enumerate(rows):
    y = len(rows) - 1 - i
    ax.errorbar(d.est, y, xerr=[[d.est - d.lo], [d.hi - d.est]], fmt="s" if main else "o", color=c,
                ms=8 if main else 6, capsize=3, lw=1.6 if main else 1.1)
    ax.text(0.62, y, (f"{d.est:.2f} [{d.lo:.2f}, {d.hi:.2f}]   k = {int(d.k)}").replace("-", "\u2212"), va="center", fontsize=9.5)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([("" if m else "    ") + l for l, _, m, _ in rows][::-1])
for t, (_, _, m, _) in zip(ax.get_yticklabels(), rows[::-1]):
    t.set_fontweight("bold" if m else "normal")
ax.axvline(0, color=GREY, ls="--", lw=.8)
ax.set_xlim(-1.35, 0.6); ax.set_xlabel("Pooled Hedges' g (95% CI); negative favors the treatment")
fig.tight_layout(); fig.subplots_adjust(right=0.70); fig.savefig(f"{O2}/Figure5_comparator_estimates.png", dpi=300); plt.close(fig)

# ---------- Figure 6 ----------
b = pd.read_csv(f"{O2}/Table4_bias_adjusted_estimates.csv")
mlab = {"naive 3-level RVE": "Unadjusted\n(three-level RVE)", "PET": "PET", "3PSM (one ES/study)": "Selection model\n(3PSM)"}
b["method"] = b.method.map(mlab)
rob_path = f"{O2}/placeholder_values_robma.csv"
if os.path.exists(rob_path):
    rb = pd.read_csv(rob_path).set_index("tag").value
    for key, s in [("ALL_EXCL_H2H", "all_excl_h2h"), ("INACTIVE", "inactive"), ("ACTIVE", "active")]:
        nums = [float(x.replace("−", "-")) for x in re.findall(r"[-−]?\d+\.\d+", rb[f"ROBMA_MU_{key}"])]
        b.loc[len(b)] = [s, "RoBMA\n(model-averaged)", *nums[:3]]
methods = list(dict.fromkeys(b.method))
subs = [("all_excl_h2h", "All treatment vs. control", BLUE), ("inactive", "Inactive controls", RED),
        ("active", "Active controls", ORANGE)]
fig, ax = plt.subplots(figsize=(8, 4.8))
for j, (s, lab, c) in enumerate(subs):
    d = b[b.subset == s].set_index("method").reindex(methods)
    ys = [len(methods) - 1 - i + (0.22 - 0.22 * j) for i in range(len(methods))]
    ax.errorbar(d.est, ys, xerr=[d.est - d.lo, d.hi - d.est], fmt="o", color=c, capsize=3, ms=6, label=lab)
ax.set_yticks(range(len(methods))); ax.set_yticklabels(methods[::-1])
for y in range(len(methods) - 1):
    ax.axhline(y + 0.5, color="#DDDDDD", lw=.6)
ax.axvline(0, color=GREY, ls="--", lw=.8)
ax.set_xlabel("Hedges' g (95% CI or CrI); negative favors the treatment")
ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0))
fig.tight_layout(); fig.savefig(f"{O2}/Figure6_bias_adjusted.png", dpi=300); plt.close(fig)


# ---------- Supplementary Figure S1 (readable labels; same rho matrix and linkage as 02) ----------
import numpy as np
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import squareform
NICE.update({"inactive_comparator": "Inactive comparator"})
rho = pd.read_csv(f"{O1}/S1a_spearman.csv", index_col=0)
D = 1 - rho.abs().values; np.fill_diagonal(D, 0)
Z = linkage(squareform(D, checks=False), "average")
labs = [NICE.get(c, c) for c in rho.index]
order = dendrogram(Z, no_plot=True, labels=list(rho.index))["ivl"]
R = rho.loc[order, order]
fig = plt.figure(figsize=(11, 9.5))
axd = fig.add_axes([0.01, 0.30, 0.10, 0.62]); axh = fig.add_axes([0.38, 0.30, 0.50, 0.62]); axc = fig.add_axes([0.90, 0.30, 0.02, 0.62])
dn = dendrogram(Z, orientation="left", ax=axd, no_labels=True, color_threshold=0.7, above_threshold_color="#888888")
order = [rho.index[k] for k in dn["leaves"]]                # leaves listed bottom-to-top; axis flipped below
R = rho.loc[order, order]
axd.set_ylim(0, 10 * len(order)); axd.axis("off")
im = axh.imshow(R.values[:, ::-1], cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto", origin="lower")
nl = [NICE.get(c, c) for c in order]
axh.set_xticks(range(len(order))); axh.set_xticklabels(nl[::-1], rotation=60, ha="right", fontsize=12)
axh.set_yticks(range(len(order))); axh.set_yticklabels(nl, fontsize=12)
for (r_, c_), v in np.ndenumerate(R.values):
    if r_ != c_ and abs(v) >= .3: axh.text(len(order) - 1 - c_, r_, f"{v:.2f}".replace("-", "\u2212"), ha="center", va="center", fontsize=9, color="white" if abs(v) > .5 else "black")
cb = fig.colorbar(im, cax=axc); cb.set_label("Spearman ρ", fontsize=12)
fig.savefig(f"{O1}/FigureS1_correlation_structure.png", dpi=300); plt.close(fig)

# ---------- Figure 1: flow diagram (counts computed with the extract; see 01_build_dataset.py) ----------
import json
F = json.load(open(os.environ.get("PTSD_MISSING", "data/missing_crosstabs.json")))["flow"]
assert F["total"] - F["missing_g"] == F["poolable"]
assert F["poolable"] - sum(F[k] for k in ["omnibus_or_unmatched", "ctl_vs_ctl", "completer", "other_population",
                                          "non_post_treatment", "duplicates"]) == F["primary_ITT_post"]
nt = pd.read_csv(f"{O1}/Table1_trial_descriptives.csv").set_index("variable").loc["n_total", "trials"]
fig, ax = plt.subplots(figsize=(10, 8)); ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
BB = dict(boxstyle="round,pad=0.9,rounding_size=0.6", fc="white", ec="#333333", lw=1.3)
def box(x, y, text, bold=False):
    ax.text(x, y, text, ha="center", va="center", fontsize=11, linespacing=1.35,
            fontweight="bold" if bold else "normal", bbox=BB)
def arrow(x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", color="#333333", lw=1.3, mutation_scale=14))
c = lambda v: f"{v:,}"
cx, rx = 27, 76
box(cx, 92, f"Between-arm comparisons in the PTSD-Repository\n(continuous PTSD outcomes, November 2026 release)\nn = {c(F['total'])}")
box(rx, 76, f"Excluded: g or SE missing\nn = {c(F['missing_g'])}")
box(cx, 60, f"Comparisons with Hedges' g and SE\nn = {c(F['poolable'])}")
excl = F["poolable"] - F["primary_ITT_post"]
box(rx, 36, f"Excluded (n = {c(excl)})\n\nOmnibus or unmatched arms: {F['omnibus_or_unmatched']}\nControl vs. control: {F['ctl_vs_ctl']}\n"
            f"Completer-only estimates: {F['completer']}\nOther non-ITT estimates: {F['other_population']}\nNot at post-treatment: {F['non_post_treatment']}\n"
            f"Duplicate entries: {F['duplicates']}")
box(cx, 9, f"Primary analytic corpus\nITT, post-treatment\nk = {F['primary_ITT_post']} effect sizes from {int(nt)} trials", bold=True)
arrow(cx, 85, cx, 65.5); arrow(cx, 54.5, cx, 15.5); arrow(cx, 76, 63.5, 76); arrow(cx, 36, 60.5, 36)
fig.savefig(f"{os.path.dirname(O1) or '.'}/Figure1_flow.png", dpi=300, bbox_inches="tight", pad_inches=0.2); plt.close(fig)
print("10 done: Figures 1, 4, 5, 6 and S1")
