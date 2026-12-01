"""Shared helpers for the Study 1 scripts."""
import os, json
import numpy as np, pandas as pd

DATA = os.environ.get("PTSD_DATA", "data/analytic_comparisons.csv")
OUT = os.environ.get("PTSD_OUT", "output/study1")
SEED = 20260724
os.makedirs(OUT, exist_ok=True)

ROB_ORD = {"low": 0, "some concerns": 1, "high": 2}

# continuous / ordinal features describing a comparison's design and sample
NUM_FEATURES = ["military_pct", "female_pct", "age_mean", "rob_ord",
                "log_n", "pub_year", "duration_weeks", "individual_format"]
CAT_FEATURES = ["treatment_modality"]


def load_all():
    d = pd.read_csv(DATA)
    d["study_id"] = d["study_id"].astype(str)
    return d


def primary(d):
    """ITT, post-treatment, excluding control-vs-control (the Study 2 primary corpus)."""
    return d[(d.analysis_population == "ITT") & (d.timepoint == "post") &
             (d.comparator_type.isin(["inactive", "active", "head_to_head"]))].copy()


def units(d):
    """Study 1 analytic unit = one trial x comparator category (treatment-vs-control only).
    Effect sizes within a unit are combined by inverse-variance weighting, which removes
    the multiple-scale / multiple-arm dependence that inflated n in the earlier analyses."""
    p = primary(d)
    p = p[p.comparator_type.isin(["inactive", "active"])].copy()
    p["w"] = 1 / p.var_g
    agg = p.groupby(["study_id", "comparator_type"]).apply(
        lambda x: pd.Series({"g": np.average(x.g, weights=x.w), "var_g": 1 / x.w.sum(),
                             "k": len(x)}), include_groups=False).reset_index()
    first = p.sort_values("var_g").groupby(["study_id", "comparator_type"]).first().reset_index()
    keep = ["study_id", "comparator_type", "comparator_detail", "treatment_modality", "military_pct",
            "female_pct", "age_mean", "rob_overall", "n_total", "pub_year",
            "duration_weeks", "format", "trauma_type"]
    u = agg.merge(first[[c for c in keep if c in first]], on=["study_id", "comparator_type"])
    u["active_comparator"] = (u.comparator_type == "active").astype(int)
    u["rob_ord"] = u.rob_overall.map(ROB_ORD)
    u["log_n"] = np.log(u.n_total)
    u["individual_format"] = (u.format == "individual").astype(float).where(u.format.notna())
    return u


def feature_matrix(u, include_comparator=True, complete_case=True, standardize=True):
    X = u[NUM_FEATURES].copy()
    X = X.join(pd.get_dummies(u[CAT_FEATURES], prefix="mod", dtype=float))
    if include_comparator:
        X["active_comparator"] = u.active_comparator.astype(float)
    X = X.loc[:, X.notna().mean() >= 0.6]          # drop features missing in >40% of units
    X = X.loc[:, X.nunique(dropna=True) > 1]        # drop constant features
    if complete_case:
        X = X.dropna()
    if standardize:
        X = (X - X.mean()) / X.std(ddof=0).replace(0, 1)
    return X


def save_json(obj, name):
    with open(os.path.join(OUT, name), "w") as f:
        json.dump(obj, f, indent=2, default=float)


def ph_tags(new):
    """Accumulate manuscript placeholder values in output/placeholder_values_study1.json."""
    path = os.path.join(OUT, "placeholder_values_study1.json")
    cur = json.load(open(path)) if os.path.exists(path) else {}
    cur.update(new)
    json.dump(cur, open(path, "w"), indent=2, default=str)
