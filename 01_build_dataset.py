"""
01_build_dataset.py
Builds the analytic file data/analytic_comparisons.csv (columns in schema.md) and the missing-data
cross-tabulations data/missing_crosstabs.json directly from three tables of the PTSD Trials
Standardized Data Repository (https://ptsd-va.data.socrata.com; release updated November 5-6, 2026),
saved as CSV exports in data/raw/:

    PTSD_Continuous_Outcomes_Between_Arms.csv   (udp2-wgg5)  one row per between-arm comparison
    Study_Interventions.csv                     (jckr-i5ky)  one row per arm
    Sample_Characteristics.csv                  (yd5e-48pf)  one row per trial

Selection (the counts in Figure 1):
  1. an EPC-calculated standardized effect size (Hedges' g) and its SE are present;
  2. the comparison is pairwise ("X vs Y") and both arms are found in the interventions table
     (otherwise "omnibus or unmatched");
  3. at least one arm is a treatment arm (arm-level Treatment Focus "PTSD" or "PTSD+SUD"),
     i.e. control-versus-control contrasts are dropped;
  4. Analysis Type begins with "ITT" (rows beginning with "Completer" are counted separately
     from other non-ITT populations);
  5. Assessment Point = 0 (post-treatment).
Each comparison is oriented so that arm 1 is the treatment arm; when the repository lists the
control first, the arms are swapped and the sign of g is flipped. The repository's g is arm 1
minus arm 2 on symptom scales, so NEGATIVE g favors the treatment. The comparator category comes
from the arm-level focus of arm 2 (inactive control, active control, or a second treatment arm =
head-to-head). Exact duplicate comparisons (same trial, arms, measure and g/SE, including the same
contrast entered in both arm orders) are kept once.

    python3 01_build_dataset.py            (reads data/raw/, writes data/)
"""
import json, os, re
import numpy as np, pandas as pd

RAW = os.environ.get("PTSD_RAW", "data/raw")
OUT_CSV = os.environ.get("PTSD_DATA", "data/analytic_comparisons.csv")
OUT_JSON = os.environ.get("PTSD_MISSING", "data/missing_crosstabs.json")

ba = pd.read_csv(f"{RAW}/PTSD_Continuous_Outcomes_Between_Arms.csv", dtype=str, keep_default_na=False)
arms = pd.read_csv(f"{RAW}/Study_Interventions.csv", dtype=str, keep_default_na=False)
smp = pd.read_csv(f"{RAW}/Sample_Characteristics.csv", dtype=str, keep_default_na=False)

G = "EPC Calculated: Comparison Standardized Effect Size"
SE = G + " Standard Error"
TREATMENT = {"PTSD", "PTSD+SUD"}
CONTROL = {"Inactive Control", "Active Control"}
FLAGS = {"Psychotherapy": "psychotherapy", "Pharmacotherapy": "pharmacotherapy", "CIH": "CIH",
         "Nonpharmacologic Biologic": "other", "Nonpharmacologic Cognitive": "other",
         "Collaborative Care": "other", "Other Study Class": "other"}
FLAG_CODE = {"Psychotherapy": "P", "Pharmacotherapy": "F", "CIH": "H", "Nonpharmacologic Biologic": "B",
             "Nonpharmacologic Cognitive": "N", "Collaborative Care": "K", "Other Study Class": "O"}

num = lambda s: pd.to_numeric(s.replace("", np.nan), errors="coerce")
def lead_number(s):
    m = re.match(r"\s*(?:up to\s*)?(\d+(?:\.\d+)?)", str(s))
    return float(m.group(1)) if m else np.nan

# ---------------------------------------------------------------- arm lookups
arms["sid"] = arms["Author, Year (Study level)"]
A = arms.set_index(["sid", "Intervention Group"])
def arm(col, sid, a):
    try:
        return A.at[(sid, a), col]
    except KeyError:
        return None
def modality_code(sid, a):
    on = [c for f, c in FLAG_CODE.items() if arm(f, sid, a) == "Yes"]
    return "M" if len(on) > 1 else (on[0] if on else "O")
MOD = {"P": "psychotherapy", "F": "pharmacotherapy", "H": "CIH", "B": "other", "N": "other",
       "K": "other", "O": "other", "M": "combined"}

# ---------------------------------------------------------------- classify every comparison
d = ba.copy()
d["sid"] = d["Author, Year"]
xy = d["Arms Compared"].str.extract(r"^([A-F]) vs ([A-F])$")
d["x1"], d["x2"] = xy[0], xy[1]
d["f1"] = [arm("Treatment Focus (Arm level)", s, a) if isinstance(a, str) else None for s, a in zip(d.sid, d.x1)]
d["f2"] = [arm("Treatment Focus (Arm level)", s, a) if isinstance(a, str) else None for s, a in zip(d.sid, d.x2)]
d["has_g"] = (d[G] != "") & (d[SE] != "")
unmatched = d.f1.isna() | d.f2.isna()
ctl_ctl = ~unmatched & d.f1.isin(CONTROL) & d.f2.isin(CONTROL)
flip = ~unmatched & d.f1.isin(CONTROL) & d.f2.isin(TREATMENT)
d["a1"] = np.where(flip, d.x2, d.x1)
d["a2"] = np.where(flip, d.x1, d.x2)
f_ctl = np.where(flip, d.f1, d.f2)
d["comp"] = np.select([unmatched, ctl_ctl, f_ctl == "Inactive Control", f_ctl == "Active Control"],
                      ["X", "C", "I", "A"], "H")
d["mod_code"] = [modality_code(s, a) if c in "IAH" else None for s, a, c in zip(d.sid, d.a1, d.comp)]

# ---------------------------------------------------------------- missing-data cross-tabulations
def xtab(key):
    t = d.groupby(key).has_g.agg(with_g="sum", n="size")
    return {str(k): [int(r.with_g), int(r.n - r.with_g)] for k, r in t.iterrows()}
d["decade"] = (num(d["Study Publication Year"]) // 10 * 10).astype("Int64").astype(str)
d["mod_x"] = d.mod_code.fillna("control arm 1 / unmatched")
crosstabs = {"_note": "All between-arm comparisons in the release; each cell = [n with g and SE, n missing g or SE]. "
                      "Comparator: I inactive, A active, H head-to-head, C control-vs-control, X omnibus/unmatched. "
                      "Modality of the treatment arm: P psychotherapy, F pharmacotherapy, H CIH, B nonpharmacologic "
                      "biological, N nonpharmacologic cognitive, K collaborative care, O other, M combined.",
             "comparator": xtab("comp"), "decade": xtab("decade"), "modality": xtab("mod_x"),
             "rob": xtab("Overall ROB Assessment (Study Level)")}

# ---------------------------------------------------------------- selection with flow counts
p = d[d.has_g]
flow = {"total": len(d), "missing_g": int((~d.has_g).sum()), "poolable": len(p)}
flow["omnibus_or_unmatched"] = int((p.comp == "X").sum()); p = p[p.comp != "X"]
flow["ctl_vs_ctl"] = int((p.comp == "C").sum()); p = p[p.comp != "C"]
at = p["Analysis Type"]
flow["completer"] = int(at.str.startswith("Completer").sum())
flow["other_population"] = int((~at.str.startswith("Completer") & ~at.str.startswith("ITT")).sum())
p = p[at.str.startswith("ITT")]
flow["non_post_treatment"] = int((p["Assessment Point"] != "0").sum()); p = p[p["Assessment Point"] == "0"].copy()
p["g"] = np.where(flip[p.index], -num(p[G]), num(p[G]))
p["se"] = num(p[SE])
key = ["sid", "a1", "a2", "PTSD Outcome Measure", "PTSD Outcome Measure Detail", "g", "se"]
flow["duplicates"] = int(p.duplicated(key).sum())
p = p.drop_duplicates(key)
flow["primary_ITT_post"] = len(p)
crosstabs["flow"] = flow

# ---------------------------------------------------------------- analytic file
sm = smp.set_index("Study ID")
fem = num(sm["Female Percent"]); fem = fem.where(fem <= 1, fem / 100)   # one trial recorded on a 0-100 scale
study = pd.DataFrame({
    "pub_year": num(sm["Study Publication Year"]), "n_study": num(sm["N Randomized"]),
    "military_pct": sm["Military Status"].map({"Veteran": 1.0, "Active Duty Military": 1.0, "Community": 0.0, "Mixed": 0.5}),
    "age_mean": num(sm["Age Mean"]), "female_pct": fem,
    "trauma_type": sm["Trauma Type"].replace("", np.nan),
    "rob_overall": sm["Risk of Bias Rating"].str.lower().replace("", np.nan),
})
get = lambda col, which: [arm(col, s, a) for s, a in zip(p.sid, p[which])]
out = pd.DataFrame({
    "study_id": p.sid.values, "g": p.g.values, "var_g": (p.se ** 2).values,
    "comparator_type": p.comp.map({"I": "inactive", "A": "active", "H": "head_to_head"}).values,
    "comparator_detail": get("Standardized Treatment Name", "a2"),
    "treatment_modality": p.mod_code.map(MOD).values,
    "trt_label": get("Standardized Treatment Name", "a1"), "ctl_label": get("Standardized Treatment Name", "a2"),
    "arm1_id": (p.sid + "_" + p.a1).values, "arm2_id": (p.sid + "_" + p.a2).values,
    "n_arm1": pd.to_numeric(pd.Series(get("Arm N Randomized", "a1")).replace("", np.nan), errors="coerce").values,
    "n_arm2": pd.to_numeric(pd.Series(get("Arm N Randomized", "a2")).replace("", np.nan), errors="coerce").values,
    "outcome_scale": p["PTSD Outcome Measure"].values, "analysis_population": "ITT", "timepoint": "post",
    "format": pd.Series(get("Format", "a1")).str.lower().replace({"": np.nan}).values,
    "duration_weeks": [lead_number(x) for x in get("Treatment Duration", "a1")],
})
out = out.join(study, on="study_id")
out["n_total"] = (out.n_arm1 + out.n_arm2).fillna(out.n_study)
out = out.drop(columns="n_study").sort_values(["study_id"], kind="stable").reset_index(drop=True)
out["es_id"] = np.arange(1, len(out) + 1)
out.to_csv(OUT_CSV, index=False)
json.dump(crosstabs, open(OUT_JSON, "w"), indent=1)
print(f"{len(out)} effect sizes from {out.study_id.nunique()} trials -> {OUT_CSV}")
print("flow:", flow)
