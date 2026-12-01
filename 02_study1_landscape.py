"""Study 1a: descriptive landscape, data quality, correlation structure, and how
comparator type co-varies with other design features.   python3 02_study1_landscape.py"""
import numpy as np, pandas as pd
from scipy.stats import chi2_contingency, kruskal
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from s1_common import OUT, ROB_ORD, load_all, ph_tags, primary, units

d = load_all()
p = primary(d)
trial = d.groupby("study_id").first()

# --- data quality --------------------------------------------------------
q = []
for c in ["military_pct", "female_pct"]:
    x = pd.to_numeric(trial[c], errors="coerce")
    q.append(dict(variable=c, trials_reporting=int(x.notna().sum()), gt1=int((x > 1).sum()), lt0=int((x < 0).sum())))
pd.DataFrame(q).to_csv(f"{OUT}/S1a_quality.csv", index=False)

# --- descriptives (trial level, no imputation) ----------------------------
desc = []
for c in ["n_total", "age_mean", "female_pct", "military_pct", "duration_weeks", "pub_year"]:
    x = pd.to_numeric(trial[c], errors="coerce").dropna()
    desc.append(dict(variable=c, trials=len(x), median=x.median(), q1=x.quantile(.25), q3=x.quantile(.75),
                     mean=x.mean(), sd=x.std()))
desc = pd.DataFrame(desc); desc.to_csv(f"{OUT}/Table1_trial_descriptives.csv", index=False)
cats = {}
for c in ["treatment_modality", "format", "rob_overall", "trauma_type"]:
    vc = trial[c].fillna("not reported").value_counts(normalize=True).round(3)
    vc.to_csv(f"{OUT}/Table1_counts_{c}.csv"); cats[c] = vc.to_dict()
mil = (pd.to_numeric(trial.military_pct, errors="coerce") > .5)
dd = desc.set_index("variable")
fmt_row = lambda v, k=1: f"{dd.loc[v,'median']:.{k}f} [{dd.loc[v,'q1']:.{k}f}–{dd.loc[v,'q3']:.{k}f}]"
ph_tags({f"T1_{v.upper()}_N": int(dd.loc[v, "trials"]) for v in dd.index})
ph_tags({"T1_N_TOTAL": fmt_row("n_total", 0), "T1_AGE_MEAN": fmt_row("age_mean"),
         "T1_FEMALE_PCT": fmt_row("female_pct", 2), "T1_DURATION_WEEKS": fmt_row("duration_weeks"),
         "T1_PUB_YEAR": fmt_row("pub_year", 0),
         "T1_MILITARY_N": int(trial.military_pct.notna().sum()),
         "T1_FORMAT_N": int(trial.format.notna().sum()),
         "T1_INDIVIDUAL_PCT": f"{100 * (trial.format.dropna() == 'individual').mean():.1f}%",
         "T1_MODALITY_N": int(trial.treatment_modality.notna().sum())})
ph_tags({"S1_N_TRIALS": int(d.study_id.nunique()), "S1_N_ROWS": int(len(d)),
         "S1_PCT_MILITARY": f"{100 * mil[trial.military_pct.notna()].mean():.1f}%",
         "S1_MEDIAN_N": f"{desc.set_index('variable').loc['n_total', 'median']:.0f}",
         "S1_IQR_N": f"{desc.set_index('variable').loc['n_total', 'q1']:.0f}–{desc.set_index('variable').loc['n_total', 'q3']:.0f}",
         "S1_MODALITY_PCT": {k: f"{100 * v:.1f}%" for k, v in cats["treatment_modality"].items()}})

# --- comparator type vs other design features (Study 2 corpus) -----------
ct_rows = []
for c in ["treatment_modality", "rob_overall", "format"]:
    tb = pd.crosstab(p.drop_duplicates(["study_id", "comparator_type"])[c],
                     p.drop_duplicates(["study_id", "comparator_type"]).comparator_type)
    tb.to_csv(f"{OUT}/S1a_crosstab_comparator_by_{c}.csv")
    chi2, pv, dof, _ = chi2_contingency(tb)
    v = np.sqrt(chi2 / (tb.values.sum() * (min(tb.shape) - 1)))
    ct_rows.append(dict(variable=c, chi2=chi2, df=dof, p=pv, cramers_v=v))
u = p.drop_duplicates(["study_id", "comparator_type"])
for c in ["military_pct", "pub_year"]:
    groups = [pd.to_numeric(g[c], errors="coerce").dropna() for _, g in u.groupby("comparator_type")]
    h, pv = kruskal(*groups)
    ct_rows.append(dict(variable=c, chi2=h, df=len(groups) - 1, p=pv, cramers_v=np.nan))
ct = pd.DataFrame(ct_rows); ct.to_csv(f"{OUT}/S1a_comparator_associations.csv", index=False)
tb = pd.crosstab(u.treatment_modality, u.comparator_detail, normalize="index").round(3)
tb.to_csv(f"{OUT}/S1a_modality_by_comparator_detail_rowpct.csv")
ph_tags({"S1_V_COMP_MODALITY": f"{ct.set_index('variable').loc['treatment_modality', 'cramers_v']:.2f}"})

# --- Spearman correlation structure (trial level) ------------------------
X = trial[["n_total", "age_mean", "female_pct", "military_pct", "duration_weeks", "pub_year"]].apply(pd.to_numeric, errors="coerce")
X["log_n"] = np.log(X.pop("n_total"))
X["rob_ord"] = trial.rob_overall.map(ROB_ORD)
X["individual_format"] = (trial.format == "individual").astype(float)
X = X.join(pd.get_dummies(trial.treatment_modality, prefix="mod", dtype=float))
comp_share = p.groupby("study_id").comparator_type.agg(lambda s: (s == "inactive").mean()).rename("inactive_comparator")
X = X.join(comp_share)
X = X.loc[:, X.notna().sum() >= 30]
rho = X.corr(method="spearman", min_periods=30)
rho.to_csv(f"{OUT}/S1a_spearman.csv")
D = 1 - rho.abs().fillna(0).values; np.fill_diagonal(D, 0)
Z = linkage(squareform(D, checks=False), "average")
cl = fcluster(Z, t=0.7, criterion="distance")
pd.DataFrame({"variable": rho.index, "cluster": cl}).to_csv(f"{OUT}/S1a_variable_clusters.csv", index=False)
units(d).to_csv(f"{OUT}/units.csv", index=False)  # used by 06_study1_sem_interactions.R
print("02 done")
