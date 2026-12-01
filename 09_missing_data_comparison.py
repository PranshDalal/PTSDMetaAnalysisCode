"""Compare the 2,689 repository comparisons with vs without a usable g/SE by comparator type, modality,
risk of bias and publication decade (chi-square, Cramer's V), from the cross-tabulations computed with the
build (data/missing_crosstabs.json, written by 01_build_dataset.py).   python3 09_missing_data_comparison.py"""
import json, os, numpy as np, pandas as pd
from scipy.stats import chi2_contingency
src = os.environ.get("PTSD_MISSING", "data/missing_crosstabs.json")
out = os.environ.get("PTSD_OUT2", "output/study2")
os.makedirs(out, exist_ok=True)
J = json.load(open(src)); rows = []; tags = {}
for var, excl in [("comparator", ["X"]), ("modality", ["control arm 1 / unmatched"]), ("rob", []), ("decade", ["1980"])]:
    t = pd.DataFrame(J[var], index=["with_g", "missing"]).T.drop(index=excl, errors="ignore")
    chi2, p, dof, _ = chi2_contingency(t.values)
    v = np.sqrt(chi2 / (t.values.sum() * (min(t.shape) - 1)))
    t["pct_missing"] = (100 * t.missing / (t.with_g + t.missing)).round(1)
    t.to_csv(f"{out}/Table_S_missing_by_{var}.csv")
    rows.append(dict(variable=var, chi2=round(chi2, 2), df=dof, p=p, cramers_v=round(v, 3),
                     pct_missing_range=f"{t.pct_missing.min()}–{t.pct_missing.max()}%"))
res = pd.DataFrame(rows); res.to_csv(f"{out}/Table_S_missing_es_comparison.csv", index=False)
print(res.to_string(index=False))
