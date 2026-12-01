"""Study 1d: machine learning prediction of effect size with trial-grouped cross-validation.

Target = unit-level Hedges' g (trial x comparator category). Models: mean-only baseline,
ridge regression, random forest, gradient boosting. GroupKFold by trial (10 folds,
repeated 5x with shuffled group assignment) so that no trial contributes to both training
and test data. Imputation and scaling are fit inside each training fold. Observations are
weighted by 1/(v_i + tau^2). Permutation importance is computed on held-out folds.
                                                        python3 05_study1_ml.py
"""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
from sklearn.inspection import permutation_importance
from sklearn.dummy import DummyRegressor
from s1_common import OUT, SEED, feature_matrix, load_all, ph_tags, units

rng = np.random.default_rng(SEED)
u = units(load_all()).reset_index(drop=True)
X = feature_matrix(u, include_comparator=True, complete_case=False, standardize=False)
y = u.g.values; groups = u.study_id.values
# DerSimonian-Laird tau^2 for weights
wi = 1 / u.var_g.values; mu = np.sum(wi * y) / wi.sum()
Qs = np.sum(wi * (y - mu) ** 2); tau2 = max(0, (Qs - (len(y) - 1)) / (wi.sum() - (wi ** 2).sum() / wi.sum()))
sw = 1 / (u.var_g.values + tau2)

models = {
    "baseline (weighted mean)": DummyRegressor(),
    "ridge": make_pipeline(SimpleImputer(strategy="median", add_indicator=True), StandardScaler(), Ridge(alpha=1.0)),
    "random forest": make_pipeline(SimpleImputer(strategy="median", add_indicator=True),
                                   RandomForestRegressor(n_estimators=500, min_samples_leaf=5, random_state=SEED, n_jobs=-1)),
    "gradient boosting": make_pipeline(SimpleImputer(strategy="median", add_indicator=True),
                                       HistGradientBoostingRegressor(max_depth=3, learning_rate=.05, max_iter=300, random_state=SEED)),
}

def wr2(yt, yp, w):
    return 1 - np.sum(w * (yt - yp) ** 2) / np.sum(w * (yt - np.average(yt, weights=w)) ** 2)

res, imps = [], []
for rep in range(5):
    ug = np.unique(groups); relabel = dict(zip(ug, rng.permutation(len(ug))))
    gk = GroupKFold(n_splits=10)
    for name, m in models.items():
        pred = np.zeros_like(y)
        for tr, te in gk.split(X, y, [relabel[x] for x in groups]):
            fitkw = {m.steps[-1][0] + "__sample_weight": sw[tr]} if hasattr(m, "steps") else {"sample_weight": sw[tr]}
            m.fit(X.iloc[tr], y[tr], **fitkw)
            pred[te] = m.predict(X.iloc[te])
            if rep == 0 and name in ("random forest", "gradient boosting"):
                pi = permutation_importance(m, X.iloc[te], y[te], sample_weight=sw[te], n_repeats=10,
                                            random_state=SEED, scoring="neg_mean_squared_error")
                imps.append(pd.DataFrame({"model": name, "feature": X.columns, "importance": pi.importances_mean}))
        res.append(dict(rep=rep, model=name, R2_cv=wr2(y, pred, sw),
                        RMSE_cv=np.sqrt(np.average((y - pred) ** 2, weights=sw))))
res = pd.DataFrame(res)
summ = res.groupby("model").agg(R2_mean=("R2_cv", "mean"), R2_sd=("R2_cv", "std"),
                                RMSE_mean=("RMSE_cv", "mean")).reset_index()
summ.to_csv(f"{OUT}/S1d_ml_performance.csv", index=False)
imp = pd.concat(imps).groupby(["model", "feature"]).importance.mean().reset_index()
imp.to_csv(f"{OUT}/S1d_ml_permutation_importance.csv", index=False)
rank = (imp.groupby("feature").importance.mean().sort_values(ascending=False))
rank.to_csv(f"{OUT}/S1d_ml_importance_rank.csv")

# label-permutation check for the best model: is cross-validated R2 above chance?
best = summ.sort_values("R2_mean", ascending=False).iloc[0].model
m = models[best]; null = []
for i in range(50):
    yp = rng.permutation(y); pred = np.zeros_like(y)
    for tr, te in GroupKFold(10).split(X, yp, groups):
        fitkw = {m.steps[-1][0] + "__sample_weight": sw[tr]} if hasattr(m, "steps") else {"sample_weight": sw[tr]}
        m.fit(X.iloc[tr], yp[tr], **fitkw); pred[te] = m.predict(X.iloc[te])
    null.append(wr2(yp, pred, sw))
p_best = (1 + np.sum(np.array(null) >= summ.set_index("model").loc[best, "R2_mean"])) / (1 + len(null))
s = summ.set_index("model")
ph_tags({"S1_ML_UNITS": len(u), "S1_ML_TRIALS": int(u.study_id.nunique()),
         "S1_ML_R2": "; ".join(f"{k}: R² = {v.R2_mean:.3f} (SD {v.R2_sd:.3f})" for k, v in s.iterrows()),
         "S1_ML_BEST": f"{best}, label-permutation p = {p_best:.3f}",
         "S1_ML_TOP_FEATURES": "; ".join(rank.head(4).index)})

print("05 done\n", summ)
