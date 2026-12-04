#!/usr/bin/env python3
"""Whole-record classification with the 23-descriptor temporal representation.

Purpose: the FSJ manuscript describes a 23-feature temporal representation
(leakage/cumfeat2.py fvec -> dyn), but the whole-record comparison quoted in the
Discussion came from Step4/analysis_main.py R1_temporal, which is a 35-feature
set (it adds t10/t50/t90 per channel). This script recomputes the whole-record
comparison on the representation the manuscript actually describes, under this
paper's stated design: RF(200, class-balanced), StratifiedKFold(4), 5 seeds,
macro-F1, paired test over the 20 fold scores, bootstrap CI from 2000 resamples.

Features are taken at the END of each record (k = n) on the absolute 10 s grid
with the elapsed-seconds time axis, i.e. the duration-independent settings.
"""
import json, numpy as np
from pathlib import Path
from scipy import stats
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import f1_score

import importlib.util
spec = importlib.util.spec_from_file_location("cumfeat2", "leakage/cumfeat2.py")
cf = importlib.util.module_from_spec(spec); spec.loader.exec_module(cf)

y = cf.y; N = cf.N
DYN = np.zeros((N, 23)); STA = np.zeros((N, 7))
for i in range(N):
    n = cf.CUM["absT"][i]["n"]
    d, s = cf.fvec(i, n, "absT", "sec")
    DYN[i] = d; STA[i] = s
DYN = np.nan_to_num(DYN); STA = np.nan_to_num(STA)

def run(X):
    out = []
    for seed in range(5):
        skf = StratifiedKFold(n_splits=4, shuffle=True, random_state=seed)
        for tr, te in skf.split(X, y):
            clf = RandomForestClassifier(n_estimators=200, class_weight="balanced",
                                         random_state=seed, n_jobs=-1).fit(X[tr], y[tr])
            out.append(f1_score(y[te], clf.predict(X[te]), average="macro"))
    return np.array(out)

def cohens_d(a, b):
    a, b = np.asarray(a), np.asarray(b); na, nb = len(a), len(b)
    sp = np.sqrt(((na-1)*a.var(ddof=1) + (nb-1)*b.var(ddof=1))/(na+nb-2) + 1e-12)
    return float((a.mean() - b.mean())/(sp + 1e-12))

def boot_ci(x, n=2000, seed=0):
    rng = np.random.default_rng(seed); x = np.asarray(x)
    bs = [rng.choice(x, len(x), replace=True).mean() for _ in range(n)]
    return [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]

def paired(a, b):
    d = np.asarray(a) - np.asarray(b)
    if len(d) < 3 or np.allclose(d, 0): return "t-test", 1.0
    if stats.shapiro(d).pvalue > 0.05: return "paired t-test", float(stats.ttest_rel(a, b).pvalue)
    return "Wilcoxon", float(stats.wilcoxon(a, b).pvalue)

f_dyn = run(DYN); f_sta = run(STA)
test, p = paired(f_dyn, f_sta)
res = {
 "purpose": "whole-record classification, 23-descriptor temporal vs 7-scalar static",
 "design": {"classifier": "RandomForest(200, class_weight=balanced)",
            "cv": "StratifiedKFold(4)", "seeds": 5, "n_scores": int(len(f_dyn)),
            "metric": "macro-F1", "features_at": "end of record (k=n)",
            "grid": "absolute 10 s", "time_axis": "elapsed seconds",
            "bootstrap_resamples": 2000},
 "n_features": {"temporal": 23, "static": 7},
 "temporal": {"f1_mean": float(f_dyn.mean()), "f1_std": float(f_dyn.std(ddof=1)),
              "ci95": boot_ci(f_dyn)},
 "static":   {"f1_mean": float(f_sta.mean()), "f1_std": float(f_sta.std(ddof=1)),
              "ci95": boot_ci(f_sta, seed=1)},
 "comparison": {"test": test, "p": p, "cohens_d": cohens_d(f_dyn, f_sta),
                "delta_mean": float((f_dyn - f_sta).mean()),
                "delta_ci95": boot_ci(f_dyn - f_sta, seed=2)},
 "per_fold_scores": {"temporal": [float(v) for v in f_dyn],
                     "static":   [float(v) for v in f_sta]},
}
Path("leakage/wholerecord23.json").write_text(json.dumps(res, indent=2))
print(json.dumps({k: v for k, v in res.items() if k != "per_fold_scores"}, indent=2))
