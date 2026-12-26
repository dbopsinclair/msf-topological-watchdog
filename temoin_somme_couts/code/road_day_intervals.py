#!/usr/bin/env python3
"""Road test, 2024: hit rate and precision of each method with intervals that resample the 12 days.
usage: road_day_intervals.py <test_donnees_reelles/tables/localization_cases.csv> <robustesse/tables/road_case_day.csv> <out csv>"""
import sys, numpy as np, pandas as pd
L = pd.read_csv(sys.argv[1]); day = pd.read_csv(sys.argv[2]).set_index("case").day; r = np.random.default_rng(1); T = []
for g in ("road", "knn"):
    l = L[(L.kind == g) & (L.month == 2024) & (L.k > 0)].set_index("case")
    for m in ("MSF", "CAD", "DeltaCon", "EdgeDiff", "random"):
        for ms in ("hit", "prec"):
            d = l[f"{ms}_{m}"].astype(float).dropna(); G = d.groupby(day.reindex(d.index).values).agg(["sum", "size"]).values; i = r.integers(len(G), size=(5000, len(G))); S = G[i].sum(1); T.append((g, m, ms, len(d), len(G), d.mean(), *np.quantile(S[:, 0] / S[:, 1], [.025, .975])))
D = pd.DataFrame(T, columns="graph method measure n days mean lo_day hi_day".split()); D.to_csv(sys.argv[3], index=False); print(D.round(3).to_string())
