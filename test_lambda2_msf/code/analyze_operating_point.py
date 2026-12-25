#!/usr/bin/env python3
"""Sensitivity to the operating point: strictest calibrated threshold (maximum over the
independent no-event streams) and a threshold sweep. usage: <res> <out>"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import binomtest
from two_stage import DET, SCEN, TOPOS
from analyze_defs import D, WU, H, ci, holm
res, out = Path(sys.argv[1]), Path(sys.argv[2])
far = json.load(open(res / "thresholds.json"))["far"]
mx = {tp: dict(zip(DET, np.max([np.load(p)["S"][WU:].max(0) for p in res.glob(f"cal_virtual_drift_{tp}_*.npz")], axis=0))) for tp in TOPOS}
json.dump(mx, open(out / "thresholds_max.json", "w"), indent=1)
B = {}
for p in sorted(res.glob("bench_*.npz")):
    s, tp, r = p.stem[6:].rsplit("_", 2); z = np.load(p); B[s, tp, int(r)] = (z["S"], int(z["ts"]))
key = ["scenario", "topology", "run"]
loc = pd.concat([pd.read_pickle(p) for p in sorted(res.glob("loc_*.pkl"))]); loc = loc[(loc["mode"] == "far") & (loc.localizer == "MSF") & (loc.truth == "impact") & (loc.truth_size > 0)].set_index(key + ["t"]).F1
valid = set(loc.index.droplevel("t"))
def ev(f):
    """f(topology, channel) -> threshold"""
    rows = []
    for (s, tp, r), (S, ts) in B.items():
        for d, ch in D.items():
            ex = np.any([S[:, DET.index(c)] > f(tp, c) for c in ch], axis=0); ex[:WU] = False
            h = np.flatnonzero(ex); fa = h[0] if len(h) else -1; det = ts <= fa <= ts + H and ts > 0
            rows.append((s, tp, r, d, fa, det, 0 <= fa < ts, (loc[s, tp, r, fa] if det else 0.0) if (s, tp, r) in valid else np.nan))
    return pd.DataFrame(rows, columns=key + ["detector", "first_alarm", "det", "early", "e2e_impact_MSF"])
X = ev(lambda tp, c: mx[tp][c]); e = X[X.scenario != "virtual_drift"]; v = X[X.scenario == "virtual_drift"]
P = e.pivot_table(index=key, columns="detector", values="det").astype(float); t = []
for d in D:
    g = e[e.detector == d]; m, l, h, n = ci(g.det); b = int(((P["lambda2|EdgeCount"] == 1) & (P[d] == 0)).sum()); c = int(((P["lambda2|EdgeCount"] == 0) & (P[d] == 1)).sum())
    t.append(dict(detector=d, n=n, TPR10=m, lo=l, hi=h, early_false_alarm=g.early.mean(), noevent_PFA=(v[v.detector == d].first_alarm >= 0).mean(),
                  e2e_impact_F1_with_MSF=g.e2e_impact_MSF.mean(), only_combined=b, only_other=c, p=binomtest(b, b + c).pvalue if b + c else 1.0))
T = pd.DataFrame(t); i = T.detector != "lambda2|EdgeCount"; T.loc[i, "p_holm"] = holm(T.p[i]); T.to_csv(out / "operating_point_max.csv", index=False)
e.pivot_table(index="scenario", columns="detector", values="det", aggfunc="mean").to_csv(out / "operating_point_max_by_scenario.csv")
sw = []
for k in [.5, .7, .8, .9, 1, 1.1, 1.2, 1.35, 1.5, 1.75, 2, 2.5, 3, 4, 6, 10, 20]:
    x = ev(lambda tp, c: far[tp][c] * k); x = x[x.scenario != "virtual_drift"]
    for d, g in x.groupby("detector"): sw.append((k, d, g.det.mean(), g.early.mean(), g.e2e_impact_MSF.mean()))
sw = pd.DataFrame(sw, columns="multiplier detector TPR10 early e2e_impact_MSF".split()); sw.to_csv(out / "operating_point_sweep.csv", index=False)
print(T.to_string()); print(sw.loc[sw.groupby("detector").TPR10.idxmax()].to_string())
from scipy.stats import wilcoxon
Q = e.pivot_table(index=key, columns="detector", values="e2e_impact_MSF").dropna(); r = []
for d in D:
    if d != "lambda2|EdgeCount":
        q = Q["lambda2|EdgeCount"] - Q[d]; r.append((d, len(q), Q["lambda2|EdgeCount"].mean(), Q[d].mean(), q.mean(), wilcoxon(q).pvalue))
r = pd.DataFrame(r, columns="vs n combined other diff p".split()); r["p_holm"] = holm(r.p); r.to_csv(out / "operating_point_max_wilcoxon.csv", index=False); print(r.to_string())
