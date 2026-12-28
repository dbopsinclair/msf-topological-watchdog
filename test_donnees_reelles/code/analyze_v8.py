#!/usr/bin/env python3
"""Tables for real_test_v8.py. usage: analyze_v8.py <out dir>
Thresholds: 95th percentile of the calibration controls of each month pair.
Confidence intervals: bootstrap over accident days (pair, day)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from real_test_2224 import METH

O = Path(sys.argv[1]); B = 1000; rng = np.random.default_rng(20261228)
W = pd.concat([pd.read_csv(p) for p in sorted(O.glob("windows_*.csv"))]); L = pd.concat([pd.read_csv(p) for p in sorted(O.glob("cases_*.csv"))])
DETECTORS = [m for m in METH if m != "EdgeCount"]
KEY = ["pair", "case"]


def day_bootstrap(frame):
    """Mean of each column, with intervals from resampled days."""
    x = frame.drop(columns=["pair", "day"]).astype(float); days = pd.factorize(frame.pair + "/" + frame.day.astype(str))[0]; n = days.max() + 1
    s = np.stack([np.bincount(days, x[c].fillna(0), n) for c in x], 1); k = np.stack([np.bincount(days, x[c].notna(), n) for c in x], 1)
    i = rng.integers(n, size=(B, n)); q = np.nanquantile(s[i].sum(1) / k[i].sum(1), [.025, .975], 0)
    return pd.DataFrame(dict(mean=x.mean().values, lo=q[0], hi=q[1]), index=x.columns), n


det, dif, loc, chain = [], [], [], []
for g in ("road", "knn"):
    w = W[W.graph == g]; l = L[(L.graph == g) & (L.role == "test")].copy()
    th = w[(w.role == "cal") & (w.window > 0)].groupby("pair")[METH].quantile(.95)
    t = w[w.role == "test"].merge(l[KEY + ["day"]], on=KEY); t["case_visible"] = t.groupby(KEY).visible.transform("first")
    for sub in ("all", "visible"):
        x = t if sub == "all" else t[t.case_visible]; case, ctl = x[x.window == 0], x[x.window > 0]
        rank = case[["pair", "day"]].copy()                       # share of controls below each case: its mean is the AUC
        for m in METH:
            y = np.sort(ctl[m].values); rank[m] = (np.searchsorted(y, case[m].values, "left") + np.searchsorted(y, case[m].values, "right")) / 2 / len(y)
        hit = case[["pair", "day"]].copy(); fa = ctl[["pair", "day"]].copy()
        for m in METH:
            hit[m] = (case[m].values > th[m].loc[case.pair].values); fa[m] = (ctl[m].values > th[m].loc[ctl.pair].values)
        (A, days), (S, _), (F, _) = day_bootstrap(rank), day_bootstrap(hit), day_bootstrap(fa)
        for m in METH:
            det.append(dict(graph=g, subset=sub, method=m, cases=len(case), controls=len(ctl), days=days, AUC=A["mean"][m], AUC_lo=A.lo[m], AUC_hi=A.hi[m],
                            TPR=S["mean"][m], TPR_lo=S.lo[m], TPR_hi=S.hi[m], FPR=F["mean"][m], FPR_lo=F.lo[m], FPR_hi=F.hi[m]))
        d = rank[["pair", "day"]].copy()
        for i, a in enumerate(DETECTORS):
            for b in DETECTORS[i + 1:]:
                d[f"{a} - {b}"] = rank[a] - rank[b]
        D, _ = day_bootstrap(d)
        dif += [dict(graph=g, subset=sub, measure="AUC", difference=k, n=len(d), **r) for k, r in D.iterrows()]

        c = l if sub == "all" else l[l.visible]; f = c[c.k > 0]; names = ["MSF", "CAD", "DeltaCon", "EdgeDiff", "random"]
        z, _ = day_bootstrap(f[["pair", "day"] + [f"{q}_{n}" for q in ("hit", "prec") for n in names]])
        for n in names:
            loc.append(dict(graph=g, subset=sub, method=n, cases=len(c), non_empty_certificate=len(f), median_k=f.k.median(),
                            **{f"{q}{s}": z[r][f"{q}_{n}"] for q in ("hit", "prec") for s, r in (("", "mean"), ("_lo", "lo"), ("_hi", "hi"))}))
        d = f[["pair", "day"]].copy()
        for q in ("hit", "prec"):
            for n in names[1:]:
                d[f"{q}: MSF - {n}"] = f[f"{q}_MSF"] - f[f"{q}_{n}"]
        D, _ = day_bootstrap(d); dif += [dict(graph=g, subset=sub, measure="localization", difference=k, n=len(d), **r) for k, r in D.iterrows()]

        s2 = c[[f"l2_{i}" for i in range(7)]].values; over = s2 > th["lambda2 | EdgeCount"].loc[c.pair].values[:, None]
        alarm = over.any(1); first = over.argmax(1); at = lambda name: c[[f"{name}_{i}" for i in range(7)]].values[np.arange(len(c)), first]
        e = pd.DataFrame(dict(pair=c.pair.values, day=c.day.values, certificate_hit_any_time_empty_is_failure=c.hit_MSF.fillna(0).values, alarm=alarm, alarm_and_certificate=alarm & (at("cert_size") > 0),
                              alarm_and_certificate_hits=alarm & (at("cert_hit") > 0), alarm_and_top_edge_hits=alarm & (at("top_edge_hit") > 0), alarm_and_random_edge_hits=alarm * c.prec_random.values))
        z, _ = day_bootstrap(e)
        chain += [dict(graph=g, subset=sub, cases=len(c), step=k, share=r["mean"], lo=r.lo, hi=r.hi, count=e[k].sum()) for k, r in z.iterrows()]
        cyc = case.cycles == 0; chain.append(dict(graph=g, subset=sub, cases=len(case), step="no cycle in the local graph", share=cyc.mean(), count=cyc.sum()))
for name, t in (("detection", det), ("differences", dif), ("localization", loc), ("chain", chain)):
    t = pd.DataFrame(t); t.to_csv(O / f"{name}.csv", index=False)
    if "-v" in sys.argv or name != "differences":
        print(t[t.subset == "all"].round(3).to_string() if name == "detection" else t.round(3).to_string())
