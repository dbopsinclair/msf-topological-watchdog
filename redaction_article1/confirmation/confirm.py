#!/usr/bin/env python3
"""Confirmatory campaign: new seeds (offset 50,000,000), thresholds frozen from the first campaign.
usage: confirm.py <res dir> <thresholds_max.json> <out dir>"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import binomtest, wilcoxon
from two_stage import DET, TOPOS
from analyze_defs import D, WU, H, ci, holm
res, mxp, out = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True)
TH = {"far": json.load(open(res / "thresholds.json"))["far"], "max": json.load(open(mxp))}
key = ["scenario", "topology", "run"]; ref = "lambda2|EdgeCount"
rows = []; dh = []
for p in sorted(res.glob("bench_*.npz")):
    s, tp, r = p.stem[6:].rsplit("_", 2); z = np.load(p); S = z["S"]; ts = int(z["ts"])
    for mode, th in TH.items():
        for d, ch in D.items():
            ex = np.zeros(len(S), bool)
            for c in ch: ex |= S[:, DET.index(c)] > th[tp][c]
            ex[:WU] = False; hit = np.flatnonzero(ex); fa = int(hit[0]) if len(hit) else -1
            o = dict(mode=mode, detector=d, scenario=s, topology=tp, run=int(r), t_star=ts, first_alarm=fa)
            if s == "virtual_drift": o.update(far100=100 * ex[WU:].mean(), pfa=float(fa >= 0))
            else: o.update(early=float(0 <= fa < ts), det=float(ts <= fa <= ts + H))
            rows.append(o)
A = pd.DataFrame(rows); A.to_csv(out / "detection_runs.csv", index=False)
E = A[A.scenario != "virtual_drift"]; V = A[A.scenario == "virtual_drift"]
L = pd.concat([pd.read_pickle(p) for p in sorted(res.glob("loc_*.pkl"))]); L = L[(L.truth_size > 0) & (L["mode"] == "far")]
M = L[(L.localizer == "MSF") & (L.truth == "impact")].set_index(key + ["t"]).F1.sort_index(); valid = set(M.index.droplevel("t"))
t = []
for mode in TH:
    X = E[E["mode"] == mode]; P = X.pivot_table(index=key, columns="detector", values="det"); b0 = len(t)
    for d in D:
        g = X[X.detector == d]; v = V[(V["mode"] == mode) & (V.detector == d)]; m, l, h, n = ci(g.det)
        b, c = int(((P[ref] == 1) & (P[d] == 0)).sum()), int(((P[ref] == 0) & (P[d] == 1)).sum())
        gg = g[[k in valid for k in zip(g.scenario, g.topology, g.run)]]
        f = [M.loc[(q.scenario, q.topology, q.run, q.first_alarm)] if q.det else 0.0 for q in gg.itertuples()]; fd = [x for x, q in zip(f, gg.det) if q]
        t.append(dict(mode=mode, detector=d, n=n, TPR10=m, lo=l, hi=h, early=g.early.mean(), noevent_FAR100=v.far100.mean(), noevent_PFA=v.pfa.mean(), n_noevent=len(v),
                      only_combined=b, only_other=c, p=binomtest(b, b + c).pvalue if b + c else 1.0, impactF1_if_detected=np.mean(fd), impactF1_end_to_end=np.mean(f), n_impact=len(f)))
    q = [i for i in range(b0, len(t)) if t[i]["detector"] != ref]
    for i, ph in zip(q, holm([t[i]["p"] for i in q])): t[i]["p_holm"] = ph
T = pd.DataFrame(t); T.to_csv(out / "detection_summary.csv", index=False)
E.pivot_table(index=["mode", "scenario"], columns="detector", values="det").to_csv(out / "detection_by_scenario.csv")
E.pivot_table(index=["mode", "topology"], columns="detector", values="det").to_csv(out / "detection_by_topology.csv")
c = L[L.t == L.t_star]
def summ(g): m, l, h, n = ci(g.F1); return pd.Series(dict(n=n, P=g.P.mean(), R=g.R.mean(), F1=m, lo=l, hi=h, size=g["size"].median()))
C = c[c.scenario != "progressive_regional_latency"]
Lc = C.groupby(["truth", "localizer"])[["P", "R", "F1", "size"]].apply(summ); Lc.to_csv(out / "localization_onset.csv")
c.pivot_table(index=["truth", "scenario"], columns="localizer", values="F1").to_csv(out / "localization_onset_by_scenario.csv")
c.pivot_table(index=["truth", "topology"], columns="localizer", values="F1").to_csv(out / "localization_onset_by_topology.csv")
t = []
for tn in ("impact", "phys"):
    Q = C[C.truth == tn].pivot_table(index=key, columns="localizer", values="F1")
    for lo in ("CAD", "DeltaConAttr", "EdgeDiff"): q = (Q.MSF - Q[lo]).dropna(); t.append((tn, lo, len(q), q.mean(), int((q > 0).sum()), int((q < 0).sum()), wilcoxon(q).pvalue))
W = pd.DataFrame(t, columns="truth vs n mean_diff_msf_minus_other wins losses p".split()); W["p_holm"] = holm(W.p); W.to_csv(out / "localization_wilcoxon.csv", index=False)
print(A.drop_duplicates(key).groupby("scenario").size()); print(T.round(4).to_string()); print(Lc.round(3).to_string()); print(W.to_string())
