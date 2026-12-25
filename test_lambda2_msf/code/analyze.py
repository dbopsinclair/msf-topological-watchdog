#!/usr/bin/env python3
"""Tables for the two-stage experiment. usage: analyze.py <res dir> <submitted raw_results.csv> <out dir>"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import binomtest, wilcoxon
from two_stage import DET, SCEN, TOPOS
from analyze_defs import D, WU, H, ci, holm
res, rawp, out = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True)
thr = json.load(open(res / "thresholds.json"))
rows = []; allruns = {}
for p in sorted(res.glob("bench_*.npz")):
    s, tp, r = p.stem[6:].rsplit("_", 2); z = np.load(p); S = z["S"]; ts = int(z["ts"])
    allruns[s, tp, int(r)] = (ts, *z["truth"])
    for mode in thr:
        th = thr[mode][tp]
        for d, ch in D.items():
            ex = np.zeros(len(S), bool)
            for c in ch: ex |= S[:, DET.index(c)] > th[c]
            ex[:WU] = False; hit = np.flatnonzero(ex); fa = int(hit[0]) if len(hit) else -1
            o = dict(mode=mode, detector=d, scenario=s, topology=tp, run=int(r), t_star=ts, first_alarm=fa)
            if s == "virtual_drift": o.update(far100=100 * ex[WU:].mean(), pfa=float(fa >= 0))
            else: o.update(early=float(0 <= fa < ts), det=float(ts <= fa <= ts + H), delay=fa - ts if ts <= fa <= ts + H else np.nan,
                           hit_window=float(ex[ts:ts + H + 1].any()))
            rows.append(o)
A = pd.DataFrame(rows); A.to_csv(out / "detection_runs.csv", index=False)
key = ["scenario", "topology", "run"]

# --- agreement with the submitted campaign
raw = pd.read_csv(rawp); chk = []
for d, m in (("MSF score", "DeltaTopo_MSF"), ("lambda2", "SpectralLambda2"), ("EdgeCount", "EdgeCount")):
    x = raw[(raw.method == m) & (raw.scenario != "virtual_drift")].set_index(key); y = A[(A["mode"] == "far") & (A.detector == d) & (A.scenario != "virtual_drift")].set_index(key)
    x = x.loc[y.index]; f = x.first_alarm.fillna(-1)
    late = (f > x.t_star + H)          # streams are cut at t*+10 here: later alarms are misses in both
    chk.append((d, len(y), int((x.t_star == y.t_star).sum()), int(((f == y.first_alarm) | (late & (y.first_alarm == -1))).sum()), int((x["TPR@10"] == y.det).sum())))
    if d == "MSF score":
        tr = pd.Series({k: v[1:] for k, v in allruns.items() if k[0] != "virtual_drift"}); ok = sum((x.PhysicalTruthSize[k], x.ImpactTruthSize[k]) == tuple(map(float, tr[k])) for k in x.index); chk.append(("truth sizes", len(y), ok, ok, ok))
pd.DataFrame(chk, columns="item runs same_tstar same_first_alarm same_TPR".split()).to_csv(out / "check_vs_submitted.csv", index=False)

E = A[A.scenario != "virtual_drift"]
t = []
for (mo, d), g in E.groupby(["mode", "detector"], sort=False):
    v = A[(A["mode"] == mo) & (A.detector == d) & (A.scenario == "virtual_drift")]
    m, l, h, n = ci(g.det); t.append(dict(mode=mo, detector=d, n=n, TPR10=m, lo=l, hi=h, early_false_alarm=g.early.mean(), window_hit_ignoring_early=g.hit_window.mean(),
             delay0_share=(g.delay == 0).sum() / max(g.det.sum(), 1), noevent_FAR100=v.far100.mean(), noevent_PFA=v.pfa.mean(), n_noevent=len(v)))
pd.DataFrame(t).to_csv(out / "detection_summary.csv", index=False)
E.pivot_table(index=["mode", "scenario"], columns="detector", values="det").to_csv(out / "detection_by_scenario.csv")
E.pivot_table(index=["mode", "topology"], columns="detector", values="det").to_csv(out / "detection_by_topology.csv")
t = []
for mo in thr:
    P = E[E["mode"] == mo].pivot_table(index=key, columns="detector", values="det"); ref = P["lambda2|EdgeCount"]
    for d in D:
        if d == "lambda2|EdgeCount": continue
        b, c = int(((ref == 1) & (P[d] == 0)).sum()), int(((ref == 0) & (P[d] == 1)).sum())
        t.append(dict(mode=mo, vs=d, diff=ref.mean() - P[d].mean(), only_combined=b, only_other=c, p=binomtest(b, b + c).pvalue if b + c else 1.0))
T = pd.DataFrame(t); T["p_holm"] = T.groupby("mode").p.transform(holm); T.to_csv(out / "detection_mcnemar.csv", index=False)

# --- localisation
L = pd.concat([pd.read_pickle(p) for p in sorted(res.glob("loc_*.pkl"))]); L = L[L.truth_size > 0]
c = L[(L["mode"] == "far") & (L.t == L.t_star)]
def summ(g): m, l, h, n = ci(g.F1); return pd.Series(dict(n=n, P=g.P.mean(), R=g.R.mean(), F1=m, lo=l, hi=h, size=g["size"].median()))
c[c.scenario != "progressive_regional_latency"].groupby(["truth", "localizer"])[["P", "R", "F1", "size"]].apply(summ).to_csv(out / "localization_common_time.csv")
c.pivot_table(index=["truth", "scenario"], columns="localizer", values="F1").to_csv(out / "localization_common_time_by_scenario.csv")
SYS = [("MSF score", "MSF"), ("lambda2", "MSF"), ("lambda2|EdgeCount", "MSF"), ("lambda2|EdgeCount", "CAD"), ("lambda2|EdgeCount", "EdgeDiff"), ("CAD", "CAD"),
       ("DeltaCon", "DeltaConAttr"), ("DeltaCon (fixed eps)", "DeltaConAttrFixEps"), ("EdgeDiff (control)", "EdgeDiff"), ("EdgeDiff (control)", "MSF")]
t = []; full = {}
for mo in thr:
    for tn in ("phys", "impact"):
        X = L[(L["mode"] == mo) & (L.truth == tn)]; valid = X.drop_duplicates(key).set_index(key).index
        for d, lo in SYS:
            e = E[(E["mode"] == mo) & (E.detector == d)].set_index(key).loc[valid]
            q = X[X.localizer == lo].set_index(key + ["t"]).F1; dd = e[e.det == 1]
            f = pd.Series(0.0, index=valid); f[dd.index] = q.loc[[(*k, a) for k, a in zip(dd.index, dd.first_alarm)]].values
            full[mo, tn, d, lo] = f; m, l, h, n = ci(f); cm = f[dd.index].mean()
            t.append(dict(mode=mo, truth=tn, detector=d, localizer=lo, n=n, n_detected=len(dd), F1_if_detected=cm, end_to_end=m, lo=l, hi=h))
pd.DataFrame(t).to_csv(out / "system_end_to_end.csv", index=False)
pd.concat([v.groupby("scenario").mean().rename("|".join(k)) for k, v in full.items() if k[0] == "far"], axis=1).T.to_csv(out / "system_by_scenario.csv")
t = []
for (mo, tn, d, lo), f in full.items():
    if (d, lo) == ("lambda2|EdgeCount", "MSF"): continue
    r = full[mo, tn, "lambda2|EdgeCount", "MSF"]; dif = r - f
    t.append(dict(mode=mo, truth=tn, vs=f"{d} + {lo}", mean_diff=dif.mean(), wins=int((dif > 0).sum()), losses=int((dif < 0).sum()), p=wilcoxon(dif).pvalue if (dif != 0).any() else 1.0))
T = pd.DataFrame(t); T["p_holm"] = T.groupby(["mode", "truth"]).p.transform(holm); T.to_csv(out / "system_wilcoxon.csv", index=False)
