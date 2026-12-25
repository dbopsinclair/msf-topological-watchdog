#!/usr/bin/env python3
"""Exact F1 of the impact against the cause (drift-free value F0), and repair with the certificate sorted by cost, in the 108 conditions.
usage: driftfree.py <raw robustness outputs: unpacked robustesse/resultats_bruts.tar.gz> <out dir>"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
P, O = Path(sys.argv[1]), Path(sys.argv[2]); I = ["block", "drift", "scenario", "extent", "multiplier"]; K = ["block", "family", "drift", "run"] + I[2:]
def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum(1, np.maximum.accumulate(p[o] * (len(p) - np.arange(len(p))))); return q
rd = lambda k: pd.concat([pd.read_csv(f) for f in sorted(P.glob(f"{k}_*.csv"))])
E = rd("events"); L = rd("loc"); E = E.set_index(K)
E["F0"] = 2 * (E.leaving + E.entering_affected) / (E.leaving + E.entering + E.P); E["F_ref"] = 2 * E.P_in_F / (2 * E.P_in_F + E.P); E["certificate_F1"] = L[(L.truth == "phys") & (L.localizer == "MSF")].set_index(K).F1
E["share_leaving"] = E.leaving / E.P_in_F.where(E.P_in_F > 0); q = E.groupby(I, sort=False)[["F_ref", "F0", "certificate_F1", "share_leaving", "P", "P_in_F", "leaving", "entering"]].mean(); q.round(4).to_csv(O / "cause_driftfree.csv")
print("conditions", len(q), "| certificate above F_ref:", (q.certificate_F1 > q.F_ref).sum(), "| certificate - F0, low drift:", (q.certificate_F1 - q.F0).xs("low", level="drift").agg(["min", "max"]).round(3).tolist())
print("entering edges affected:", E.entering_affected.sum(), "of", E.entering.sum())
X = rd("repair").pivot_table(index=K, columns="method", values="recovered"); r = []
for g, x in X.groupby(I, sort=False):
    for b in ("CAD", "EdgeDiff", "Changed_cheapest"): z = (x.MSF_cheapest - x[b]).dropna(); r.append((*g, b, x.MSF_cheapest.mean(), x.MSF.mean(), x[b].mean(), z.mean(), wilcoxon(z).pvalue if (z.abs() > 1e-15).any() else 1.))
R = pd.DataFrame(r, columns=I + "b MSF_cheapest MSF mean_b diff p".split()); R["p_holm"] = R.groupby(["block", "b"]).p.transform(holm); R["favorable"] = (R["diff"] >= .05) & (R.p_holm < .05); R.to_csv(O / "repair_certificate_by_cost.csv", index=False)
for b, x in R.groupby("b"): print(b, "worse", ((x["diff"] < 0) & (x.p_holm < .05)).sum(), "better", ((x["diff"] > 0) & (x.p_holm < .05)).sum())
print("rule met:", R.groupby(I).favorable.all().sum())
