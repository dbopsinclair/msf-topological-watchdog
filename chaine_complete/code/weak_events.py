#!/usr/bin/env python3
"""Chain at the event step in the 108 conditions of robustesse/ (weak events, strong drift, other sizes, power grids): post hoc
reanalysis, not in the protocol. A missed event counts for 0. Alarm threshold: 0.5 exceedance per 100 steps, separate streams.
usage: weak_events.py <raw robustness outputs: unpacked raw/robustness.tar.gz> <out csv>"""
import common as Q
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import wilcoxon

P = Path(sys.argv[1]); C = ["block", "drift", "scenario", "extent", "multiplier"]; K = ["block", "family", "drift", "run", "scenario", "extent", "multiplier"]
read = lambda k: pd.concat([pd.read_csv(f) for f in sorted(P.glob(f"{k}_*.csv"))])
E = read("events").set_index(K); L = read("loc"); L = L[L.truth == "phys"].pivot(index=K, columns="localizer", values="F1"); R = read("repair").pivot(index=K, columns="method", values="recovered")
MSF, ALT = {"cause": "MSF", "repair": "MSF"}, {"CAD": {"cause": "CAD", "repair": "CAD"}, "EdgeDiff": {"cause": "EdgeDiff", "repair": "Changed_cheapest"}}
rows = []
for task, V in (("cause", L), ("repair", R)):
    V = V.loc[E.index]; a0 = V[MSF[task]]; a = a0 * E.hit_MSFscore
    for d, m in ALT.items():
        b0 = V[m[task]]; b = b0 * E["hit_" + d]
        for g, i in E.groupby(C, sort=False).groups.items():
            x = (a.loc[i] - b.loc[i]).dropna(); rows.append((task, *g, d + " > " + m[task], len(x), E.hit_MSFscore.loc[i].mean(), E["hit_" + d].loc[i].mean(), a0.loc[i].mean(), a.loc[i].mean(), b0.loc[i].mean(), b.loc[i].mean(), x.mean(), wilcoxon(x).pvalue if (x.abs() > 1e-15).any() else 1.))
T = pd.DataFrame(rows, columns=["task", *C] + "other n detected_MSF detected_other MSF_known_time MSF_chain other_known_time other_chain diff p".split()); T["p_holm"] = T.groupby(["task", "other"]).p.transform(Q.holm)
T.to_csv(sys.argv[2], index=False)
for g, x in T.groupby(["task", "other"]):
    s = x.p_holm < .05; print(g, "conditions", len(x), "| MSF chain better", int((s & (x["diff"] > 0)).sum()), "of which >= 0.05:", int((s & (x["diff"] >= .05)).sum()), "| worse", int((s & (x["diff"] < 0)).sum()), "| MSF loss >= 0.05 against known time", int((x.MSF_known_time - x.MSF_chain >= .05).sum()), "| other", int((x.other_known_time - x.other_chain >= .05).sum()))
w = T[["task", *C]].drop_duplicates(); ok = T.assign(ok=(T["diff"] >= .05) & (T.p_holm < .05)).groupby(["task", *C]).ok.all(); print("MSF chain above both alternatives by 0.05:", ok.groupby("task").sum().to_dict(), "of", ok.groupby("task").size().to_dict())
