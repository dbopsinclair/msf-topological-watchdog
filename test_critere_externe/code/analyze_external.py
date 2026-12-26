#!/usr/bin/env python3
"""usage: analyze_external.py <tables dir>. Analysis fixed in PROTOCOLE.md."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
O = Path(sys.argv[1]); d = pd.read_csv(O / "repair_runs.csv"); rng = np.random.default_rng(20261222)
def ci(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]; b = x[rng.integers(len(x), size=(5000, len(x)))].mean(1); return x.mean(), *np.quantile(b, [.025, .975]), len(x)
def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); a = np.maximum.accumulate(p[o] * np.arange(len(p), 0, -1)).clip(max=1); r = np.empty(len(p)); r[o] = a; return r
key = ["scenario", "topology", "run"]; t = []
for (k, m), g in d.groupby(["k", "method"]):
    a = ci(g.R_eff); b = ci(g.R_res); t.append((k, m, a[3], *a[:3], b[3], *b[:3], g.n_useful.mean(), g.n_ranked.median()))
S = pd.DataFrame(t, columns="k method n R_eff lo hi n_res R_res res_lo res_hi useful_repairs n_ranked_median".split()); S.to_csv(O / "repair_summary.csv", index=False)
t = []
for met in ("R_eff", "R_res"):
    for k in (5, 10, 20, 40):
        P = d[d.k == k].pivot_table(index=key, columns="method", values=met)
        for ref in ("MSF", "MSF_filtered"):
            for o in P.columns:
                if o == ref: continue
                q = (P[ref] - P[o]).dropna(); a = ci(q)
                t.append((met, k, ref, o, a[3], *a[:3], int((q > 1e-12).sum()), int((q < -1e-12).sum()), wilcoxon(q).pvalue if (q != 0).any() else 1.0))
C = pd.DataFrame(t, columns="criterion k a b n mean_diff lo hi wins losses p".split())
C["primary"] = (C.criterion == "R_eff") & (C.k == 20) & (C.a == "MSF") & C.b.isin(["CAD", "EdgeDiff", "Changed_cheapest"]); C.loc[C.primary, "p_holm"] = holm(C.p[C.primary]); C.to_csv(O / "repair_comparisons.csv", index=False)
q = d[d.k == 20]; q.pivot_table(index="scenario", columns="method", values="R_eff").to_csv(O / "repair_by_scenario_k20.csv"); q.pivot_table(index="topology", columns="method", values="R_eff").to_csv(O / "repair_by_topology_k20.csv")
G = C[C.primary].set_index("b"); ok = (G.p_holm < .05) & (G.mean_diff >= .05); v = "favorable" if ok.all() else ("partial" if ok[["CAD", "EdgeDiff"]].all() else "unfavorable")
(O / "verdict.txt").write_text(v + "\n"); print(S.round(3).to_string()); print(C[C.primary].to_string()); print("VERDICT", v)
print(C[(C.k == 20)].drop(columns=["primary", "p_holm"]).round(4).to_string())
for f in ("scenario", "topology"): print(pd.read_csv(O / f"repair_by_{f}_k20.csv").round(3).to_string())
e = d.drop_duplicates(key); print("efficiency loss", ((e.eff_restored - e.eff_event) / e.eff_restored).describe())
