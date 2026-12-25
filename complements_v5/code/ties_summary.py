#!/usr/bin/env python3
"""Summary of ties.py: means over the draws of each stream, 95% bootstrap intervals over streams, Wilcoxon tests.
usage: ties_summary.py <repair_ties.csv> <repair_runs.csv of the repair task> <out.csv>"""
import sys
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
d = pd.read_csv(sys.argv[1]); d = d[d.k == 20]; K = ["scenario", "topology", "run"]; rng = np.random.default_rng(1)
p = d.groupby([*K, "method"]).R_eff.mean().unstack(); r = []
b = pd.read_csv(sys.argv[2]); p["MSF"] = b[(b.k == 20) & (b.method == "MSF")].set_index(K).R_eff
def add(q, x):
    x = np.asarray(x); lo, hi = np.quantile(x[rng.integers(0, len(x), (2000, len(x)))].mean(1), (.025, .975)); r.append((q, len(x), x.mean(), lo, hi, wilcoxon(x).pvalue if np.any(x) else 1.))
for m in ("EdgeDiff", "Changed_random"): add(m, p[m])
for m in ("EdgeDiff", "Changed_random"): add(f"MSF minus {m}", p.MSF - p[m])
for s, g in p.groupby(level=0): add(f"EdgeDiff minus Changed_random, {s}", g.EdgeDiff - g.Changed_random)
pd.DataFrame(r, columns="quantity n mean lo hi wilcoxon_p".split()).to_csv(sys.argv[3], index=False)
e = d[d.method == "EdgeDiff"].groupby("draw").R_eff.mean(); print("per-edge control, mean of a single draw:", e.min().round(4), "to", e.max().round(4))
