#!/usr/bin/env python3
"""Figures of the manuscript, drawn from the result tables. usage: make_figures.py <project-files dir> <out dir>"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
P, O = Path(sys.argv[1]), Path(sys.argv[2])
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#9c9c9c", "text.color": "#191919", "axes.labelcolor": "#191919", "xtick.color": "#666666", "ytick.color": "#191919", "pdf.fonttype": 42})
B, OR, AQ, G1, G2 = "#257de0", "#f47230", "#00b894", "#666666", "#9c9c9c"
def save(f, n): f.savefig(O / f"{n}.pdf", bbox_inches="tight"); f.savefig(O / f"{n}.png", dpi=200, bbox_inches="tight")
def clean(a, ax="y"): a.grid(axis=ax, color="#ececec", lw=.8); a.set_axisbelow(True); a.tick_params(length=0)
def ends(a, x, items, gap):
    "direct labels at the line ends, pushed apart"
    I = sorted(items); y = np.array([i[0] for i in I], float)
    for _ in range(400):
        for i in range(len(y) - 1):
            d = gap - (y[i + 1] - y[i])
            if d > 1e-6: y[i] -= d / 2; y[i + 1] += d / 2
    for v, (_, n) in zip(y, I): a.text(x, v, n, va="center", fontsize=8.5)
# --- ROC
d = pd.read_csv(P / "temoin_somme_couts/tables/roc_terms.csv").rename(columns={"far": "far_target"}); d = d[(d.campaign == "confirmatory") & (d.far_target <= 2)]
N = [("TotalCost", "Total cost (no graph)", "#191919", "-", "X"), ("CAD", "CAD", AQ, "-", "^"), ("DeltaConFixEps", "DeltaCon, fixed ε", G1, "--", "D"), ("EdgeDiff", "Per-edge control", OR, "-", "s"), ("DeltaCon", "DeltaCon", G2, ":", "v"), ("Lambda2|EdgeCount", "λ₂ or edge count", G1, "-", "P"), ("d_W", "Forest cost", B, "--", "D"), ("MSFscore", "MSF score", B, "-", "o"), ("d_H", "Turnover", B, ":", "v")]
f, a = plt.subplots(figsize=(6, 4)); L = []
for m, n, c, ls, mk in N:
    q = d[d.method == m].sort_values("far_target"); a.fill_between(q.far_target, q.lo, q.hi, color=c, alpha=.10, lw=0); a.plot(q.far_target, q.TPR, color=c, ls=ls, marker=mk, ms=5, lw=1.8, mec="white", mew=.6); L.append((q.TPR.iloc[-1], n))
ends(a, 2.25, L, .034); a.set_xscale("log"); a.xaxis.set_major_locator(FixedLocator([.01, .02, .05, .1, .2, .5, 1, 2])); a.xaxis.set_minor_locator(NullLocator()); a.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
a.set_xlim(.009, 2.15); a.set_ylim(.5, 1.03); a.set_xlabel("Target false alarms per 100 event-free steps (log scale)"); a.set_ylabel("Detection rate (TPR@10)"); clean(a); save(f, "roc")
# --- repair by budget
s = pd.read_csv(P / "test_critere_externe/tables/repair_summary.csv").set_index(["method", "k"]); f, a = plt.subplots(figsize=(6, 3.3)); K = [5, 10, 20, 40]; T = []
for k, n, c, ls, m in [("Changed_betweenness", "Changed, by betweenness", G1, "--", "D"), ("Changed_cheapest", "Changed, cheapest first", OR, "-", "s"), ("MSF", "MSF certificate", B, "-", "o"), ("CAD", "CAD", AQ, "-", "^"), ("Changed_random", "Changed, random order", G2, ":", "v")]:
    q = s.loc[k].loc[K]; a.fill_between(K, q.lo, q.hi, color=c, alpha=.13, lw=0); a.plot(K, q.R_eff, color=c, ls=ls, marker=m, ms=5.5, lw=2, mec="white", mew=.7); T.append((q.R_eff[40] - (.02 if k == "CAD" else 0), n))
ends(a, 41.2, T, .045); a.set_xlim(3, 41); a.set_ylim(0, .75); a.set_xticks(K); a.set_xlabel("Number of repaired edges k"); a.set_ylabel("Share of efficiency recovered"); clean(a); save(f, "repair")
# --- event strength: cause F1 at equal size, cost events
C = pd.read_csv(P / "robustesse/tables/cause_comparisons.csv"); C = C[(C.block == "strength") & (C.multiplier > 0)]; R = pd.read_csv(P / "temoin_somme_couts/tables/cause_driftfree.csv"); R = R[(R.block == "strength") & (R.multiplier > 0)]
f, A = plt.subplots(1, 3, figsize=(7.4, 2.8), sharey=True); X = [1.05, 1.1, 1.2, 1.4, 1.8]; x = np.arange(5)
for a, (dr, t) in zip(A, (("low", "Low drift"), ("mid", "Medium drift"), ("high", "High drift"))):
    g = lambda b, c: C[(C.drift == dr) & (C.a == "MSF") & (C.b == b)].groupby("multiplier")[c].mean().loc[X].values
    a.plot(x, g("EdgeDiff_k", "mean_b"), color=OR, marker="s", ms=5, lw=2, mec="white", mew=.6, label="Per-edge control, same size"); a.plot(x, g("CAD_k", "mean_b"), color=AQ, marker="^", ms=5.5, lw=2, mec="white", mew=.6, label="CAD, same size")
    a.plot(x, g("CAD_k", "mean_a"), color=B, marker="o", ms=5, lw=2, mec="white", mew=.6, label="MSF certificate"); a.plot(x, R[R.drift == dr].groupby("multiplier").F0.mean().loc[X].values, color=G1, ls="--", lw=1.4, label="Without drift")
    a.set_title(t, fontsize=9.5, loc="left"); a.set_xticks(x, [f"{v:g}" for v in X]); a.set_ylim(0, 1); clean(a)
A[1].set_xlabel("Factor applied to the cost of the affected edges"); A[0].set_ylabel("F1 against the cause"); f.legend(*A[0].get_legend_handles_labels(), frameon=False, ncol=4, loc="lower center", bbox_to_anchor=(.5, .97), fontsize=8.5); f.tight_layout(); save(f, "strength")
# --- repair in every condition
D = pd.read_csv(P / "robustesse/tables/repair_comparisons.csv"); D = D[D.a == "MSF"]
f, A = plt.subplots(1, 2, figsize=(7.2, 3.3), sharey=True); blk = [("strength", "Event strength and drift, n = 500"), ("size", "Graph size"), ("grid", "Power-grid topologies")]; D["grp"] = D.block.map(lambda b: "strength" if b == "strength" else "size" if b[0] == "n" else "grid"); rng = np.random.default_rng(0)
for a, (b, t) in zip(A, (("CAD", "Certificate minus CAD"), ("Changed_cheapest", "Certificate minus cheapest first"))):
    a.axvline(0, color=G1, lw=1); a.axvline(.05, color=G1, lw=1, ls="--")
    for i, (g, n) in enumerate(blk): q = D[(D.b == b) & (D.grp == g)]; a.scatter(q["diff"], i + rng.uniform(-.24, .24, len(q)), s=20, color=[B, OR, AQ][i], alpha=.75, lw=.4, ec="white")
    a.set_title(t, fontsize=9.5, loc="left"); a.set_xlabel("Difference in recovered share"); clean(a, "x"); a.set_yticks(range(3), [n for _, n in blk]); a.set_ylim(2.6, -.6)
f.tight_layout(); save(f, "robust_repair")
