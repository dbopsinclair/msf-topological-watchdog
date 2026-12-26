#!/usr/bin/env python3
"""Detection at equal false-alarm rate, confirmatory campaign. usage: roc.py <res dir> <out dir>
Thresholds are set per graph family so that the exceedance rate on event-free steps is the same for every method."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import binomtest
from two_stage import DET, TOPOS
from analyze_defs import WU, H, ci, holm
res, out = Path(sys.argv[1]), Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
ST = ["MSFscore", "Lambda2", "CAD", "DeltaCon", "DeltaConFixEps", "EdgeDiff"]; E = DET.index("EdgeCount")
F = {tp: [] for tp in TOPOS}; win = {}
for p in sorted(res.glob("bench_*.npz")):
    s, tp, r = p.stem[6:].rsplit("_", 2); z = np.load(p); S, ts = z["S"], int(z["ts"])
    free = S[WU:ts] if ts > 0 else S[WU:]; F[tp].append(free[~np.isnan(free).any(1)])
    if ts > 0: win[s, tp, int(r)] = np.nanmax(S[ts:ts + H + 1], axis=0)
F = {k: np.concatenate(v) for k, v in F.items()}; print({k: len(v) for k, v in F.items()}, "edge-count changes on event-free steps:", sum((v[:, E] > 0).sum() for v in F.values()))
key = list(win); fam = np.array([k[1] for k in key]); M = np.array([win[k] for k in key]); ec = M[:, E] > 0
def hits(st, far):
    j = DET.index(st); t = {tp: np.quantile(F[tp][:, j], 1 - far / 100, method="higher") for tp in TOPOS}
    return M[:, j] > np.array([t[f] for f in fam]), np.mean([(F[tp][:, j] > t[tp]).mean() * 100 for tp in TOPOS])
rows, tests, scen = [], [], []
for far in (.01, .02, .05, .1, .2, .5, 1, 2, 5, 10):
    HH = {}
    for st in ST:
        h, real = hits(st, far); HH[st] = h; HH[st + "|EdgeCount"] = h | ec
        for n, x in ((st, h), (st + "|EdgeCount", h | ec)): m, lo, hi, N = ci(x); rows.append((far, real, n, m, lo, hi, N))
    if far in (.02, .1, .5):
        ref = HH["Lambda2|EdgeCount"]; T = []
        for n, x in HH.items():
            if n != "Lambda2|EdgeCount": b, c = int((ref & ~x).sum()), int((x & ~ref).sum()); T.append([far, n, x.mean() - ref.mean(), b, c, binomtest(b, b + c).pvalue if b + c else 1.])
        ph = holm([t[-1] for t in T]); tests += [t + [q] for t, q in zip(T, ph)]
        for n, x in HH.items():
            for s in sorted({k[0] for k in key}): scen.append((far, n, s, x[[k[0] == s for k in key]].mean()))
m = ec.mean(); rows.append((0, 0, "EdgeCount", *ci(ec)))
R = pd.DataFrame(rows, columns="far_target far_realized method TPR lo hi n".split()); R.to_csv(out / "roc.csv", index=False)
Tt = pd.DataFrame(tests, columns="far method diff_vs_combined only_combined only_other p p_holm".split()); Tt.to_csv(out / "roc_mcnemar.csv", index=False)
pd.DataFrame(scen, columns="far method scenario TPR".split()).pivot_table(index=["far", "method"], columns="scenario", values="TPR").round(4).to_csv(out / "roc_by_scenario.csv")
print(R.pivot_table(index="method", columns="far_target", values="TPR").round(3).to_string()); print(Tt.round(4).to_string())
print(pd.read_csv(out / "roc_by_scenario.csv").query("far==.1").round(3).to_string())
