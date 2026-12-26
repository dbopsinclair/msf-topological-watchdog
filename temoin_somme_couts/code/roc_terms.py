#!/usr/bin/env python3
"""Detection at equal false-alarm rate for the terms of the MSF score and the two controls without a graph, with the
detectors of robustesse/code/roc.py. usage: roc_terms.py <out dir> <confirm.npz> <first.npz> <bench dir of the confirmatory campaign>"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import binomtest
from two_stage import DET
O = Path(sys.argv[1]); rng = np.random.default_rng(1); N = ["d_H", "d_W", "MSFscore", "TotalCost", "SumAbs"]; FAR = (.01, .02, .05, .1, .2, .5, 1, 2, 5, 10)
def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum(1, np.maximum.accumulate(p[o] * (len(p) - np.arange(len(p))))); return q
rows, scen, tests = [], [], []
for camp, path in (("confirmatory", sys.argv[2]), ("first", sys.argv[3])):
    z = np.load(path); s, tp, ts, S = z["s"], z["tp"], z["ts"], z["S"]; ev = np.flatnonzero(ts > 0); names = list(N); run = np.concatenate([np.arange(30)] * (len(s) // 30))
    X = [np.concatenate([S[i, 60:(ts[i] if ts[i] > 0 else 601), :5]]) for i in range(len(s))]; M = np.array([np.nanmax(S[i, ts[i]:ts[i] + 11], 0) for i in ev]); ec = M[:, 5] > 0; M = M[:, :5]
    if camp == "confirmatory":                                             # the other detectors, stored by the campaign itself
        d = ["CAD", "DeltaConFixEps", "EdgeDiff", "DeltaCon", "Lambda2"]; j = [DET.index(x) for x in d]; names += d; B = [np.load(f"{sys.argv[4]}/bench_{a}_{b}_{r}.npz") for a, b, r in zip(s, tp, run)]
        assert all((int(b["ts"]) if int(b["ts"]) > 0 else -1) == t for b, t in zip(B, ts))
        X = [np.c_[x, b["S"][60:60 + len(x)][:, j]] for x, b in zip(X, B)]; M = np.c_[M, [np.nanmax(B[i]["S"][ts[i]:ts[i] + 11][:, j], 0) for i in ev]]
        assert np.allclose(M[:, 2], [np.nanmax(B[i]["S"][ts[i]:ts[i] + 11, 0]) for i in ev], atol=1e-9)      # same score as the campaign
    free = {t: np.concatenate([X[i] for i in np.flatnonzero(tp == t)]) for t in np.unique(tp)}; free = {t: f[~np.isnan(f).any(1)] for t, f in free.items()}
    for far in FAR:
        H = {}
        for k, n in enumerate(names):
            th = {t: np.quantile(f[:, k], 1 - far / 100, method="higher") for t, f in free.items()}; h = M[:, k] > np.array([th[t] for t in tp[ev]]); H[n] = h; H[n + "|EdgeCount"] = h | ec
        for n, h in H.items():
            b = h[rng.integers(0, len(h), (2000, len(h)))].mean(1); rows.append((camp, far, n, h.mean(), *np.quantile(b, (.025, .975)), len(h)))
            if far in (.02, .1, .5): scen += [(camp, far, n, k, h[s[ev] == k].mean()) for k in np.unique(s[ev])]
        if far == .1:
            P = [("d_W", "d_H"), ("d_W", "MSFscore"), ("d_W", "TotalCost"), ("d_W|EdgeCount", "TotalCost")]
            if camp == "confirmatory": P += [("TotalCost", "CAD"), ("SumAbs", "CAD"), ("d_W", "CAD"), ("d_W|EdgeCount", "CAD"), ("Lambda2", "MSFscore")]
            T = [(camp, a, b, H[a].mean() - H[b].mean(), int((H[a] & ~H[b]).sum()), int((H[b] & ~H[a]).sum())) for a, b in P]; p = [binomtest(t[4], t[4] + t[5]).pvalue if t[4] + t[5] else 1. for t in T]; tests += [(*t, x, y) for t, x, y in zip(T, p, holm(p))]
R = pd.DataFrame(rows, columns="campaign far method TPR lo hi n".split()); R.to_csv(O / "roc_terms.csv", index=False)
pd.DataFrame(scen, columns="campaign far method scenario TPR".split()).pivot_table(index=["campaign", "far", "method"], columns="scenario", values="TPR").round(4).to_csv(O / "roc_terms_by_scenario.csv")
pd.DataFrame(tests, columns="campaign a b diff only_a only_b p p_holm".split()).to_csv(O / "roc_terms_tests.csv", index=False)
print(R[R.far.isin((.02, .1, .5, 10))].pivot_table(index=["campaign", "method"], columns="far", values="TPR").round(3).to_string()); print(R[R.far == .1].round(3).to_string()); print(pd.DataFrame(tests).round(4).to_string())
