#!/usr/bin/env python3
"""Thresholds on separate streams, CUSUM variants and detection delay (../PROTOCOLE.md, parts A to C).
usage: analyze_v5.py <cal.npz> <confirm.npz of score_terms.py> <bench dir of the confirmatory campaign> <out dir>"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import binomtest
from two_stage import DET, TOPOS
O = Path(sys.argv[4]); O.mkdir(parents=True, exist_ok=True); rng = np.random.default_rng(20261223); FARS = (.02, .1, .5); W0, H = 60, 10
Z, Q = np.load(sys.argv[1]), np.load(sys.argv[2])
ST = ["d_H", "d_W", "MSFscore", "TotalCost", "SumAbs"]; BE = ["CAD", "DeltaConFixEps", "EdgeDiff", "DeltaCon", "Lambda2"]; J = [DET.index(x) for x in BE]; N = ST + BE
cal = np.concatenate([Z["Q"][:, :, :5], Z["S"][:, :, J]], 2); ctp = Z["tp"]
s, tp, ts = Q["s"], Q["tp"], Q["ts"]; run = np.concatenate([np.arange(30)] * (len(s) // 30))
ev_ = np.full((len(s), 601, len(N)), np.nan); ev_[:, :, :5] = Q["S"][:, :601, :5]
ec = np.zeros(len(s), bool); EC = DET.index('EdgeCount')
for i in range(len(s)):
    b = np.load(f"{sys.argv[3]}/bench_{s[i]}_{tp[i]}_{run[i]}.npz"); assert (int(b["ts"]) if int(b["ts"]) > 0 else -1) == ts[i]; ev_[i, :, 5:] = b["S"][:601, J]; ec[i] = ts[i] > 0 and np.nanmax(b["S"][max(ts[i], 0):ts[i] + 11, EC]) > 0
E = np.flatnonzero(ts > 0)
print("missing values: calibration", int(np.isnan(cal[:, W0:]).sum()), "campaign before the event", int(sum(np.isnan(ev_[i, W0:(ts[i] if ts[i] > 0 else 601)]).sum() for i in range(len(s)))))
def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum(1, np.maximum.accumulate(p[o] * (len(p) - np.arange(len(p))))); return q
end = np.where(ts > 0, ts, 601)
# alarms of a statistic x (streams, steps) at thresholds g: plain exceedance, or CUSUM with a reset after each alarm
def first_and_count(x, e, g, k=None, mu=0., sd=1.):
    n = len(x); C = np.zeros((n, len(g))); cnt = np.zeros((n, len(g)), int); first = np.full((n, len(g)), 99)
    for t in range(W0, 601):
        v = x[:, t]; ok = ~np.isnan(v); act = ok & (t <= e + H)
        if not act.any(): continue
        if k is None: a = act[:, None] & (v[:, None] > g)
        else:
            C[act] = np.maximum(0, C[act] + ((v[act] - mu) / sd - k)[:, None]); a = act[:, None] & (C > g); C[a] = 0
        cnt += a & (t < e)[:, None]; d = t - e; w = (d >= 0) & (d <= H); new = a & w[:, None] & (first == 99); first[new] = np.broadcast_to(d[:, None], first.shape)[new]
    return cnt, first
VAR = [(n, None) for n in N] + [(n, k) for n in ("d_H", "d_W", "MSFscore") for k in (.5, .25, 1.)] + [(n, .5) for n in ("CAD", "SumAbs", "TotalCost")]
name = lambda n, k: n if k is None else f"CUSUM({n}, k={k:g})"
HIT, DEL, rows, scen = {}, {}, [], []; steps_c = 541
for n, k in VAR:
    j = N.index(n); res = {}
    for f in TOPOS:
        c, e = cal[ctp == f][:, :, j], np.flatnonzero(tp == f); mu, sd = np.nanmean(c[:, W0:]), np.nanstd(c[:, W0:]); pool = np.concatenate([ev_[i, W0:end[i], j] for i in e]); pool = pool[~np.isnan(pool)]
        if k is None: g = np.unique(np.quantile(np.r_[pool, c[:, W0:].ravel()], 1 - np.geomspace(.03, 1e-5, 500), method="higher")); g = np.unique(np.r_[g, *[np.quantile(y, 1 - np.array(FARS) / 100, method="higher") for y in (pool, c[:, W0:].ravel())]])
        else: g = np.geomspace(.3, 400, 500)
        a = first_and_count(c, np.full(len(c), 601), g, k, mu, sd)[0]; b, first = first_and_count(ev_[e][:, :, j], end[e], g, k, mu, sd); res[f] = (g, a, b, first, e, (end[e] - W0))
    for far in FARS:
        for mode in ("evaluation", "separate"):
            hit = np.zeros(len(s), bool); de = np.full(len(s), 99); al = st = 0
            for f in TOPOS:
                g, a, b, first, e, L = res[f]; rate = a.sum(0) / (len(a) * steps_c) if mode == "separate" else b.sum(0) / L.sum()
                x = int(np.argmax(rate <= far / 100 + 1e-12)); assert rate[x] <= far / 100 + 1e-12; de[e] = first[:, x]; al += b[:, x].sum(); st += L.sum()
            hit = de <= H; h = hit[E]; nm = name(n, k); HIT[nm, far, mode] = h; DEL[nm, far, mode] = de[E]
            if mode == "evaluation": q = np.quantile(h[rng.integers(0, len(h), (2000, len(h)))].mean(1), (.025, .975))
            else:                                                          # thresholds estimated again in each resample
                B = []
                for _ in range(1000):
                    m = []
                    for f in TOPOS:
                        g, a, b, first, e, L = res[f]; r = a[rng.integers(0, len(a), len(a))].sum(0) / (len(a) * steps_c); x = int(np.argmax(r <= far / 100 + 1e-12)); w = np.flatnonzero(ts[e] > 0); m.append((first[rng.choice(w, len(w)), x] <= H).mean())
                    B.append(np.mean(m))
                q = np.quantile(B, (.025, .975))
            rows.append((far, mode, nm, h.mean(), *q, al / st * 100, (h | ec[E]).mean())); scen += [(far, mode, nm, z, h[s[E] == z].mean()) for z in np.unique(s[E])]
R = pd.DataFrame(rows, columns="far_target thresholds method TPR lo hi far_realized TPR_with_edge_count".split()); R.to_csv(O / "detection_thresholds_cusum.csv", index=False)
pd.DataFrame(scen, columns="far thresholds method scenario TPR".split()).pivot_table(index=["thresholds", "far", "method"], columns="scenario", values="TPR").round(4).to_csv(O / "detection_by_scenario.csv")
T = []
for mode in ("evaluation", "separate"):
    P = [(name(a, .5), b) for a in ("d_H", "d_W", "MSFscore") for b in ("CAD", "SumAbs", a)] + [(name(a, .5), name(b, .5)) for a in ("d_H", "d_W") for b in ("CAD", "SumAbs")]; X = [(HIT[a, .1, mode], HIT[b, .1, mode]) for a, b in P]
    p = [binomtest(int((x & ~y).sum()), int((x ^ y).sum())).pvalue if (x ^ y).any() else 1. for x, y in X]; T += [(mode, a, b, x.mean() - y.mean(), int((x & ~y).sum()), int((y & ~x).sum()), u, v) for (a, b), (x, y), u, v in zip(P, X, p, holm(p))]
pd.DataFrame(T, columns="thresholds a b diff only_a only_b p p_holm".split()).to_csv(O / "cusum_tests.csv", index=False)
D = []
for (nm, far, mode), d in DEL.items():
    if far != .1: continue
    for z in ["all", "abrupt", *np.unique(s[E])]:
        w = np.ones(len(E), bool) if z == "all" else s[E] != "progressive_regional_latency" if z == "abrupt" else s[E] == z; x = d[w]; y = np.where(x <= H, x, H + 1); u = x[x <= H]; b = y[rng.integers(0, len(y), (2000, len(y)))].mean(1)
        D.append((mode, nm, z, len(x), (x <= H).mean(), (x == 0).mean(), u.mean() if len(u) else np.nan, np.median(u) if len(u) else np.nan, y.mean(), *np.quantile(b, (.025, .975))))
D = pd.DataFrame(D, columns="thresholds method scenario n detected detected_at_event_step mean_delay_detected median_delay_detected mean_delay_miss11 lo hi".split()); D.to_csv(O / "delay.csv", index=False)
pd.set_option("display.width", 220); print(R[R.far_target == .1].round(3).to_string()); print(R[R.far_target != .1].pivot_table(index="method", columns=["thresholds", "far_target"], values=["TPR", "far_realized"]).round(3).to_string()); print(pd.DataFrame(T, columns="thresholds a b diff only_a only_b p p_holm".split()).round(4).to_string())
print(D[(D.thresholds == "evaluation") & D.scenario.isin(["all", "abrupt", "progressive_regional_latency"])].round(2).to_string())
