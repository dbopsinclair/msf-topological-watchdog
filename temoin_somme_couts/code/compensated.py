#!/usr/bin/env python3
"""Events whose cost changes cancel out, cost decreases and added edges. See ../PROTOCOLE.md, part B.
usage: compensated.py <out dir> [runs]
Needs robust.py (robustesse/code) and two_stage.py, experiments_watchdog_revised.py, cfg.json (test_lambda2_msf/code) in the same folder."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")      # before numpy is loaded
import sys
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd
from scipy.stats import binomtest, wilcoxon
import robust as R, two_stage as T

OFFSET = 90_000_000
EVENTS = [("compensated_random", .08, m) for m in (1.05, 1.1, 1.2, 1.4)] + [("compensated_region", .08, m) for m in (1.05, 1.1, 1.2, 1.4)] \
    + [("decrease_region", .08, 1 / m) for m in (1.2, 1.8)] + [("addition_random", f, 0.) for f in (.02, .08)]
SIG = ["MSFscore", "d_H", "d_W", "TotalCost", "SumAbs", "EdgeDiff", "CAD", "DeltaCon", "Lambda2", "EdgeCount"]      # DeltaCon with a fixed epsilon is excluded, see the note in PROTOCOLE.md
ID = "family drift run scenario extent multiplier".split()


def signals(p, c, cfg):
    """All detection statistics of the step p -> c, and the per-edge cost change (infinite for an added or removed edge)."""
    v, dE, _, _, _ = T.scores(p, c, cfg); v = dict(zip(T.DET, v))
    delta = np.abs(c.cost - p.cost); moved = p.alive != c.alive
    dc = np.where(moved, np.inf, delta); dc[~p.alive & ~c.alive] = 0
    ab = np.where(moved, np.where(p.alive, p.cost, c.cost), delta); ab[~p.alive & ~c.alive] = 0
    v["d_H"] = len(p.F ^ c.F) / (2 * max(len(p.F), len(c.F), 1)); v["d_W"] = min(1., abs(c.WF - p.WF) / (p.WF + cfg.eps))
    tp = p.cost[p.alive].sum(); v["TotalCost"] = abs(c.cost[c.alive].sum() - tp) / tp; v["SumAbs"] = ab.sum() / tp; v["EdgeDiff"] = dc.max()
    return np.array([v[k] for k in SIG]), dc


def seed(f, d, r, calibration): return OFFSET + 5_000_000 * calibration + 40_000 * R.FAM.index(f) + 10_000 * list(R.DRIFT).index(d) + r * 300


def calibrate(job):
    f, d, r, cfg = job; s = R.Stream(f, 500, d, cfg, seed(f, d, r, 1)); s.eps0 = 1e-3; p = s.snap(s.cost(), s.all1); out = []
    for _ in range(100):
        s.step(); c = s.snap(s.cost(), s.all1, v0=p.vec); out.append(signals(p, c, cfg)[0]); p = c
    return f, d, np.array(out)


def event(job):
    f, d, r, cfg, th = job; sd = seed(f, d, r, 0); s = R.Stream(f, 500, d, cfg, sd); s.eps0 = 1e-3; rows, loc = [], []
    c0 = s.cost(); xi0 = s.xi.copy(); s.step(); xi1 = s.xi.copy()
    for i, (scen, frac, m) in enumerate(EVENTS):
        rng = np.random.default_rng(sd + 1 + i)
        phys = s.event("regional_latency_shift" if scen.endswith("region") else "random_edge_failure", frac, sd + 101 + scen.endswith("region"))
        base = s.base.copy(); a0 = s.all1
        if scen.startswith("compensated"):
            k = rng.permutation(np.flatnonzero(phys)); up, dn = k[:len(k) // 2], k[len(k) // 2:]
            base[up] *= m; low = 1 - (m - 1) * s.base[up].sum() / s.base[dn].sum(); assert low > .1; base[dn] *= low
            assert np.isclose(base.sum(), s.base.sum())
        elif scen.startswith("decrease"): base[phys] *= m
        else: a0 = ~phys
        s.xi = xi0; A = s.snap(c0, a0); s.xi = xi1; B = s.snap(s.cost(base), s.all1, v0=A.vec); N = s.snap(s.cost(), a0, False)
        v, dc = signals(A, B, cfg); inA, inB, inN = s.inF(A), s.inF(B), s.inF(N); C = inA ^ inB; id_ = (f, d, r, scen, frac, round(m, 4))
        if not scen.startswith("compensated"): assert not ((inB & ~inN) & ~phys).any()      # mirror of Proposition 1: entering edges are affected
        rows.append((*id_, int(phys.sum()), int(C.sum()), *(v > th[f, d])))
        o = np.lexsort((np.random.default_rng(sd + 7).random(s.m), -dc)); k = int(C.sum()); top = np.zeros(s.m, bool); top[o[:k]] = True
        for nm, x in (("MSF", C), ("MSF_leaving", inA & ~inB), ("MSF_entering", inB & ~inA), ("EdgeDiff_k", top)): loc.append((*id_, nm, *T.prf(x, phys), int(x.sum())))
    return rows, loc


def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum(1, np.maximum.accumulate(p[o] * (len(p) - np.arange(len(p))))); return q


def main():
    O = Path(sys.argv[1]); O.mkdir(parents=True, exist_ok=True); runs = int(sys.argv[2]) if len(sys.argv) > 2 else 30; cfg = T.load_cfg(Path(__file__).with_name("cfg.json"))
    with Pool(4) as p:
        X = p.map(calibrate, [(f, d, r, cfg) for f in R.FAM for d in R.DRIFT for r in range(min(20, runs))], chunksize=1)
        th = {(f, d): np.quantile(np.concatenate([x[2] for x in X if x[:2] == (f, d)]), 1 - R.FAR, axis=0, method="higher") for f in R.FAM for d in R.DRIFT}
        Y = p.map(event, [(f, d, r, cfg, th) for f in R.FAM for d in R.DRIFT for r in range(runs)], chunksize=1)
    pd.DataFrame([(*k, *t) for k, t in th.items()], columns=["family", "drift"] + SIG).to_csv(O / "thresholds.csv", index=False)
    D = pd.DataFrame([q for y in Y for q in y[0]], columns=ID + ["affected", "certificate"] + SIG); L = pd.DataFrame([q for y in Y for q in y[1]], columns=ID + "localizer precision recall F1 size".split())
    D.to_csv(O / "events.csv", index=False); L.to_csv(O / "localization_runs.csv", index=False); G = ["drift", "scenario", "extent", "multiplier"]
    D.groupby(G, sort=False)[SIG].mean().round(4).reset_index().to_csv(O / "detection.csv", index=False); L.groupby(G + ["localizer"], sort=False)[["precision", "recall", "F1", "size"]].mean().round(4).reset_index().to_csv(O / "localization.csv", index=False)
    t = []
    for g, x in D.groupby(G, sort=False):
        for a in ("MSFscore", "d_H", "d_W"): b, c = int((x[a] & ~x.SumAbs).sum()), int((x.SumAbs & ~x[a]).sum()); t.append((*g, a, x[a].mean() - x.SumAbs.mean(), b, c, binomtest(b, b + c).pvalue if b + c else 1.))
    t = pd.DataFrame(t, columns=G + "signal diff_vs_SumAbs only_signal only_SumAbs p".split()); t["p_holm"] = holm(t.p); t["favorable"] = (t.diff_vs_SumAbs >= .05) & (t.p_holm < .05); t.to_csv(O / "detection_tests.csv", index=False)
    u = []
    for g, x in L.groupby(G, sort=False):
        w = x.pivot(index=["family", "run"], columns="localizer", values="F1"); z = w.MSF - w.EdgeDiff_k; u.append((*g, w.MSF.mean(), w.EdgeDiff_k.mean(), z.mean(), wilcoxon(z).pvalue if z.any() else 1.))
    u = pd.DataFrame(u, columns=G + "MSF EdgeDiff_k diff p".split()); u["p_holm"] = holm(u.p); u["favorable"] = (u["diff"] >= .05) & (u.p_holm < .05); u.to_csv(O / "cause_tests.csv", index=False)
    print(pd.read_csv(O / "detection.csv").to_string()); print(t[t.favorable | (t.p_holm < .05)].round(4).to_string()); print(u.round(4).to_string())


if __name__ == "__main__": main()
