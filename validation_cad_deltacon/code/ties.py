#!/usr/bin/env python3
"""Equal costs: does scipy's forest (used in the campaigns) equal the canonical one, order (cost, u, v)?
usage: ties.py <out csv>. Same folder as robust.py, two_stage.py, experiments_watchdog_revised.py, cfg.json."""
import sys, numpy as np, pandas as pd, networkx as nx, scipy.sparse as sp
import robust as B, two_stage as T, experiments_watchdog_revised as W
cfg = T.load_cfg("cfg.json"); rows = []


def canonical(n, U, V, c, alive):
    p = list(range(n)); F = set()
    def f(x):
        while p[x] != x: p[x] = p[p[x]]; x = p[x]
        return x
    for i in np.lexsort((V, U, c)):
        if alive[i]:
            a, b = f(int(U[i])), f(int(V[i]))
            if a != b: p[a] = b; F.add((int(U[i]), int(V[i])))
    return F


def tied_choice(n, U, V, c, alive):                      # ties that matter: the reversed identifier order gives another forest
    return len(canonical(n, U, V, c, alive) ^ canonical(n, n - 1 - U, n - 1 - V, c, alive) if False else canonical(n, U, V, c, alive) - rev(n, U, V, c, alive))


def rev(n, U, V, c, alive):
    p = list(range(n)); F = set()
    def f(x):
        while p[x] != x: p[x] = p[p[x]]; x = p[x]
        return x
    for i in np.lexsort((-V, -U, c)):
        if alive[i]:
            a, b = f(int(U[i])), f(int(V[i]))
            if a != b: p[a] = b; F.add((int(U[i]), int(V[i])))
    return F


for fam, n in [(f, 500) for f in B.FAM] + [(g, 0) for g in B.GRID]:
    for dr in ("low", "mid"):
        for r in range(5):
            s = B.Stream(fam, n, dr, cfg, 990_000_000 + r); prev = None
            for t in range(20):
                s.step(); c = s.cost(); S = s.snap(c, s.all1, full=False); K = canonical(s.n, s.U, s.V, c, s.all1); eq = s.m - len(np.unique(c)); d = [np.nan] * 2
                if prev: d = [len(S.F ^ prev[0]) / 2, len(K ^ prev[1]) / 2]
                rows.append((fam, dr, r, t, s.m, eq, int((c <= cfg.min_cost).sum()), len(K - rev(s.n, s.U, s.V, c, s.all1)), len(S.F - K), *d, abs(S.WF - sum(c[i] for i, e in enumerate(zip(s.U.tolist(), s.V.tolist())) if e in K)))); prev = S.F, K
D = pd.DataFrame(rows, columns="graph drift run step edges repeated_costs costs_at_floor edges_depending_on_tie_rule scipy_vs_canonical turnover_scipy turnover_canonical cost_gap".split())
D.to_csv(sys.argv[1], index=False)
print(D.groupby(["graph", "drift"], sort=False)[list(D.columns[4:])].mean().round(4).to_string()); print("steps with different turnover:", ((D.turnover_scipy - D.turnover_canonical).abs() > 0).groupby(D.graph).mean().to_dict())
