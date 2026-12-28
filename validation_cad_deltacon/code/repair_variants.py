#!/usr/bin/env python3
"""Repair task of test_critere_externe/code/external.py (same 480 streams, k = 20, global efficiency) with the variants of variants.py.
usage: repair_variants.py <thresholds.json> <out.csv>. Same folder as variants.py."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys, json
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra
import two_stage as T, variants as X, experiments_watchdog_revised as W
SC = ["random_edge_failure", "spatial_obstacle", "community_bridge_degradation", "regional_latency_shift"]; k20 = 20


def eff(n, U, V, cost, alive):
    i = np.flatnonzero(alive); D = dijkstra(sp.csr_matrix((cost[i], (U[i], V[i])), shape=(n, n)), directed=False); np.fill_diagonal(D, np.inf); return (1 / D).sum() / (n * (n - 1))


def run(job):
    scen, topo, seed, cfg, th, r = job; rng = np.random.default_rng(seed); low = max(cfg.warmup + 20, int(.30 * cfg.T)); high = min(cfg.T - cfg.horizon - 2, int(.70 * cfg.T)); ts = int(rng.integers(low, high + 1)); n = cfg.n
    G = W.generate_graph(n, topo, cfg.avg_degree, rng, cfg.eps); noise = W.initialize_noise_edges(G, rng, cfg.affected_noise_fraction); rng.normal(size=n)
    E = [W.edge_key(u, v) for u, v in G.edges()]; pos = {e: i for i, e in enumerate(E)}; m = len(E); U = np.array([min(e) for e in E]); V = np.array([max(e) for e in E])
    base = np.array([G[u][v]["base_cost"] for u, v in E]); k = np.array([e in noise for e in E]); xi = np.zeros(m); all1 = np.ones(m, bool)
    for t in range(1, ts + 1):
        if t == ts: cp = np.maximum(cfg.min_cost, base + xi)
        xi[k] = cfg.phi * xi[k] + rng.normal(0, cfg.sigma, k.sum())
    plan = W.sample_event_plan(G, scen, cfg, rng); phys = np.zeros(m, bool); phys[[pos[e] for e in plan.affected_edges]] = True
    before = np.maximum(cfg.min_cost, base + xi); alive = all1.copy(); b2 = base.copy()
    if scen in ("random_edge_failure", "spatial_obstacle"): alive &= ~phys
    else: b2[phys] *= cfg.event_cost_multiplier
    after = np.maximum(cfg.min_cost, b2 + xi); A = X.Snap(n, U, V, cp, all1, cfg.eps); B = X.Snap(n, U, V, after, alive, cfg.eps); _, e, w = X.scores(A, B)
    dc = np.abs(after - cp); dc[~alive] = np.inf; ch = dc > th["EdgeDiff"]; tie = np.random.default_rng(seed + 7).random(m)
    def rank(c, s): i = np.flatnonzero(c); return i[np.lexsort((tie[i], -s[i]))]
    P0, P1 = eff(n, U, V, after, alive), eff(n, U, V, before, all1); out = []
    for nm, o in {"CAD": rank(e[0] > 0, e[0]), "CADwalk": rank(e[1] > 0, e[1] + 0 * e[0]), "CADres": rank(e[2] > 0, e[2]), "DCbound": rank(ch, w[U] + w[V])}.items():
        fix = np.zeros(m, bool); fix[o[:k20]] = True; fix &= phys; out.append((scen, topo, r, seed, nm, k20, int(fix.sum()), B.nc, (eff(n, U, V, np.where(fix, before, after), alive | fix) - P0) / (P1 - P0)))
    return out


if __name__ == "__main__":
    cfg = T.load_cfg(Path(__file__).with_name("cfg.json")); th = json.load(open(sys.argv[1]))["far"]
    J = [(s, tp, 60_000_000 + 100_000 * i + 10_000 * j + r, cfg, th[tp], r) for r in range(30) for i, s in enumerate(SC) for j, tp in enumerate(T.TOPOS)]
    with Pool(4) as p: o = [q for x in p.imap(run, J, chunksize=4) for q in x]
    pd.DataFrame(o, columns="scenario topology run seed method k n_useful components R_eff".split()).to_csv(sys.argv[2], index=False)
