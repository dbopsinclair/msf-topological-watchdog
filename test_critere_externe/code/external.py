#!/usr/bin/env python3
"""External utility criterion: share of the network performance recovered by repairing the k edges a method ranks first.
See PROTOCOLE.md. usage: external.py <thresholds.json> <out.csv> [--offset N] [--runs R] [--check]
Needs two_stage.py, experiments_watchdog_revised.py and cfg.json of test_lambda2_msf/code in the same folder."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys, json, argparse
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd, networkx as nx, scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra, connected_components
import two_stage as T, experiments_watchdog_revised as W
SC = ["random_edge_failure", "spatial_obstacle", "community_bridge_degradation", "regional_latency_shift"]; KS = [5, 10, 20, 40]

def perf(n, U, V, cost, alive):
    i = np.flatnonzero(alive); g = sp.csr_matrix((cost[i], (U[i], V[i])), shape=(n, n))
    D = dijkstra(g, directed=False); np.fill_diagonal(D, np.inf); eff = (1 / D).sum() / (n * (n - 1))
    a = 1 / cost[i]; L = np.zeros((n, n)); L[U[i], V[i]] = L[V[i], U[i]] = -a; L[np.diag_indices(n)] = -L.sum(1)
    if connected_components(g, directed=False)[0] > 1: return eff, np.nan
    P = T.spd_inv(np.asfortranarray(L + 1 / n)) - 1 / n
    return eff, 2 * np.trace(P) / (n - 1)          # mean effective resistance over pairs

def run(job):
    scen, topo, seed, cfg, th, r, check = job
    rng = np.random.default_rng(seed); low = max(cfg.warmup + 20, int(.30 * cfg.T)); high = min(cfg.T - cfg.horizon - 2, int(.70 * cfg.T)); ts = int(rng.integers(low, high + 1)); n = cfg.n
    G = W.generate_graph(n, topo, cfg.avg_degree, rng, cfg.eps); noise = W.initialize_noise_edges(G, rng, cfg.affected_noise_fraction); rng.normal(size=n)
    E = [W.edge_key(u, v) for u, v in G.edges()]; pos = {e: i for i, e in enumerate(E)}; m = len(E)
    U = np.array([min(e) for e in E]); V = np.array([max(e) for e in E]); base = np.array([G[u][v]["base_cost"] for u, v in E]); isn = np.array([e in noise for e in E])
    xi = np.zeros(m); k = isn; all1 = np.ones(m, bool)
    d0 = np.bincount(np.r_[U, V], np.r_[1 / base, 1 / base], n); eps0 = 1 / (1 + d0.max())
    for t in range(1, ts + 1):
        if t == ts: cp = np.maximum(cfg.min_cost, base + xi)
        xi[k] = cfg.phi * xi[k] + rng.normal(0, cfg.sigma, k.sum())
    plan = W.sample_event_plan(G, scen, cfg, rng); phys = np.zeros(m, bool); phys[[pos[e] for e in plan.affected_edges]] = True
    before = np.maximum(cfg.min_cost, base + xi); alive = all1.copy(); b2 = base.copy()
    if scen in ("random_edge_failure", "spatial_obstacle"): alive &= ~phys
    else: b2[phys] *= cfg.event_cost_multiplier
    after = np.maximum(cfg.min_cost, b2 + xi)
    A = T.Snap(n, U, V, cp, all1.copy(), np.arange(n), eps0, cfg, True); B = T.Snap(n, U, V, after, alive, np.arange(n), eps0, cfg, True, A.vec)
    _, dE, dc, w, _ = T.scores(A, B, cfg); ds = w[U] + w[V]; ch = dc > th["EdgeDiff"]
    key = list(zip(U.tolist(), V.tolist())); inA = np.array([e in A.F for e in key]); inB = np.array([e in B.F for e in key]); Sm = inA & ~inB
    F = nx.Graph(); F.add_nodes_from(range(n)); F.add_weighted_edges_from((U[i], V[i], after[i]) for i in np.flatnonzero(inB)); rep = np.zeros(m)
    for i in np.flatnonzero(Sm):
        try: p = nx.shortest_path(F, U[i], V[i]); rep[i] = max(F[a][b]["weight"] for a, b in zip(p, p[1:])) - cp[i]
        except nx.NetworkXNoPath: rep[i] = np.inf
    H = nx.Graph(); H.add_weighted_edges_from(zip(U.tolist(), V.tolist(), cp.tolist())); bc = nx.edge_betweenness_centrality(H, weight="weight"); bc = np.array([bc.get((u, v), bc.get((v, u))) for u, v in key])
    tie = np.random.default_rng(seed + 7).random(m)
    def rank(cand, s): i = np.flatnonzero(cand); return i[np.lexsort((tie[i], -s[i]))]
    M = {"MSF": rank(Sm, rep), "CAD": rank(dE > 0, dE), "DeltaConAttr": rank(ch, ds), "EdgeDiff": rank(dc > 0, dc), "Changed_cheapest": rank(ch, -cp),
         "Changed_betweenness": rank(ch, bc), "MSF_filtered": rank(Sm & ch, rep), "Changed_random": rank(ch, np.zeros(m))}
    P0 = perf(n, U, V, after, alive); P1 = perf(n, U, V, before, all1); rows = []
    for name, o in M.items():
        for kk in KS:
            fix = np.zeros(m, bool); fix[o[:kk]] = True; fix &= phys
            q = perf(n, U, V, np.where(fix, before, after), alive | fix)
            rows.append((scen, topo, r, seed, name, kk, len(o), int(fix.sum()), P0[0], P1[0], (q[0] - P0[0]) / (P1[0] - P0[0]), (q[1] - P0[1]) / (P1[1] - P0[1])))
    if check:
        q = perf(n, U, V, np.where(phys, before, after), alive | phys); assert np.allclose(q, P1); assert (P1[0] > P0[0])
        f = lambda c, al: {e for e in T.Snap(n, U, V, c, al, None, eps0, cfg, False).F}
        assert f(before, all1) ^ f(after, alive) ^ (A.F ^ f(before, all1)) == A.F ^ B.F      # C = B xor I
    return rows

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("thr"); ap.add_argument("out"); ap.add_argument("--offset", type=int, default=60_000_000); ap.add_argument("--runs", type=int, default=30); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    cfg = T.load_cfg(Path(__file__).with_name("cfg.json")); th = json.load(open(a.thr))["far"]
    J = [(s, tp, a.offset + 100_000 * i + 10_000 * j + r, cfg, th[tp], r, a.check) for r in range(a.runs) for i, s in enumerate(SC) for j, tp in enumerate(T.TOPOS)]
    out = []
    with Pool(4) as p:
        for i, x in enumerate(p.imap_unordered(run, J)): out += x; print(i + 1, len(J), flush=True) if i % 40 == 0 else None
    pd.DataFrame(out, columns="scenario topology run seed method k n_ranked n_useful eff_event eff_restored R_eff R_res".split()).sort_values(["scenario", "topology", "run", "method", "k"]).to_csv(a.out, index=False)
