#!/usr/bin/env python3
"""Each term of the MSF score, and two controls without a graph, on the streams of the two campaigns (part A of ../PROTOCOLE.md).
Extends relecture_v3/termes_score.py with the sum of absolute changes. usage: score_terms.py <confirm|first> <sortie.npz>   (two_stage.py, experiments_watchdog_revised.py and cfg.json in the same folder)
Same random draws as the two campaigns. Columns: d_H, d_W, score 0.7/0.3, relative change of the total cost of ALL edges,
sum of the absolute cost changes over the total (a removed edge counts for its cost), change of the edge count."""
import sys, numpy as np, scipy.sparse as sp
from multiprocessing import Pool
from scipy.sparse.csgraph import minimum_spanning_tree
import two_stage as T, experiments_watchdog_revised as W
cfg = T.load_cfg('cfg.json')
def run(j):
    s, tp, r, seed = j; rng = np.random.default_rng(seed); no = s == 'virtual_drift'; ts = None
    if not no: ts = int(rng.integers(max(cfg.warmup + 20, int(.3 * cfg.T)), min(cfg.T - cfg.horizon - 2, int(.7 * cfg.T)) + 1))
    n = cfg.n; G = W.generate_graph(n, tp, cfg.avg_degree, rng, cfg.eps); nz = W.initialize_noise_edges(G, rng, cfg.affected_noise_fraction); rng.normal(size=n)
    E = [W.edge_key(u, v) for u, v in G.edges()]; pos = {e: i for i, e in enumerate(E)}; U = np.array([e[0] for e in E]); V = np.array([e[1] for e in E])
    base = np.array([G[u][v]['base_cost'] for u, v in E]); isn = np.array([e in nz for e in E]); xi = np.zeros(len(E)); al = np.ones(len(E), bool)
    end = cfg.T if no else ts + cfg.horizon; out = np.full((cfg.T + 1, 6), np.nan); p = None
    for t in range(1, end + 1):
        k = isn & al; xi[k] = cfg.phi * xi[k] + rng.normal(0, cfg.sigma, k.sum())
        if t == ts:
            pl = W.sample_event_plan(G, s, cfg, rng); ph = np.zeros(len(E), bool); ph[[pos[e] for e in pl.affected_edges]] = True
        if ts is not None and t >= ts and (t == ts or s == 'progressive_regional_latency'):
            if s in ('random_edge_failure', 'spatial_obstacle', 'random_node_failure', 'relay_failure'): al &= ~ph
            else: base[ph] *= cfg.event_cost_multiplier ** (1 / cfg.progressive_duration if s == 'progressive_regional_latency' else 1)
        if t < cfg.warmup - 1: continue
        c = np.maximum(cfg.min_cost, base + xi); i = np.flatnonzero(al)
        M = minimum_spanning_tree(sp.csr_matrix((c[i], (U[i], V[i])), shape=(n, n))).tocoo()
        F = np.sort(np.minimum(M.row, M.col).astype(np.int64) * n + np.maximum(M.row, M.col)); w = M.data.sum(); tot = c[i].sum(); x = np.where(al, c, 0.)
        if p is not None:
            f0, w0, t0, m0, x0 = p; dh = (len(F) + len(f0) - 2 * len(np.intersect1d(F, f0, assume_unique=True))) / (2 * max(len(F), len(f0), 1)); dw = min(1, abs(w - w0) / (w0 + cfg.eps))
            out[t] = dh, dw, .7 * dh + .3 * dw, abs(tot - t0) / t0, np.abs(x - x0).sum() / t0, abs(len(i) - m0)
        p = F, w, tot, len(i), x
    return s, tp, r, -1 if ts is None else ts, out
if __name__ == '__main__':
    f = (lambda i, j, r: 50_000_000 + 100_000 * i + 10_000 * j + r) if sys.argv[1] == 'confirm' else (lambda i, j, r: 10_000 + 100_000 * i + 10_000 * j + r)
    J = [(s, tp, r, f(i, j, r)) for i, s in enumerate(T.SCEN) for j, tp in enumerate(T.TOPOS) for r in range(30)]
    with Pool(4) as q: X = q.map(run, J, chunksize=8)
    np.savez_compressed(sys.argv[2], s=[x[0] for x in X], tp=[x[1] for x in X], ts=[x[3] for x in X], S=np.array([x[4] for x in X]))
