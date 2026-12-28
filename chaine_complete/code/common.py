"""Shared parts of chain.py and selectivity.py: detection statistics, global efficiency, exact edge betweenness, Holm adjustment."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")      # before numpy is loaded
import numpy as np, scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra
import two_stage as T

SIG = ["d_H", "d_W", "MSFscore", "TotalCost", "SumAbs", "Lambda2", "EdgeCount", "CAD", "DeltaCon", "DeltaConFixEps", "EdgeDiff"]


def signals(p, c, cfg):
    """All detection statistics of the transition p -> c (order of SIG), CAD edge scores, absolute cost changes
    (infinite for a removed edge) and node affinity changes. Same definitions as two_stage.py and score_terms.py."""
    v, dE, dc, w, _ = T.scores(p, c, cfg); v = dict(zip(T.DET, v))
    v["d_H"] = len(p.F ^ c.F) / (2 * max(len(p.F), len(c.F), 1)); v["d_W"] = min(1., abs(c.WF - p.WF) / (p.WF + cfg.eps))
    x, y = np.where(p.alive, p.cost, 0.), np.where(c.alive, c.cost, 0.); t = x.sum()
    v["TotalCost"] = abs(y.sum() - t) / t; v["SumAbs"] = np.abs(y - x).sum() / t
    return np.array([v[k] for k in SIG]), dE, dc, w


def graph(n, U, V, cost, alive):
    i = np.flatnonzero(alive); return sp.csr_matrix((cost[i], (U[i], V[i])), shape=(n, n))


def efficiency(n, U, V, cost, alive):
    """Global efficiency: mean over vertex pairs of 1 / shortest-path cost, 0 for a disconnected pair."""
    D = dijkstra(graph(n, U, V, cost, alive), directed=False); np.fill_diagonal(D, np.inf); return (1 / D).sum() / (n * (n - 1))


def betweenness(n, U, V, cost, alive):
    """Number of ordered vertex pairs whose shortest path uses each edge (shortest paths are unique for continuous costs)."""
    D, P = dijkstra(graph(n, U, V, cost, alive), directed=False, return_predecessors=True); r = np.arange(n); below = np.isfinite(D).astype(float)
    for x in np.argsort(-np.where(np.isfinite(D), D, -1.), axis=1, kind="stable").T:      # farthest vertex of each source first
        q = P[r, x]; ok = q >= 0; below[r[ok], q[ok]] += below[r[ok], x[ok]]
    s, x = np.nonzero(P >= 0); q = P[s, x]; B = np.bincount(np.minimum(q, x) * n + np.maximum(q, x), below[s, x], n * n)
    return np.where(alive, B[np.minimum(U, V) * n + np.maximum(U, V)], 0.)


def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum(1, np.maximum.accumulate(p[o] * (len(p) - np.arange(len(p))))); return q
