#!/usr/bin/env python3
"""Variants of CAD and DeltaCon on the 960 confirmatory streams (same seeds as redaction_article1/confirmation).
usage: variants.py cal|bench <out dir>
CAD       as in the article: volume of the whole graph x pseudo-inverse resistance, finite between two components
CADwalk   exact random-walk commute time: volume of the component, infinite between two components
CADres    effective resistance without the volume (the change score of the CADDeLaG code)
DCbound   DeltaCon with the FaBP coefficients of the convergence bound, which reproduce the published tables
Needs two_stage.py, experiments_watchdog_revised.py and cfg.json of test_lambda2_msf/code in the same folder."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys, time
from pathlib import Path
from multiprocessing import Pool
import numpy as np, scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
import two_stage as T, experiments_watchdog_revised as W
COL = ["CAD", "CADwalk", "CADres", "DCbound", "DCbound_node"]


def fabp_bound(A):
    """Square root of [I + aD - cA]^-1, a = 4h^2/(1-4h^2), c = 2h/(1-4h^2), h from the convergence bound of FaBP."""
    d = A.sum(1); c1 = 2 + d.sum(); c2 = (d ** 2).sum() - 1; h = np.sqrt((-c1 + np.sqrt(c1 ** 2 + 4 * c2)) / (8 * c2))
    M = -2 * h / (1 - 4 * h * h) * A; M[np.diag_indices(len(A))] += 1 + 4 * h * h / (1 - 4 * h * h) * d
    return np.sqrt(np.maximum(T.spd_inv(np.asfortranarray(M)), 0))


class Snap:
    def __init__(s, n, U, V, cost, alive, eps):
        i = np.flatnonzero(alive); u, v = U[i], V[i]; s.cost, s.alive = cost, alive; s.a = np.where(alive, 1 / (cost + eps), 0.)
        A = np.zeros((n, n)); A[u, v] = A[v, u] = s.a[i]; d = A.sum(1)
        s.nc, lab = connected_components(sp.csr_matrix((np.ones(len(i)), (u, v)), shape=(n, n)), directed=False)
        J = (lab[:, None] == lab[None]) / np.bincount(lab)[lab][:, None]; P = T.spd_inv(np.asfortranarray(np.diag(d) - A + J)) - J; p = np.diag(P)
        s.r = p[U] + p[V] - 2 * P[U, V]; s.c = d.sum() * s.r
        s.cw = np.where(lab[U] == lab[V], np.bincount(lab, d)[lab[U]] * s.r, np.inf); s.R = fabp_bound(A)


def scores(p, c):
    da = np.abs(c.a - p.a); w = np.sqrt(((c.R - p.R) ** 2).sum(1)); e = [da * np.abs(c.c - p.c), np.zeros(len(da)), da * np.abs(c.r - p.r)]
    k = da > 0; e[1][k] = da[k] * np.where(np.isinf(p.cw[k]) & np.isinf(c.cw[k]), 0, np.abs(np.where(np.isinf(c.cw[k]), 1e300, c.cw[k]) - np.where(np.isinf(p.cw[k]), 1e300, p.cw[k])))
    e[1][e[1] > 1e200] = 1e12                                             # an edge that separates its ends: score above all others
    return [x.sum() for x in e] + [np.sqrt((w ** 2).sum()), w.max()], e, w


def run(job):
    scen, topo, seed, cfg, r = job; rng = np.random.default_rng(seed); noev = scen == "virtual_drift"; ts = None
    if not noev:
        low = max(cfg.warmup + 20, int(.30 * cfg.T)); high = max(low + 1, min(cfg.T - cfg.horizon - 2, int(.70 * cfg.T))); ts = int(rng.integers(low, high + 1))
    n = cfg.n; G = W.generate_graph(n, topo, cfg.avg_degree, rng, cfg.eps); noise = W.initialize_noise_edges(G, rng, cfg.affected_noise_fraction); rng.normal(size=n)
    E = [W.edge_key(u, v) for u, v in G.edges()]; pos = {e: i for i, e in enumerate(E)}; m = len(E); U = np.array([min(e) for e in E]); V = np.array([max(e) for e in E])
    base = np.array([G[u][v]["base_cost"] for u, v in E]); isn = np.array([e in noise for e in E]); xi = np.zeros(m); alive = np.ones(m, bool); phys = np.zeros(m, bool)
    end = cfg.T if noev else ts + cfg.horizon; S = np.full((cfg.T + 1, len(COL)), np.nan); prev = None; keep = {}; nc = 1
    for t in range(1, end + 1):
        k = isn & alive; xi[k] = cfg.phi * xi[k] + rng.normal(0., cfg.sigma, k.sum())
        if t == ts:
            plan = W.sample_event_plan(G, scen, cfg, rng); phys = np.isin(np.arange(m), [pos[e] for e in plan.affected_edges])
        if ts is not None and t >= ts and (t == ts or scen == "progressive_regional_latency"):
            if scen in ("random_edge_failure", "spatial_obstacle", "random_node_failure", "relay_failure"): alive &= ~phys
            else: base[phys] *= cfg.event_cost_multiplier ** (1 / cfg.progressive_duration if scen == "progressive_regional_latency" else 1)
        if t < cfg.warmup - 1: continue
        cur = Snap(n, U, V, np.maximum(cfg.min_cost, base + xi), alive.copy(), cfg.eps)
        if prev is not None:
            S[t], e, w = scores(prev, cur)
            if t == ts:
                dc = np.abs(cur.cost - prev.cost); dc[prev.alive != cur.alive] = np.inf; dc[~prev.alive] = 0; nc = cur.nc
                keep = dict(e=np.array(e), dc=dc, ds=w[U] + w[V], w=np.maximum(w[U], w[V]), phys=phys, U=U, V=V, a0=prev.a, a1=cur.a, split=np.isinf(cur.cw) & prev.alive)
        prev = cur
    return scen, topo, r, dict(S=S, ts=-1 if noev else ts, seed=seed, nc=nc, **keep)


if __name__ == "__main__":
    st, O = sys.argv[1], Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True); cfg = T.load_cfg(Path(__file__).with_name("cfg.json"))
    if st == "cal": J = [("virtual_drift", tp, 900_000 + 10_000 * (i + 1) + r, cfg, r) for r in range(20) for i, tp in enumerate(T.TOPOS)]
    else: J = [(s, tp, 50_000_000 + 100_000 * si + 10_000 * ti + r, cfg, r) for r in range(30) for si, s in enumerate(T.SCEN) for ti, tp in enumerate(T.TOPOS)]
    J = [j for j in J if not (O / f"{st}_{j[0]}_{j[1]}_{j[4]}.npz").exists()]; t0 = time.time()
    with Pool(4) as p:
        for i, (s, tp, r, d) in enumerate(p.imap_unordered(run, J)):
            np.savez_compressed(O / f"tmp_{st}_{s}_{tp}_{r}.npz", **d); os.replace(O / f"tmp_{st}_{s}_{tp}_{r}.npz", O / f"{st}_{s}_{tp}_{r}.npz")
            if i % 40 == 0: print(i, len(J), round(time.time() - t0), flush=True)
