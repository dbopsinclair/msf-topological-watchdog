#!/usr/bin/env python3
"""Two-stage detection (lambda2 OR edge count) + MSF localisation, against CAD,
DeltaCon-Attr and an edge-difference control, on the streams of the submitted campaign.

The random-number stream of experiments_watchdog_revised.simulate_one_run is
reproduced draw for draw (same seeds); only the redundancy-margin channel, which
none of the methods below use, is skipped.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys, json, math, time, argparse
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.linalg import lapack
from scipy.sparse.csgraph import minimum_spanning_tree, connected_components
from scipy.sparse.linalg import eigsh
sys.path.insert(0, str(Path(__file__).resolve().parent))
import experiments_watchdog_revised as W

TOPOS = ["er", "ba", "ws", "rgg"]
SCEN = list(W.PRIMARY_SCENARIOS)
DET = ["MSFscore", "Lambda2", "EdgeCount", "CAD", "DeltaCon", "DeltaConFixEps", "EdgeDiff", "DCnode", "DCnodeFixEps"]


def load_cfg(path):
    cfg = W.ExperimentConfig(**json.load(open(path)))
    cfg.validate(); return cfg


def spd_inv(M):
    c, info = lapack.dpotrf(M, lower=1, overwrite_a=1)
    if info: raise np.linalg.LinAlgError(info)
    x, info = lapack.dpotri(c, lower=1, overwrite_c=1)
    x = np.tril(x); return x + np.tril(x, -1).T


class Snap:
    """All quantities of one graph snapshot. Capacity a = 1/(cost+eps) is the adjacency."""
    def __init__(s, n, U, V, cost, alive, nodes, eps0, cfg, full, v0=None):
        s.cost, s.alive = cost, alive
        idx = np.flatnonzero(alive); u, v = U[idx], V[idx]
        T = minimum_spanning_tree(sp.csr_matrix((cost[idx], (u, v)), shape=(n, n))).tocoo()
        key = set(zip(np.minimum(T.row, T.col).tolist(), np.maximum(T.row, T.col).tolist()))
        s.F = key; s.WF = float(T.data.sum()); s.m = len(idx)
        if not full: return
        s.a = np.where(alive, 1.0 / (cost + cfg.eps), 0.0)
        A = np.zeros((n, n)); A[u, v] = s.a[idx]; A[v, u] = s.a[idx]
        d = A.sum(1); s.vol = d.sum()
        nc, lab = connected_components(sp.csr_matrix((np.ones(s.m), (u, v)), shape=(n, n)), directed=False)
        # Moore-Penrose pseudo-inverse of L, exact also when the graph is disconnected
        cnt = np.bincount(lab); J = (lab[:, None] == lab[None, :]) / cnt[lab][:, None]
        L = np.diag(d) - A
        P = spd_inv(np.asfortranarray(L + J)) - J
        dp = np.diag(P); s.c = s.vol * (dp[U] + dp[V] - 2 * P[U, V])
        comp_live = len(np.unique(lab[nodes]))
        if comp_live > 1: s.l2, s.vec = 0.0, v0
        else:
            w, x = eigsh(P, k=1, which="LA", v0=v0, tol=1e-11)
            s.l2, s.vec = 1.0 / w[0], x[:, 0]
        def fabp(e):
            M = -e * A; M[np.diag_indices(n)] += 1 + e * e * d
            return np.sqrt(np.maximum(spd_inv(np.asfortranarray(M)), 0))
        s.R = fabp(1 / (1 + d.max())); s.Rf = fabp(eps0)


def scores(p, c, cfg):
    rel = lambda x, y: min(1.0, abs(x - y) / (abs(y) + cfg.eps))
    dh = len(p.F ^ c.F) / (2.0 * max(len(p.F), len(c.F), 1))
    dE = np.abs(c.a - p.a) * np.abs(c.c - p.c)
    dc = np.abs(c.cost - p.cost); dc[p.alive != c.alive] = np.inf; dc[~p.alive] = 0
    w = np.sqrt(((c.R - p.R) ** 2).sum(1)); wf = np.sqrt(((c.Rf - p.Rf) ** 2).sum(1))
    v = [cfg.alpha_H_msf * dh + cfg.alpha_W_msf * rel(c.WF, p.WF), rel(c.l2, p.l2), rel(c.m, p.m),
         dE.sum(), np.sqrt((w ** 2).sum()), np.sqrt((wf ** 2).sum()), dc.max(), w.max(), wf.max()]
    return v, dE, dc, w, wf


def prf(pred, truth):
    if not truth.any(): return (np.nan,) * 3
    tp = (pred & truth).sum(); P = tp / max(pred.sum(), 1); R = tp / truth.sum()
    return P, R, (2 * P * R / (P + R) if tp else 0.0)


def topk(s, k):
    o = np.argsort(-s, kind="stable")[:k]; m = np.zeros(len(s), bool); m[o] = s[o] > 0; return m


def cad_set(dE, delta):
    """Smallest S whose complement has total score < delta (Sricharan & Das 2014)."""
    o = np.argsort(-dE, kind="stable"); rest = dE.sum() - np.cumsum(dE[o])
    m = np.zeros(len(dE), bool)
    if dE.sum() < delta: return m
    m[o[: int(np.argmax(rest < delta)) + 1]] = True; return m


def run(job):
    scen, topo, seed, cfg, thr, r = job
    t0 = time.time(); rng = np.random.default_rng(seed)
    noev = scen == "virtual_drift"; ts = None
    if not noev:
        low = max(cfg.warmup + 20, int(0.30 * cfg.T))
        high = max(low + 1, min(cfg.T - cfg.horizon - 2, int(0.70 * cfg.T)))
        ts = int(rng.integers(low, high + 1))
    n = cfg.n
    G = W.generate_graph(n, topo, cfg.avg_degree, rng, cfg.eps)
    noise = W.initialize_noise_edges(G, rng, cfg.affected_noise_fraction)
    rng.normal(size=n)                                  # initial consensus values
    E = [W.edge_key(u, v) for u, v in G.edges()]; pos = {e: i for i, e in enumerate(E)}
    U = np.array([min(e) for e in E]); V = np.array([max(e) for e in E]); und = {(a, b): i for i, (a, b) in enumerate(zip(U.tolist(), V.tolist()))}
    base = np.array([G[u][v]["base_cost"] for u, v in E]); isn = np.array([e in noise for e in E])
    xi = np.zeros(len(E)); alive = np.ones(len(E), bool); nodes = np.arange(n)
    d0 = np.bincount(np.r_[U, V], np.r_[1 / base, 1 / base], n); eps0 = 1 / (1 + d0.max())
    end = cfg.T if noev else ts + cfg.horizon
    last = end if scen != "progressive_regional_latency" else ts + cfg.progressive_duration - 1
    S = np.full((cfg.T + 1, len(DET)), np.nan); prev = None; rows = []; phys = impact = None; keep = []
    mask = lambda ks: np.isin(np.arange(len(E)), [und[k] for k in ks])
    snap = lambda full: Snap(n, U, V, np.maximum(cfg.min_cost, base + xi), alive.copy(), nodes, eps0, cfg, full, prev.vec if prev is not None and full else None)
    for t in range(1, last + 1):
        k = isn & alive
        xi[k] = cfg.phi * xi[k] + rng.normal(0.0, cfg.sigma, k.sum())
        if t == ts:
            plan = W.sample_event_plan(G, scen, cfg, rng)
            phys = np.isin(np.arange(len(E)), [pos[e] for e in plan.affected_edges]); impact = np.zeros(len(E), bool)
        if ts is not None and t >= ts and (t == ts or scen == "progressive_regional_latency"):
            before = snap(False).F
            if scen in ("random_edge_failure", "spatial_obstacle"): alive &= ~phys
            elif scen in ("random_node_failure", "relay_failure"):
                alive &= ~phys; nodes = np.setdiff1d(nodes, plan.affected_nodes)
            else:
                f = cfg.event_cost_multiplier
                if scen == "progressive_regional_latency": f **= 1 / cfg.progressive_duration
                base[phys] *= f
            impact |= mask(before ^ snap(False).F)
        if t < cfg.warmup - 1 or t > end: continue
        cur = snap(True)
        if prev is not None:
            v, dE, dc, w, wf = scores(prev, cur, cfg); S[t] = v
            if ts is not None and t >= ts: keep.append((t, mask(prev.F ^ cur.F), dE, dc, w[U] + w[V], w, wf[U] + wf[V], wf))
        prev = cur
    for t, cert, dE, dc, ds, w, dsf, wf in keep:
        for mode in (thr or {}):
            th = thr[mode][topo]; ch = dc > th["EdgeDiff"]
            cand = {"MSF": cert, "CAD": cad_set(dE, th["CAD"]), "EdgeDiff": ch,
                    "DeltaConAttr": ch & ((w[U] > th["DCnode"]) | (w[V] > th["DCnode"])),
                    "DeltaConAttrFixEps": ch & ((wf[U] > th["DCnodeFixEps"]) | (wf[V] > th["DCnodeFixEps"]))}
            for tn, tr in (("phys", phys), ("impact", impact)):
                c2 = dict(cand)
                c2["CAD_oracleK"] = topk(dE, tr.sum()); c2["DeltaConAttr_oracleK"] = topk(np.where(dc > 0, ds, 0), tr.sum())
                c2["EdgeDiff_oracleK"] = topk(dc, tr.sum())
                for ln, pr in c2.items():
                    rows.append((scen, topo, r, seed, ts, t, mode, tn, ln, *prf(pr, tr), int(pr.sum()), int(tr.sum())))
    return scen, topo, r, seed, ts, S, rows, (None if phys is None else (int(phys.sum()), int(impact.sum()))), time.time() - t0


COLS = "scenario topology run seed t_star t mode truth localizer P R F1 size truth_size".split()

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--config", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--stage", choices=["cal", "bench"], required=True); ap.add_argument("--runs", type=int); ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args(); cfg = load_cfg(a.config); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    if a.stage == "cal":
        R = a.runs or cfg.calibration_runs
        jobs = [("virtual_drift", tp, 900_000 + 10_000 * (i + 1) + r, cfg, None, r) for i, tp in enumerate(TOPOS) for r in range(R)]
    else:
        thr = json.load(open(out / "thresholds.json")); R = a.runs or cfg.runs
        jobs = [(s, tp, 50_000_000 + 100_000 * si + 10_000 * ti + r, cfg, thr, r) for r in range(R) for si, s in enumerate(SCEN) for ti, tp in enumerate(TOPOS)]
    done = {p.name for p in out.glob(a.stage + "_*.npz")}
    jobs = [j for j in jobs if f"{a.stage}_{j[0]}_{j[1]}_{j[5]}.npz" not in done]
    with Pool(a.workers) as pool:
        for i, (s, tp, r, seed, ts, S, rows, tr, dt) in enumerate(pool.imap_unordered(run, jobs)):
            if rows: pd.DataFrame(rows, columns=COLS).to_pickle(out / f"loc_{s}_{tp}_{r}.pkl")
            np.savez(out / f"tmp_{a.stage}_{s}_{tp}_{r}.npz", S=S, ts=-1 if ts is None else ts, seed=seed, truth=tr or (0, 0))
            os.replace(out / f"tmp_{a.stage}_{s}_{tp}_{r}.npz", out / f"{a.stage}_{s}_{tp}_{r}.npz")
            if i % 40 == 0: print(i, len(jobs), s, tp, r, round(dt, 1), flush=True)
    if a.stage == "cal":
        import dataclasses; thr = {}
        for mode in ("far", "arl0"):
            c2 = dataclasses.replace(cfg, calibration_mode=mode); thr[mode] = {}
            for tp in TOPOS:
                Ss = [np.load(p)["S"][cfg.warmup:] for p in sorted(out.glob(f"cal_virtual_drift_{tp}_*.npz"))]
                thr[mode][tp] = {}
                for j, d in enumerate(DET):
                    th, ach = W.choose_calibration_threshold([x[:, j] for x in Ss], c2)
                    thr[mode][tp][d] = th; print(mode, tp, d, th, ach)
        json.dump(thr, open(out / "thresholds.json", "w"), indent=1)

if __name__ == "__main__": main()
