#!/usr/bin/env python3
"""Complete monitoring chain: alarm at a threshold fixed in advance, then localization and repair at the step of the alarm.
See ../PROTOCOLE.md, part A. usage: chain.py thr|cal|run <out dir> [--runs R] [--offset N]
  thr <out dir> --v5 raw/calibration_v5.npz   detection thresholds from the 240 separate event-free streams
  cal <out dir>                               thresholds of the localizers for the comparison with the snapshot 11 steps earlier
  run <out dir> --loc test_lambda2_msf/tables/thresholds.json
Needs common.py, two_stage.py, experiments_watchdog_revised.py and cfg.json in the same folder."""
import common as Q
import argparse, json
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd, networkx as nx
import two_stage as T, experiments_watchdog_revised as W

FAR = (.02, .1, .5); LAG = 11; H = 10; KS = (5, 10, 20, 40)
REPAIR = ["random_edge_failure", "spatial_obstacle", "community_bridge_degradation", "regional_latency_shift", "progressive_regional_latency"]
REMOVAL = ("random_edge_failure", "spatial_obstacle", "random_node_failure", "relay_failure")
WITH_COUNT = ["d_H", "d_W", "MSFscore", "Lambda2"]                        # also evaluated with "or edge count"
DET = Q.SIG + [d + "|EdgeCount" for d in WITH_COUNT]
SIZES = ["n_certificate", "n_leaving", "n_changed", "n_CAD"]
COL_LOC = "scenario topology run delay lag truth localizer precision recall F1 size".split()
COL_REP = "scenario topology run delay lag method k n_ranked n_useful eff_event eff_restored recovered".split()


def exceed(S, th):
    """Boolean (steps, DET): exceedance of each alarm, given the thresholds of one family."""
    x = S[:, :len(Q.SIG)] > np.array([th[d] for d in Q.SIG]); ec = x[:, Q.SIG.index("EdgeCount")]
    return np.c_[x, np.stack([x[:, Q.SIG.index(d)] | ec for d in WITH_COUNT], 1)]


def simulate(scen, topo, seed, cfg):
    """Stream of two_stage.run, draw for draw. Yields (t, t_star, stream state) for each step from the warm-up."""
    rng = np.random.default_rng(seed); ts = None; n = cfg.n
    if scen != "virtual_drift":
        low = max(cfg.warmup + 20, int(.30 * cfg.T)); ts = int(rng.integers(low, max(low + 1, min(cfg.T - cfg.horizon - 2, int(.70 * cfg.T))) + 1))
    G = W.generate_graph(n, topo, cfg.avg_degree, rng, cfg.eps); noise = W.initialize_noise_edges(G, rng, cfg.affected_noise_fraction); rng.normal(size=n)
    E = [W.edge_key(u, v) for u, v in G.edges()]; pos = {e: i for i, e in enumerate(E)}; m = len(E)
    s = argparse.Namespace(n=n, m=m, ts=ts, U=np.array([min(e) for e in E]), V=np.array([max(e) for e in E]), base0=np.array([G[u][v]["base_cost"] for u, v in E]), phys=np.zeros(m, bool))
    s.keys = list(zip(s.U.tolist(), s.V.tolist())); isn = np.array([e in noise for e in E]); xi = np.zeros(m); alive = np.ones(m, bool); base = s.base0.copy(); nodes = np.arange(n)
    d0 = np.bincount(np.r_[s.U, s.V], np.r_[1 / base, 1 / base], n); s.eps0 = 1 / (1 + d0.max()); vec = None
    for t in range(1, (cfg.T if ts is None else ts + H) + 1):
        k = isn & alive; xi[k] = cfg.phi * xi[k] + rng.normal(0, cfg.sigma, k.sum())
        if t == ts: plan = W.sample_event_plan(G, scen, cfg, rng); s.phys[[pos[e] for e in plan.affected_edges]] = True
        if ts is not None and t >= ts and (t == ts or scen == "progressive_regional_latency"):
            if scen in REMOVAL: alive &= ~s.phys; nodes = np.setdiff1d(nodes, plan.affected_nodes)
            else: base[s.phys] *= cfg.event_cost_multiplier ** (1 / cfg.progressive_duration if scen == "progressive_regional_latency" else 1)
        if t < cfg.warmup - 1: continue
        c = T.Snap(n, s.U, s.V, np.maximum(cfg.min_cost, base + xi), alive.copy(), nodes, s.eps0, cfg, True, vec); vec = c.vec
        c.restored = np.maximum(cfg.min_cost, s.base0 + xi)               # same fluctuations, without the event
        yield t, s, c


def localizer_thresholds(x): return {k: float(x[k]) for k in ("CAD", "EdgeDiff", "DCnode")}


def lag_job(job):
    topo, r, seed, cfg = job; ring, out = [], []
    for t, s, c in simulate("virtual_drift", topo, seed, cfg):
        ring = (ring + [c])[-LAG - 1:]
        if t >= cfg.warmup + LAG: out.append(T.scores(ring[0], c, cfg)[0])
    return topo, np.array(out)


def examine(p, c, s, cfg, th, tie, repair, ks):
    """Edge sets and repair rankings obtained by comparing the snapshots p and c, evaluated against the event at the time of c."""
    _, dE, dc, w = Q.signals(p, c, cfg); m = s.m; inn = lambda F: np.array([e in F for e in s.keys]); inA, inB = inn(p.F), inn(c.F); C, Sm = inA ^ inB, inA & ~inB
    ch = dc > th["EdgeDiff"]; ds = w[s.U] + w[s.V]
    def rank(cand, v): i = np.flatnonzero(cand); return i[np.lexsort((tie[i], -v[i]))]
    def top(o, k): x = np.zeros(m, bool); x[o[:k]] = True; return x
    oE, oC, k = rank(dc > 0, dc), rank(dE > 0, dE), int(C.sum())
    sets = {"MSF": C, "MSF_leaving": Sm, "CAD": T.cad_set(dE, th["CAD"]), "DeltaConAttr": ch & ((w[s.U] > th["DCnode"]) | (w[s.V] > th["DCnode"])), "EdgeDiff": ch, "CAD_k": top(oC, k), "EdgeDiff_k": top(oE, k)}
    N = T.Snap(s.n, s.U, s.V, c.restored, np.ones(m, bool), None, s.eps0, cfg, False); impact = inn(N.F) ^ inB
    loc = [(tn, nm, *T.prf(x, tr), int(x.sum())) for tn, tr in (("cause", s.phys), ("impact", impact)) for nm, x in sets.items()]
    if not repair: return loc, []
    F = nx.Graph(); F.add_nodes_from(range(s.n)); F.add_weighted_edges_from((s.U[i], s.V[i], c.cost[i]) for i in np.flatnonzero(inB)); rep = np.zeros(m)
    for i in np.flatnonzero(Sm):
        try: q = nx.shortest_path(F, s.U[i], s.V[i]); rep[i] = max(F[a][b]["weight"] for a, b in zip(q, q[1:])) - p.cost[i]
        except nx.NetworkXNoPath: rep[i] = np.inf
    bc = Q.betweenness(s.n, s.U, s.V, p.cost, p.alive)
    order = {"MSF": rank(Sm, rep), "CAD": oC, "DeltaConAttr": rank(ch, ds), "EdgeDiff": oE, "Changed_cheapest": rank(ch, -p.cost), "Changed_betweenness": rank(ch, bc), "Changed_random": rank(ch, np.zeros(m))}
    eff = lambda fix: Q.efficiency(s.n, s.U, s.V, np.where(fix, c.restored, c.cost), c.alive | fix)
    P0, P1 = eff(np.zeros(m, bool)), eff(s.phys); assert np.isclose(P1, Q.efficiency(s.n, s.U, s.V, c.restored, np.ones(m, bool))) and P1 > P0
    out = []
    for nm, o in order.items():
        for kk in ks: fix = top(o, kk) & s.phys; out.append((nm, kk, len(o), int(fix.sum()), P0, P1, (eff(fix) - P0) / (P1 - P0) if fix.any() else 0.))
    return loc, out


def run(job):
    scen, topo, r, seed, cfg, thr, th1, thL = job; S = np.full((cfg.T + 1, len(Q.SIG)), np.nan); Z = np.zeros((cfg.T + 1, len(SIZES)), int); snaps = {}; p = None; th = th1[topo]
    for t, s, c in simulate(scen, topo, seed, cfg):
        if p is not None:
            S[t], dE, dc, w = Q.signals(p, c, cfg); Z[t] = len(p.F ^ c.F), len(p.F - c.F), (dc > th["EdgeDiff"]).sum(), T.cad_set(dE, th["CAD"]).sum()
        snaps[t] = p = c
        if t < s.ts - LAG: snaps.pop(t - 1, None)
    ts = s.ts; tie = np.random.default_rng(seed + 7).random(s.m); w = slice(ts, ts + H + 1); steps = {0}
    for far in thr:
        x = exceed(S[w], thr[far][topo]); steps |= {int(np.argmax(x[:, j])) for j in range(len(DET)) if x[:, j].any()}
    L, R = [], []
    for d in sorted(steps):
        for lag, tl in ((1, th), (LAG, thL[topo])):
            if snaps.get(ts + d - lag) is None: raise RuntimeError("missing snapshot")
            a, b = examine(snaps[ts + d - lag], snaps[ts + d], s, cfg, tl, tie, scen in REPAIR, KS if lag == 1 else (20,)); i = (scen, topo, r, d, lag); L += [(*i, *x) for x in a]; R += [(*i, *x) for x in b]
    return (scen, topo, r, ts), S, Z, L, R


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("stage", choices=["thr", "cal", "run"]); ap.add_argument("out"); ap.add_argument("--v5"); ap.add_argument("--loc"); ap.add_argument("--runs", type=int); ap.add_argument("--offset", type=int, default=130_000_000)
    a = ap.parse_args(); O = Path(a.out); O.mkdir(parents=True, exist_ok=True); cfg = T.load_cfg(Path(__file__).with_name("cfg.json"))
    if a.stage == "thr":
        z = np.load(a.v5); X = np.concatenate([z["Q"][:, 60:, :3], z["Q"][:, 60:, 3:5], z["S"][:, 60:][:, :, [T.DET.index(d) for d in Q.SIG[5:]]]], 2)      # order of SIG
        th = {far: {f: dict(zip(Q.SIG, np.nanquantile(X[z["tp"] == f].reshape(-1, len(Q.SIG)), 1 - far / 100, axis=0, method="higher").tolist())) for f in T.TOPOS} for far in FAR}
        json.dump(th, open(O / "thresholds_detection.json", "w"), indent=1)
    elif a.stage == "cal":
        with Pool(4) as p: X = p.map(lag_job, [(f, r, a.offset + 10_000_000 + 10_000 * i + r, cfg) for r in range(a.runs or 20) for i, f in enumerate(T.TOPOS)], chunksize=1)
        th = {f: localizer_thresholds(dict(zip(T.DET, np.nanquantile(np.concatenate([x for g, x in X if g == f]), .995, axis=0, method="higher")))) for f in T.TOPOS}
        json.dump(th, open(O / "thresholds_localizers_lag11.json", "w"), indent=1)
    else:
        thr = json.load(open(O / "thresholds_detection.json")); th1 = {f: localizer_thresholds(x) for f, x in json.load(open(a.loc))["far"].items()}; thL = json.load(open(O / "thresholds_localizers_lag11.json"))
        J = [(s, f, r, a.offset + 100_000 * i + 10_000 * j + r, cfg, thr, th1, thL) for r in range(a.runs or 30) for i, s in enumerate(x for x in T.SCEN if x != "virtual_drift") for j, f in enumerate(T.TOPOS)]; X = []
        with Pool(4) as p:
            for i, x in enumerate(p.imap_unordered(run, J)): X.append(x); print(i + 1, len(J), flush=True) if i % 40 == 0 else None
        X.sort(key=lambda x: x[0]); k = [x[0] for x in X]
        np.savez_compressed(O / "chain_signals.npz", scenario=[x[0] for x in k], topology=[x[1] for x in k], run=[x[2] for x in k], t_star=[x[3] for x in k], S=np.array([x[1] for x in X]), sizes=np.array([x[2] for x in X]))
        pd.DataFrame([q for x in X for q in x[3]], columns=COL_LOC).to_csv(O / "chain_localization.csv.gz", index=False); pd.DataFrame([q for x in X for q in x[4]], columns=COL_REP).to_csv(O / "chain_repair.csv.gz", index=False)


if __name__ == "__main__": main()
