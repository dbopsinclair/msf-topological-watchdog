#!/usr/bin/env python3
"""Reference value of the cause score, on the 720 abrupt-event streams of the confirmatory campaign.
usage: ceiling.py <res dir> <out csv>.  p = affected edges, a = affected edges in the forest just before the event."""
import sys, dataclasses
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd
import two_stage as T, experiments_watchdog_revised as W
res = Path(sys.argv[1]); cfg = T.load_cfg(Path(__file__).with_name("cfg.json"))
def run(job):
    s, tp, r, seed = job; rng = np.random.default_rng(seed); ts = int(rng.integers(max(cfg.warmup + 20, int(.3 * cfg.T)), min(cfg.T - cfg.horizon - 2, int(.7 * cfg.T)) + 1)); n = cfg.n
    G = W.generate_graph(n, tp, cfg.avg_degree, rng, cfg.eps); noise = W.initialize_noise_edges(G, rng, cfg.affected_noise_fraction); rng.normal(size=n)
    E = [W.edge_key(u, v) for u, v in G.edges()]; pos = {e: i for i, e in enumerate(E)}; U = np.array([min(e) for e in E]); V = np.array([max(e) for e in E]); m = len(E)
    base = np.array([G[u][v]["base_cost"] for u, v in E]); k = np.array([e in noise for e in E]); xi = np.zeros(m); c = lambda b: np.maximum(cfg.min_cost, b + xi)
    for t in range(1, ts + 1):
        if t == ts: cp = c(base)
        xi[k] = cfg.phi * xi[k] + rng.normal(0, cfg.sigma, k.sum())
    P = np.zeros(m, bool); P[[pos[e] for e in W.sample_event_plan(G, s, cfg, rng).affected_edges]] = True
    f = lambda c, al: np.isin(np.arange(m), [ix[e] for e in T.Snap(n, U, V, c, al, None, 0, cfg, False).F]); ix = {e: i for i, e in enumerate(zip(U.tolist(), V.tolist()))}; al = np.ones(m, bool)
    cost = s in ("community_bridge_degradation", "regional_latency_shift"); A = f(cp, al); N = f(c(base), al); B = f(c(np.where(P, base * cfg.event_cost_multiplier, base)), al) if cost else f(c(base), ~P)
    z = np.load(res / f"bench_{s}_{tp}_{r}.npz"); L = pd.read_pickle(res / f"loc_{s}_{tp}_{r}.pkl"); q = L[(L.t == ts) & (L["mode"] == "far") & (L.truth == "phys") & (L.localizer == "MSF")].F1.iloc[0]
    I, C = N ^ B, A ^ B; assert (int(P.sum()), int(I.sum())) == tuple(z["truth"]) and int(z["ts"]) == ts; o = T.prf(C, P); assert np.isclose(o[2], q)
    p, a = int(P.sum()), int((P & N).sum()); lv, en = N & ~B, B & ~N; assert not (lv & ~P).any() and (cost or (lv == (P & N)).all())
    return s, tp, r, m, p, a, int(lv.sum()), int(en.sum()), int((en & P).sum()), 2 * a / (2 * a + p), T.prf(I, P)[2], *o, *T.prf(A & ~B, P)
if __name__ == "__main__":
    J = [(s, tp, r, 50_000_000 + 100_000 * i + 10_000 * j + r) for i, s in enumerate(T.SCEN) for j, tp in enumerate(T.TOPOS) for r in range(30) if s not in ("virtual_drift", "progressive_regional_latency")]
    with Pool(4) as p: X = p.map(run, J, chunksize=4)
    D = pd.DataFrame(X, columns="scenario topology run m P a leaving entering entering_affected reference_F1 impact_vs_cause_F1 P_cert R_cert F1_cert P_leaving R_leaving F1_leaving".split()); D.to_csv(sys.argv[2], index=False)
    pd.set_option("display.width", 220); print(len(D), D[["leaving", "entering", "entering_affected"]].sum().to_dict()); c = D.columns[9:]; print(D[c].mean().round(3)); print(D.groupby("topology")[list(c)].mean().round(3).to_string()); print(D.groupby("scenario")[list(c)].mean().round(3).to_string()); print("random-event value", (2 * 499 / D.m / (1 + 2 * 499 / D.m)).groupby(D.topology).mean(), (D.F1_cert / D.reference_F1).describe(), (D.F1_cert - D.reference_F1).mean(), (D.F1_cert > D.reference_F1).sum())
