#!/usr/bin/env python3
"""Robustness campaign: event strength, event extent, drift level, graph size, and power-grid test topologies.
See PROTOCOLE.md. usage: robust.py cal|event|n1 <out dir> [--offset N] [--runs R] [--only BLOCK] [--check]
Needs two_stage.py, experiments_watchdog_revised.py and cfg.json of test_lambda2_msf/code in the same folder, and
`pip install matpower` for the grid cases (only its data files are read)."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys, json, argparse, dataclasses, importlib.util, re, time
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd, networkx as nx, scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra
import two_stage as T, experiments_watchdog_revised as W

DRIFT = {"low": (.1, .02), "mid": (1., .02), "high": (1., .05)}          # share of fluctuating edges, sigma
FAM = ["er", "ba", "ws", "rgg"]; GRID = ["case118", "case300", "case1354pegase"]
COST = [(s, .08, m) for s in ("regional_latency_shift", "community_bridge_degradation") for m in (1.05, 1.1, 1.2, 1.4, 1.8)]
REM = [(s, f, 0.) for s in ("random_edge_failure", "spatial_obstacle") for f in (.005, .01, .02, .04, .08)]
BASE4 = [(s, .08, 1.8) for s in ("regional_latency_shift", "community_bridge_degradation")] + [(s, .08, 0.) for s in ("random_edge_failure", "spatial_obstacle")]
GEV = [("random_edge_failure", f, 0.) for f in (.02, .08)] + [("hop_region_failure", f, 0.) for f in (.02, .08)] + [("hop_region_cost", .08, m) for m in (1.2, 1.8)]
FAR = .005
# block: (families, n, drift levels, events, event replicates, calibration streams, calibration steps)
BLOCK = {"strength": (FAM, 500, ["low", "mid", "high"], COST + REM, 30, 20, 100),
         "n250": (FAM, 250, ["low"], BASE4, 30, 20, 100), "n1000": (FAM, 1000, ["low"], BASE4, 30, 20, 100),
         "n2000": (FAM, 2000, ["low"], BASE4, 20, 20, 50),
         "grid118": (["case118"], 0, ["low", "mid"], GEV, 30, 20, 100), "grid300": (["case300"], 0, ["low", "mid"], GEV, 30, 20, 100),
         "grid1354": (["case1354pegase"], 0, ["low", "mid"], GEV, 30, 20, 50)}


def grid_case(name):
    """Buses = vertices, in-service branches = edges, parallel branches merged; cost = |series reactance| / median."""
    f = Path(importlib.util.find_spec("matpower").submodule_search_locations[0]) / "data" / f"{name}.m"
    b = re.search(r"mpc\.branch\s*=\s*\[(.*?)\];", f.read_text(errors="replace"), re.S)[1]
    rows = [[float(x) for x in l.split("%")[0].replace(";", " ").split()] for l in b.splitlines()]
    y = {}
    for r in rows:
        if len(r) > 10 and r[10] > 0 and r[0] != r[1]: e = (int(min(r[0], r[1])), int(max(r[0], r[1]))); y[e] = y.get(e, 0) + 1 / max(abs(r[3]), 1e-5)
    ids = {v: i for i, v in enumerate(sorted({v for e in y for v in e}))}; c = np.array([1 / v for v in y.values()]); c = np.maximum(c / np.median(c), .01)
    G = nx.Graph(); G.add_nodes_from(range(len(ids)))
    for (a, b), x in zip(y, c): G.add_edge(ids[a], ids[b], base_cost=float(x), weight=float(x))
    return G


class Stream:
    def __init__(s, fam, n, drift, cfg, seed):
        s.rng = rng = np.random.default_rng(seed); s.cfg = cfg; s.grid = fam.startswith("case")
        s.G = grid_case(fam) if s.grid else W.generate_graph(n, fam, cfg.avg_degree, rng, cfg.eps); s.n = s.G.number_of_nodes()
        E = [W.edge_key(u, v) for u, v in s.G.edges()]; s.pos = {e: i for i, e in enumerate(E)}; s.m = len(E)
        s.U = np.array([min(e) for e in E]); s.V = np.array([max(e) for e in E]); s.base = np.array([s.G[u][v]["base_cost"] for u, v in E])
        fr, sg = DRIFT[drift]; s.isn = np.zeros(s.m, bool); s.isn[rng.choice(s.m, max(1, round(fr * s.m)), replace=False)] = True
        s.sg = sg * (s.base if s.grid else np.ones(s.m))                   # grid costs are heterogeneous: relative drift
        s.xi = np.where(s.isn, rng.normal(size=s.m) * s.sg / np.sqrt(1 - cfg.phi ** 2), 0.)
        d0 = np.bincount(np.r_[s.U, s.V], np.r_[1 / s.base, 1 / s.base], s.n); s.eps0 = 1 / (1 + d0.max()); s.nodes = np.arange(s.n); s.all1 = np.ones(s.m, bool)
    def step(s): s.xi = np.where(s.isn, s.cfg.phi * s.xi + s.rng.normal(size=s.m) * s.sg, 0.)
    def cost(s, base=None): return np.maximum(s.cfg.min_cost, (s.base if base is None else base) + s.xi)
    def snap(s, c, alive, full=True, v0=None): return T.Snap(s.n, s.U, s.V, c, alive, s.nodes, s.eps0, s.cfg, full, v0)
    def inF(s, S): return np.array([e in S.F for e in zip(s.U.tolist(), s.V.tolist())])
    def event(s, scen, frac, seed):
        rng = np.random.default_rng(seed); phys = np.zeros(s.m, bool)
        if scen.startswith("hop_region"):                                  # lines nearest, in hops, to a random bus
            d = nx.single_source_shortest_path_length(s.G, int(rng.integers(s.n))); h = np.array([d.get(a, 1e9) + d.get(b, 1e9) for a, b in zip(s.U.tolist(), s.V.tolist())], float)
            phys[np.lexsort((rng.random(s.m), h))[:max(1, round(frac * s.m))]] = True
        else:
            p = W.sample_event_plan(s.G, scen, dataclasses.replace(s.cfg, event_edge_fraction=frac), rng); phys[[s.pos[e] for e in p.affected_edges]] = True
        return phys


def cal(job):
    bl, fam, n, dr, r, steps, cfg, seed = job; s = Stream(fam, n, dr, cfg, seed); p = s.snap(s.cost(), s.all1); out = []; ch = 0; tu = 0.
    for _ in range(steps):
        s.step(); c = s.snap(s.cost(), s.all1, v0=p.vec); out.append(T.scores(p, c, cfg)[0]); x = len(p.F ^ c.F); ch += x > 0; tu += x / (2 * len(c.F)); p = c
    return (bl, fam, dr, r), np.array(out), ch / steps, s.n, s.m, tu / steps


def eff(s, c, alive, src):
    i = np.flatnonzero(alive); g = sp.csr_matrix((c[i], (s.U[i], s.V[i])), shape=(s.n, s.n))
    D = dijkstra(g, directed=False, indices=src); D[np.arange(len(src)), src] = np.inf; return (1 / D).sum() / (len(src) * (s.n - 1))


def event(job):
    bl, fam, n, dr, r, evs, cfg, seed, th, check = job; s = Stream(fam, n, dr, cfg, seed)
    cp = s.cost(); A = s.snap(cp, s.all1); inA = s.inF(A); s.step(); before = s.cost(); inN = s.inF(s.snap(before, s.all1, False)); src = s.nodes if s.n <= 1000 else np.sort(np.random.default_rng(seed + 5).choice(s.n, 500, replace=False)); P1 = eff(s, before, s.all1, src)
    tie = np.random.default_rng(seed + 7).random(s.m); D, L, Q = [], [], []
    def rank(cand, v): i = np.flatnonzero(cand); return i[np.lexsort((tie[i], -v[i]))]
    def top(o, k): x = np.zeros(s.m, bool); x[o[:k]] = True; return x
    for scen, frac, mult in evs:
        phys = s.event(scen, frac, seed + 31 * (sorted({e[0] for e in evs}).index(scen) + 1)); alive = s.all1 if mult else ~phys
        after = s.cost(np.where(phys, s.base * mult, s.base)) if mult else before
        B = s.snap(after, alive, v0=A.vec); v, dE, dc, w, _ = T.scores(A, B, cfg); inB = s.inF(B); id_ = (bl, fam, dr, r, scen, frac, mult)
        C, Sm, I = inA ^ inB, inA & ~inB, inN ^ inB; Im = inN & ~inB; a, p = int((phys & inN).sum()), int(phys.sum())
        D.append((*id_, s.n, s.m, p, a, int(Im.sum()), int((inB & ~inN).sum()), int((inB & ~inN & phys).sum()), int(C.sum()), int((Im & ~phys).sum()), *(x > t for x, t in zip(v, th))))
        oE, oC = rank(dc > 0, dc), rank(dE > 0, dE); k, l = int(C.sum()), int(Sm.sum()); chg = dc > th[T.DET.index("EdgeDiff")]
        cand = {"MSF": C, "MSF_leaving": Sm, "CAD": T.cad_set(dE, th[T.DET.index("CAD")]), "EdgeDiff": chg, "CAD_k": top(oC, k), "EdgeDiff_k": top(oE, k), "CAD_l": top(oC, l), "EdgeDiff_l": top(oE, l)}
        for nm, x in cand.items(): L.append((*id_, "phys", nm, *T.prf(x, phys), int(x.sum())))
        L.append((*id_, "impact", "MSF", *T.prf(C, I), k)); L.append((*id_, "impact", "EdgeDiff", *T.prf(chg, I), int(chg.sum()))); L.append((*id_, "impact", "CAD", *T.prf(cand["CAD"], I), int(cand["CAD"].sum())))
        F = nx.Graph(); F.add_nodes_from(range(s.n)); F.add_weighted_edges_from((s.U[i], s.V[i], after[i]) for i in np.flatnonzero(inB)); rep = np.zeros(s.m)
        for i in np.flatnonzero(Sm):
            try: q = nx.shortest_path(F, s.U[i], s.V[i]); rep[i] = max(F[x][y]["weight"] for x, y in zip(q, q[1:])) - cp[i]
            except nx.NetworkXNoPath: rep[i] = np.inf
        P0 = eff(s, after, alive, src); kk = max(1, round(p / 8))
        M = {"MSF": rank(Sm, rep), "MSF_cheapest": rank(Sm, -cp), "CAD": oC, "EdgeDiff": oE, "Changed_cheapest": rank(chg, -cp), "Changed_random": rank(chg, np.zeros(s.m))}
        for nm, o in M.items():
            fix = top(o, kk) & phys; q = eff(s, np.where(fix, before, after), alive | fix, src); Q.append((*id_, nm, kk, len(o), int(fix.sum()), P0, P1, (q - P0) / (P1 - P0) if P1 > P0 * (1 + 1e-12) else np.nan))
        if check:
            assert not (Im & ~phys).any(); assert mult or (Im == (phys & inN)).all(); assert (C == ((inA ^ inN) ^ I)).all(); assert np.isclose(eff(s, np.where(phys, before, after), alive | phys, src), P1); assert P1 >= P0
    return D, L, Q


def n1(job):
    fam, dr, i0, i1, cfg, seed, th = job; s = Stream(fam, 0, dr, cfg, seed); cp = s.cost(); A = s.snap(cp, s.all1); inA = s.inF(A); s.step(); c = s.cost(); N = s.snap(c, s.all1, v0=A.vec); inN = s.inF(N); out = []
    br = {W.edge_key(*e) for e in nx.bridges(s.G)}
    for i in range(i0, min(i1, s.m)):
        al = s.all1.copy(); al[i] = False; B = s.snap(c, al, v0=A.vec); v, dE, dc, w, _ = T.scores(A, B, cfg); inB = s.inF(B); Im = inN & ~inB
        out.append((fam, dr, i, W.edge_key(s.U[i], s.V[i]) in br, bool(inN[i]), int(Im.sum()), bool(Im[i]), int((inN ^ inB).sum()), int((inA ^ inB).sum()), bool((inA & ~inB)[i]), int(np.argmax(dE)) == i, *(x > t for x, t in zip(v, th))))
    return out

ID = "block family drift run scenario extent multiplier".split()
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("stage", choices=["cal", "event", "n1"]); ap.add_argument("out"); ap.add_argument("--offset", type=int, default=70_000_000); ap.add_argument("--runs", type=int); ap.add_argument("--only"); ap.add_argument("--check", action="store_true")
    a = ap.parse_args(); cfg = T.load_cfg(Path(__file__).with_name("cfg.json")); O = Path(a.out); O.mkdir(parents=True, exist_ok=True); names = a.only.split(",") if a.only else list(BLOCK); t0 = time.time()
    seed = lambda b, f, d, r, c: a.offset + 5_000_000 * c + 200_000 * list(BLOCK).index(b) + 40_000 * (FAM.index(f) if f in FAM else 0) + 10_000 * list(DRIFT).index(d) + r * 300
    for b in names:
        fams, n, drs, evs, R, cs, ck = BLOCK[b]; R = a.runs or R
        if a.stage == "cal":
            J = [(b, f, n, d, r, ck, cfg, seed(b, f, d, r, 1)) for r in range(min(cs, a.runs or cs)) for f in fams for d in drs]
            with Pool(4) as p: X = p.map(cal, J, chunksize=1)
            th, rows = {}, []
            for f in fams:
                for d in drs:
                    Y = [x for x in X if x[0][1] == f and x[0][2] == d]; Z = np.concatenate([x[1] for x in Y]); q = np.quantile(Z, 1 - FAR, axis=0, method="higher"); th[f"{f}|{d}"] = q.tolist()
                    rows.append((b, f, d, np.mean([x[3] for x in Y]), np.mean([x[4] for x in Y]), len(Z), np.mean([x[2] for x in Y]), np.mean([x[5] for x in Y]), *(Z > q).mean(0)))
            json.dump(th, open(O / f"thr_{b}.json", "w"), indent=1); pd.DataFrame(rows, columns=["block", "family", "drift", "n", "m", "steps", "forest_change_rate", "share_exchanged"] + ["exceed_" + d for d in T.DET]).to_csv(O / f"cal_{b}.csv", index=False)
        elif a.stage == "event":
            th = json.load(open(O / f"thr_{b}.json")); J = [(b, f, n, d, r, evs, cfg, seed(b, f, d, r, 0), th[f"{f}|{d}"], a.check) for r in range(R) for f in fams for d in drs]
            with Pool(4) as p: X = list(p.imap_unordered(event, J))
            for i, (nm, cols) in enumerate((("events", "n m P P_in_F leaving entering entering_affected certificate leaving_not_affected".split() + ["hit_" + d for d in T.DET]), ("loc", "truth localizer precision recall F1 size".split()), ("repair", "method k n_ranked n_useful eff_event eff_restored recovered".split()))):
                pd.DataFrame([q for x in X for q in x[i]], columns=ID + cols).sort_values(ID, kind="stable").to_csv(O / f"{nm}_{b}.csv", index=False)
        elif b.startswith("grid"):
            th = json.load(open(O / f"thr_{b}.json")); f = fams[0]; m = grid_case(f).number_of_edges()
            J = [(f, d, i, i + 20, cfg, seed(b, f, d, 0, 2), th[f"{f}|{d}"]) for d in drs for i in range(0, m, 20)]
            with Pool(4) as p: X = p.map(n1, J, chunksize=1)
            pd.DataFrame([q for x in X for q in x], columns="case drift line bridge in_forest n_leaving line_leaves impact_size certificate_size line_in_certificate CAD_top1_is_line".split() + ["hit_" + d for d in T.DET]).to_csv(O / f"n1_{b}.csv", index=False)
        print(a.stage, b, round(time.time() - t0), "s", flush=True)

if __name__ == "__main__": main()
