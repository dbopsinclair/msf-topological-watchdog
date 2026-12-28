#!/usr/bin/env python3
"""Failures of equal amplitude on critical and on redundant edges. See ../PROTOCOLE.md, part B.
usage: selectivity.py <out dir> [--runs R] [--cal C] [--offset N]
Needs common.py, robust.py (robustesse/code), two_stage.py, experiments_watchdog_revised.py and cfg.json in the same folder."""
import common as Q
import argparse
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd, networkx as nx
import robust as R, two_stage as T, experiments_watchdog_revised as W

CELL = [(f, d) for f in R.FAM + ["case118", "case300"] for d in ("low", "mid")]; STRATUM = 10
KIND = [("removal", 0.), ("increase", .2), ("increase", .8)]; EXTENT = lambda f: (1, 5) if f.startswith("case") else (1, 5, 20)
SIG = Q.SIG + ["Efficiency"]
ID = "family drift run kind amplitude edges group".split()


def seed(offset, f, d, r, cal): return offset + 5_000_000 * cal + 100_000 * CELL.index((f, d)) + 300 * r


def measure(s, p, c, ep):
    v, dE, dc, _ = Q.signals(p, c, s.cfg); e = Q.efficiency(s.n, s.U, s.V, c.cost, c.alive); return np.r_[v, abs(e - ep) / ep], dc, e


def calibrate(job):
    f, d, sd, cfg = job; s = R.Stream(f, 500, d, cfg, sd); c0 = s.cost(); p = s.snap(c0, s.all1); e = Q.efficiency(s.n, s.U, s.V, c0, s.all1); out = []
    for _ in range(100): s.step(); c = s.snap(s.cost(), s.all1, v0=p.vec); v, _, e = measure(s, p, c, e); out.append(v); p = c
    return (f, d), np.array(out)


def event(job):
    f, d, r, sd, cfg, th = job; s = R.Stream(f, 500, d, cfg, sd); cp = s.cost(); A = s.snap(cp, s.all1); eA = Q.efficiency(s.n, s.U, s.V, cp, s.all1); inA = s.inF(A); s.step(); before = s.cost()
    inN = s.inF(s.snap(before, s.all1, False)); eN = Q.efficiency(s.n, s.U, s.V, before, s.all1); bc = Q.betweenness(s.n, s.U, s.V, before, s.all1)
    rng = np.random.default_rng(sd + 11); tie = rng.random(s.m); order = np.argsort(before, kind="stable"); strata = [order[i:i + STRATUM] for i in range(0, s.m - STRATUM + 1, STRATUM)]; strata = [strata[i] for i in rng.permutation(len(strata))]
    pick = {"critical": [g[np.lexsort((tie[g], -bc[g]))[0]] for g in strata], "redundant": [g[np.lexsort((tie[g], bc[g]))[0]] for g in strata]}
    bridge = {W.edge_key(*e) for e in nx.bridges(s.G)}; med = np.median(s.base); rows, loc = [], []
    for kind, amp in KIND:
        for q in EXTENT(f):
            for grp, e in pick.items():
                phys = np.zeros(s.m, bool); phys[e[:q]] = True; alive = ~phys if kind == "removal" else s.all1; after = np.where(phys, before + amp * med, before)
                B = s.snap(after, alive, v0=A.vec); v, dc, eB = measure(s, A, B, eA); inB = s.inF(B); C = inA ^ inB; i = (f, d, r, kind, amp, q, grp)
                rows.append((*i, before[phys].sum(), (phys & inN).sum(), sum(W.edge_key(s.U[j], s.V[j]) in bridge for j in e[:q]), int((inN ^ inB).sum()), int(C.sum()), (eN - eB) / eN, *v, *(v > th[f, d])))
                o = np.lexsort((tie, -dc)); top = np.zeros(s.m, bool); top[o[:int(C.sum())]] = True
                for nm, x in (("MSF", C), ("MSF_leaving", inA & ~inB), ("EdgeDiff_k", top)): loc.append((*i, nm, *T.prf(x, phys), int(x.sum())))
    return rows, loc


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--runs", type=int, default=60); ap.add_argument("--cal", type=int, default=40); ap.add_argument("--offset", type=int, default=150_000_000)
    a = ap.parse_args(); O = Path(a.out); O.mkdir(parents=True, exist_ok=True); cfg = T.load_cfg(Path(__file__).with_name("cfg.json"))
    with Pool(4) as p:
        X = p.map(calibrate, [(f, d, seed(a.offset, f, d, r, 1), cfg) for r in range(a.cal) for f, d in CELL], chunksize=1); Z = {k: np.concatenate([x for c, x in X if c == k]) for k in CELL}
        th = {k: np.quantile(z, 1 - R.FAR, axis=0, method="higher") for k, z in Z.items()}
        pd.DataFrame([(*k, len(Z[k]), *t) for k, t in th.items()], columns=["family", "drift", "steps"] + SIG).to_csv(O / "selectivity_thresholds.csv", index=False); print("calibration done", flush=True)
        Y = p.map(event, [(f, d, r, seed(a.offset, f, d, r, 0), cfg, th) for r in range(a.runs) for f, d in CELL], chunksize=1)
    pd.DataFrame([q for y in Y for q in y[0]], columns=ID + "cost_affected in_forest bridges impact_size certificate_size efficiency_loss".split() + SIG + ["hit_" + x for x in SIG]).sort_values(ID, kind="stable").to_csv(O / "selectivity_events.csv.gz", index=False)
    pd.DataFrame([q for y in Y for q in y[1]], columns=ID + "localizer precision recall F1 size".split()).sort_values(ID, kind="stable").to_csv(O / "selectivity_localization.csv.gz", index=False)


if __name__ == "__main__": main()
