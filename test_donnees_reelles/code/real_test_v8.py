#!/usr/bin/env python3
"""Case-control test on TraffiDent version 8 (PROTOCOLE.md, amendment 2).

usage: real_test_v8.py <data dir> <v8 dir> <out dir> --pairs 2024:1-2,2024:3-4 [--district 4] [--cal-cases 200] [--test-cases 300]

Graphs, costs, scores and thresholds are those of real_test_2224.py. Each pair is
<year>:<calibration month>-<evaluation month>.
"""
import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
import argparse, json, sys, warnings
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
sys.path.insert(0, str(Path(__file__).resolve().parent))
from real_test_2224 import CFG, H, METH, PRE, R_KM, T2, edges, hav, load_meta, norm_dir, read_any

WEEK = 2016
LOCALIZERS = ("MSF", "CAD", "DeltaCon", "EdgeDiff")
G = {}


def load_month(folder, year, month, stations):
    z = np.load(folder / f"{year}_{month:02d}.npz")
    pos = {s: i for i, s in enumerate(z["station"].tolist())}
    x = z["speed"][:, [pos[s] for s in stations]]
    x[~(x > 0)] = np.nan
    return np.clip(x, 3, 85, out=x)


def load_incidents(path, year):
    d = read_any(path); d.columns = [c.strip() for c in d.columns]
    d["dt"] = pd.to_datetime(d["dt"], errors="coerce", format="%m/%d/%Y %H:%M:%S")
    d = d[d.dt.dt.year == year].copy()
    for c in ("Latitude", "Longitude", "Abs PM", "duration"):
        d[c] = pd.to_numeric(d[c], errors="coerce")
    k = [norm_dir(str(f).replace(".0", ""), x) for f, x in zip(d.Fwy, d.Freeway_direction)]
    d["num"], d["dir"] = [x[0] for x in k], [x[1] for x in k]
    d["month"] = d.dt.dt.month
    d["slot"] = ((d.dt.dt.day - 1) * 288 + (d.dt.dt.hour * 60 + d.dt.dt.minute) // 5).astype(int)
    d["is_acc"] = d.Type.isin(["UnknInj", "NoInj", "1141"])
    return d.dropna(subset=["Latitude", "Longitude"]).reset_index(drop=True)


def select_windows(m, inc, steps, rng, max_cases):
    """Accidents with at least one control: same place and time, 1 to 3 weeks away, no local incident."""
    la, lo, pm = m.Lat.values, m.Lng.values, m["Abs PM"].values
    by_road = {k: g.index.values for k, g in m.groupby(["num", "dir"])}
    ila, ilo, isl = inc.Latitude.values, inc.Longitude.values, inc.slot.values
    acc = inc[inc.is_acc & (inc.duration >= 30) & inc["Abs PM"].notna()]
    log = {"accidents >= 30 min": len(acc), "matched to a station": 0}
    cases = []
    for idx, num, dr, p, lat, lng, s in zip(acc.index, acc.num, acc.dir, acc["Abs PM"], acc.Latitude, acc.Longitude, acc.slot):
        c = by_road.get((num, dr))
        if c is None:
            continue
        d = np.abs(pm[c] - p); near = c[d.argmin()]
        if d.min() > 0.5 or hav(la[near], lo[near], lat, lng) > 3:
            continue
        log["matched to a station"] += 1
        local = isl[hav(ila, ilo, lat, lng) <= R_KM]
        quiet = lambda t, after: not ((local >= t - 12) & (local < t + after)).any()
        inside = lambda t: 24 <= t < steps - H - 1
        if not inside(s) or not quiet(s, 0):
            continue
        ctl = [s + WEEK * k for k in (-3, -2, -1, 1, 2, 3) if inside(s + WEEK * k) and quiet(s + WEEK * k, H + 1)]
        if ctl:
            cases.append((idx, near, s, c[d <= 1.0].tolist(), sorted(rng.permutation(ctl)[:4].tolist())))
    log["isolated with a control"] = len(cases)
    if len(cases) > max_cases:
        cases = [cases[i] for i in sorted(rng.choice(len(cases), max_cases, False))]
    log["used"] = len(cases)
    return cases, log


def one_case(job):
    kind, ci = job
    idx, near, s, close, ctl = G["cases"][ci]
    m, Z, P = G["m"], G["Z"], G["P"]
    U, V, km = G["E"][kind]
    r = G["inc"].loc[idx]
    keep = hav(m.Lat.values, m.Lng.values, r.Latitude, r.Longitude) <= R_KM; keep[near] = True
    e = np.flatnonzero(keep[U] & keep[V])
    _, lab = connected_components(sp.coo_matrix((np.ones(len(e)), (U[e], V[e])), shape=(len(m),) * 2), directed=False)
    nd = np.flatnonzero(lab == lab[near]); e = e[lab[U[e]] == lab[near]]
    if len(nd) < 5:
        return None
    mp = np.full(len(m), -1); mp[nd] = np.arange(len(nd))
    u, v, L, n = mp[U[e]], mp[V[e]], km[e], len(nd)
    keys = list(zip(np.minimum(u, v).tolist(), np.maximum(u, v).tolist()))
    truth = np.isin(U[e], close) | np.isin(V[e], close)
    rows, loc = [], None
    for wi, w in enumerate([s, *ctl]):
        sl = np.arange(w - PRE, w + H + 1); z = Z[sl][:, nd]; typ = P[sl][:, nd]
        cost = L * (typ[:, u] + typ[:, v]) / (z[:, u] + z[:, v]) / 1.609      # length x (usual speed / speed)
        prev, S, scores = None, [], []
        for q in range(PRE - 1, len(sl)):
            c = np.maximum(cost[q], CFG.min_cost)
            cur = T2.Snap(n, u, v, c, np.ones(len(e), bool), np.arange(n), 1e-6, CFG, True, None)
            if prev is not None:
                x, dE, dc, dn, _ = T2.scores(prev, cur, CFG)
                f = prev.F ^ cur.F; cert = np.array([k in f for k in keys], float)
                S.append([x[0], x[1], x[2], x[3], x[4], x[6], abs(c.mean() - prev.cost.mean()) / prev.cost.mean()])
                scores.append([cert * (1 + dc), dE, np.where(dc > 0, dn[u] + dn[v], 0), dc])
            prev = cur
        i = mp[near]; ratio = z[:, i] / typ[:, i]
        visible = bool((ratio[PRE:] < .7).any() and (ratio[:PRE] >= .7).all())
        rows.append((kind, ci, wi, n, len(e), len(e) - n + 1, visible, *np.max(S, 0)))
        if wi:
            continue
        M = np.max(scores, 0); k = int((M[0] > 0).sum()); nt = int(truth.sum())
        loc = dict(graph=kind, case=ci, day=int(s // 288) + 1, m=len(e), truth=nt, k=k, visible=visible, prec_random=nt / len(e))
        if k:
            miss = 1.0
            for name, sc in zip(LOCALIZERS, M):
                p = T2.topk(sc, k); loc[f"hit_{name}"] = float((p & truth).any()); loc[f"prec_{name}"] = (p & truth).sum() / max(p.sum(), 1)
            for j in range(k):
                miss *= max(len(e) - nt - j, 0) / (len(e) - j)
            loc["hit_random"] = 1 - miss
        # full chain, evaluated later with the calibrated lambda2 threshold
        for t, (x, sc) in enumerate(zip(S, scores)):
            loc[f"l2_{t}"] = x[1]; loc[f"cert_size_{t}"] = int((sc[0] > 0).sum())
            loc[f"cert_hit_{t}"] = float((truth & (sc[0] > 0)).any()); loc[f"top_edge_hit_{t}"] = float(truth[np.argmax(sc[3])])
    return rows, loc


def usual_speed(Z, year, month):
    """Median per station, day type and time of day (+-5 min), calibration month only."""
    t = pd.date_range(f"{year}-{month:02d}-01", periods=len(Z), freq="5min")
    we, q = np.asarray(t.weekday >= 5), np.asarray(t.hour * 12 + t.minute // 5)
    out = np.empty((2, 288, Z.shape[1]), np.float32)
    for w in (0, 1):
        for h in range(288):
            gap = np.abs(q - h); out[w, h] = np.nanmedian(Z[(we == w) & (np.minimum(gap, 288 - gap) <= 1)], 0)
    return np.where(np.isfinite(out), out, np.nanmedian(out, (0, 1))[None, None])


def expand(prof, steps, year, month):
    t = pd.date_range(f"{year}-{month:02d}-01", periods=steps, freq="5min")
    return prof[np.asarray(t.weekday >= 5).astype(int), np.asarray(t.hour * 12 + t.minute // 5)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("data", type=Path); ap.add_argument("v8", type=Path); ap.add_argument("out", type=Path)
    ap.add_argument("--pairs", required=True); ap.add_argument("--district", type=int)
    ap.add_argument("--cal-cases", type=int, default=200); ap.add_argument("--test-cases", type=int, default=300)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args(); a.out.mkdir(parents=True, exist_ok=True); warnings.simplefilter("ignore")
    nodes = np.load(a.data / "node_order.npy").astype(np.int64)
    meta = load_meta(a.data / "sensor_meta_feature.csv", a.district, nodes)
    cols = ["graph", "case", "window", "n", "edges", "cycles", "visible", *METH]
    incidents = {}
    for pair in a.pairs.split(","):
        year, months = pair.split(":"); year = int(year); cal, test = map(int, months.split("-"))
        rng = np.random.default_rng([20261228, year, cal])
        if year not in incidents:
            incidents[year] = load_incidents(a.data / f"incidents_y{year}.csv", year)
        Zs = {mo: load_month(a.v8, year, mo, meta.station_id) for mo in (cal, test)}
        ok = np.all([np.isfinite(z).mean(0) > .5 for z in Zs.values()], 0)
        m = meta[ok].reset_index(drop=True); Zs = {k: z[:, ok] for k, z in Zs.items()}
        E = {k: edges(m, k) for k in ("road", "knn")}; prof = usual_speed(Zs[cal], year, cal)
        info = dict(pair=pair, stations=len(m), edges={k: len(x[0]) for k, x in E.items()})
        for role, mo, limit in (("cal", cal, a.cal_cases), ("test", test, a.test_cases)):
            P = expand(prof, len(Zs[mo]), year, mo); Z = pd.DataFrame(Zs[mo]).ffill(limit=3).values; Z = np.where(np.isfinite(Z), Z, P)
            inc = incidents[year]; inc = inc[inc.month == mo].reset_index(drop=True)
            cases, info[role] = select_windows(m, inc, len(Z), rng, limit)
            G.update(m=m, Z=Z, P=P, E=E, inc=inc, cases=cases)
            with Pool(a.workers) as pool:
                res = [x for x in pool.imap(one_case, [(k, i) for k in E for i in range(len(cases))], 8) if x]
            W = pd.DataFrame([r for x in res for r in x[0]], columns=cols); L = pd.DataFrame([x[1] for x in res])
            tag = f"{year}_{cal:02d}_{test:02d}_{role}"
            for t in (W, L):
                t.insert(0, "role", role); t.insert(0, "pair", pair)
            W.to_csv(a.out / f"windows_{tag}.csv", index=False); L.to_csv(a.out / f"cases_{tag}.csv", index=False)
        json.dump(info, open(a.out / f"info_{year}_{cal:02d}_{test:02d}.json", "w"), indent=1, default=int)
        print(json.dumps(info, default=int), flush=True)


if __name__ == "__main__":
    main()
