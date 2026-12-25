#!/usr/bin/env python3
"""Case-control test on XTraffic/TraffiDent. See PROTOCOLE.md.
usage: real_test.py <data dir> <compact dir> <out dir> [--max-cases 600]
Calibration on the 12 filled days of 2022, evaluation on those of 2024 (PROTOCOLE.md, amendment 1)."""
import os
for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"): os.environ.setdefault(k, "1")
import sys, json, argparse
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
sys.path.insert(0, os.environ.get("TWO_STAGE", str(Path(__file__).resolve().parents[2] / "test_lambda2_msf/code")))
import two_stage as T2
CFG = T2.load_cfg(Path(T2.__file__).with_name("cfg.json"))
R_KM, H, PRE = 5.0, 6, 3
METH = ["MSF score", "lambda2 | EdgeCount", "EdgeCount", "CAD", "DeltaCon", "EdgeDiff", "MeanCost"]

def hav(a, b, c, d):
    a, b, c, d = map(np.radians, (a, b, c, d))
    return 12742 * np.arcsin(np.sqrt(np.sin((c - a) / 2) ** 2 + np.cos(a) * np.cos(c) * np.sin((d - b) / 2) ** 2))

def read_any(p):
    d = pd.read_csv(p, sep=None, engine="python") if p.stat().st_size < 5e6 else pd.read_csv(p, sep="\t", low_memory=False)
    return d if d.shape[1] > 3 else pd.read_csv(p, low_memory=False)

def norm_dir(fwy, d):
    f = str(fwy); num = "".join(c for c in f.split("-")[0] if c.isdigit())
    x = str(d).strip().upper()[:1] if pd.notna(d) else ""
    if x not in "NSEW" or not x: x = f.split("-")[1][:1].upper() if "-" in f else ""
    return num, x

def load_meta(p, district, nodes):
    m = read_any(p); m.columns = [c.strip() for c in m.columns]
    m = m[m.station_id.isin(nodes) & ((m.District == district) if district else True) & m.Type.eq("Mainline")].copy()
    k = [norm_dir(f, d) for f, d in zip(m.Fwy, m.get("Direction", pd.Series(index=m.index, dtype=object)))]
    m["num"], m["dir"] = [x[0] for x in k], [x[1] for x in k]
    for c in ("Lat", "Lng", "Abs PM"): m[c] = pd.to_numeric(m[c], errors="coerce")
    m = m.dropna(subset=["Lat", "Lng", "Abs PM"]).drop_duplicates("station_id")
    return m[(m.num != "") & (m.dir != "")].reset_index(drop=True)

def edges(m, kind):
    la, lo, pm = m.Lat.values, m.Lng.values, m["Abs PM"].values; num, dr = m.num.values, m.dir.values; E = {}
    def add(i, j, km): E[min(i, j), max(i, j)] = max(km, 0.05)
    D = hav(la[:, None], lo[:, None], la[None], lo[None])
    if kind == "road":
        for _, g in m.groupby(["num", "dir"]):
            o = g.sort_values("Abs PM").index.values
            for a, b in zip(o[:-1], o[1:]):
                if pm[b] - pm[a] <= 5: add(a, b, max((pm[b] - pm[a]) * 1.609, D[a, b]))
        for q in sorted(set(num)):
            j = np.flatnonzero(num == q); b = j[D[:, j].argmin(1)]
            for i in np.flatnonzero((num != q) & (D[np.arange(len(m)), b] <= 1.0)): add(int(i), int(b[i]), D[i, b[i]])
    else:
        for i in range(len(m)):
            d = D[i].copy(); d[i] = np.inf; d[(num == num[i]) & (dr != dr[i])] = np.inf
            for j in np.argpartition(d, 6)[:6]:
                if d[j] <= 10: add(i, j, d[j])
    k = np.array(sorted(E)); return k[:, 0], k[:, 1], np.array([E[tuple(x)] for x in k.tolist()])

def day_kind(y, d):
    t = pd.Timestamp(y, d, d); return int(t.dayofweek >= 5 or d in (1, 11))

def load_year(p, y, cols):
    """12 filled days (day d of month d): array (12*288, stations), slot = (d-1)*288 + 5-min index."""
    out = np.full((12 * 288, len(cols)), np.nan, np.float32)
    for d in range(1, 13):
        z = np.load(p / f"{y}_{d:02d}.npz"); assert (z["steps"] == (d - 1) * 288 + np.arange(288)).all()
        out[(d - 1) * 288:d * 288] = z["X"][:, cols, 2]
    out[~(out > 0)] = np.nan; return np.clip(out, 3, 85, out=out)

def load_inc(p, y):
    d = read_any(p); d.columns = [c.strip() for c in d.columns]
    d["dt"] = pd.to_datetime(d["dt"], errors="coerce", format="%m/%d/%Y %H:%M:%S"); d = d[(d.dt.dt.year == y) & (d.dt.dt.month == d.dt.dt.day)].copy()
    for c in ("Latitude", "Longitude", "Abs PM", "duration"): d[c] = pd.to_numeric(d[c], errors="coerce")
    k = [norm_dir(str(f).replace(".0", ""), x) for f, x in zip(d.Fwy, d.Freeway_direction)]
    d["num"], d["dir"] = [x[0] for x in k], [x[1] for x in k]
    d["slot"] = ((d.dt.dt.day - 1) * 288 + (d.dt.dt.hour * 60 + d.dt.dt.minute) // 5).astype(int)
    d["is_acc"] = d.Type.isin(["UnknInj", "NoInj", "1141"])
    return d.dropna(subset=["Latitude", "Longitude"]).reset_index(drop=True)

def windows(m, inc, rng, max_cases, y):
    la, lo, pm = m.Lat.values, m.Lng.values, m["Abs PM"].values; cases = []; log = {}
    acc = inc[inc.is_acc & (inc.duration >= 30) & inc["Abs PM"].notna()]; log["accidents >= 30 min"] = len(acc)
    ila, ilo, isl = inc.Latitude.values, inc.Longitude.values, inc.slot.values
    nm = 0
    for r in acc.itertuples():
        c = np.flatnonzero((m.num.values == r.num) & (m.dir.values == r.dir))
        if not len(c): continue
        d = np.abs(pm[c] - acc.at[r.Index, "Abs PM"])
        if d.min() > 0.5 or hav(la[c[d.argmin()]], lo[c[d.argmin()]], r.Latitude, r.Longitude) > 3: continue
        nm += 1; near = c[d.argmin()]; s = r.slot
        loc = hav(ila, ilo, r.Latitude, r.Longitude) <= R_KM
        def quiet(s, after): x = isl[loc]; return not ((x >= s - 12) & (x < s + after)).any()
        q = s % 288; d0 = s // 288 + 1
        if q < 24 or q + H + 1 >= 288 or not quiet(s, 0): continue
        ctl = [(k - 1) * 288 + q for k in range(1, 13) if k != d0 and day_kind(y, k) == day_kind(y, d0) and quiet((k - 1) * 288 + q, H + 1)]
        if ctl: cases.append((r.Index, near, s, c[d <= 1.0].tolist(), sorted(rng.permutation(ctl)[:4].tolist())))
    log["matched to a station"] = nm; log["isolated with a control"] = len(cases)
    if len(cases) > max_cases: cases = [cases[i] for i in sorted(rng.choice(len(cases), max_cases, False))]
    log["used"] = len(cases); return cases, log

G = {}
def one(job):
    kind, ci = job; idx, near, s, close, ctl = G["cases"][ci]; m, Z, P = G["m"], G["Z"], G["P"]; U, V, km = G["E"][kind]
    r = G["inc"].loc[idx]; keep = hav(m.Lat.values, m.Lng.values, r.Latitude, r.Longitude) <= R_KM; keep[near] = True
    e = np.flatnonzero(keep[U] & keep[V]); nc, lab = connected_components(sp.coo_matrix((np.ones(len(e)), (U[e], V[e])), shape=(len(m),) * 2), directed=False)
    nd = np.flatnonzero(lab == lab[near]); e = e[lab[U[e]] == lab[near]]
    if len(nd) < 5: return None
    mp = np.full(len(m), -1); mp[nd] = np.arange(len(nd)); u, v, L = mp[U[e]], mp[V[e]], km[e]; n = len(nd)
    truth = np.isin(U[e], close) | np.isin(V[e], close); rows, loc = [], []
    for wi, w in enumerate([s, *ctl]):
        sl = np.arange(w - PRE, w + H + 1); z = Z[sl][:, nd]; typ = P[sl][:, nd]
        cost = L * 60 / (0.5 * (z[:, u] + z[:, v]) * 1.609 * (60 / (0.5 * (typ[:, u] + typ[:, v]))))
        prev = None; S = []; Ed = []
        for q in range(PRE - 1, len(sl)):
            c = np.maximum(cost[q], CFG.min_cost); eps0 = 1e-6  # fixed-eps variant is not reported
            cur = T2.Snap(n, u, v, c, np.ones(len(e), bool), np.arange(n), eps0, CFG, True, None)
            if prev is not None:
                x, dE, dc, dn, _ = T2.scores(prev, cur, CFG); ce = np.zeros(len(e)); f = prev.F ^ cur.F
                if f: ce[[k for k, a in enumerate(zip(np.minimum(u, v).tolist(), np.maximum(u, v).tolist())) if a in f]] = 1
                S.append([x[0], x[1], x[2], x[3], x[4], x[6], abs(c.mean() - prev.cost.mean()) / prev.cost.mean()])
                Ed.append([ce * (1 + dc), dE, np.where(dc > 0, dn[u] + dn[v], 0), dc])
            prev = cur
        i = mp[near]; ratio = z[:, i] / typ[:, i]; vis = bool((ratio[PRE:] < .7).any() and (ratio[:PRE] >= .7).all())
        rows.append((kind, ci, wi, n, len(e), len(e) - n + 1, vis, *np.max(S, 0)))
        if wi == 0:
            M = np.max(Ed, 0); k = int((M[0] > 0).sum())
            o = dict(kind=kind, case=ci, m=len(e), truth=int(truth.sum()), k=k, visible=vis)
            if k:
                for nme, sc in zip(("MSF", "CAD", "DeltaCon", "EdgeDiff"), M):
                    p = T2.topk(sc, k); o[f"hit_{nme}"] = float((p & truth).any()); o[f"prec_{nme}"] = (p & truth).sum() / max(p.sum(), 1)
                q0 = 1.0
                for j in range(k): q0 *= max(len(e) - truth.sum() - j, 0) / (len(e) - j)
                o["hit_random"] = 1 - q0; o["prec_random"] = truth.mean()
            loc.append(o)
    return rows, loc

COL = ["graph", "case", "window", "n", "edges", "cycles", "visible", *METH]
def auc(x, y): return ((x[:, None] > y[None]).mean() + .5 * (x[:, None] == y[None]).mean())
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("data"); ap.add_argument("compact"); ap.add_argument("out"); ap.add_argument("--max-cases", type=int, default=600)
    a = ap.parse_args(); a.cal, a.test = 2022, 2024
    import warnings; warnings.simplefilter("ignore")
    D, O = Path(a.data), Path(a.out); O.mkdir(parents=True, exist_ok=True); rng = np.random.default_rng(20261222)
    nodes = np.load(D / "node_order.npy").astype(np.int64); m = load_meta(D / "sensor_meta_feature.csv", None, nodes); col = {x: i for i, x in enumerate(nodes)}
    Zs = {y: load_year(Path(a.compact), y, [col[x] for x in m.station_id]) for y in (a.cal, a.test)}
    ok = np.all([np.isfinite(z).mean(0) > .5 for z in Zs.values()], 0); m = m[ok].reset_index(drop=True); Zs = {k: x[:, ok] for k, x in Zs.items()}
    prof = np.empty((2, 288, len(m)), np.float32); C = Zs[a.cal].reshape(12, 288, -1); kd = np.array([day_kind(a.cal, d) for d in range(1, 13)])
    for w in (0, 1):
        for q in range(288): prof[w, q] = np.nanmedian(C[kd == w][:, [(q + j) % 288 for j in (-2, -1, 0, 1, 2)]].reshape(-1, len(m)), 0)
    prof = np.where(np.isfinite(prof), prof, np.nanmedian(prof, (0, 1))[None, None]); info = dict(stations=len(m)); W, L = [], []
    E = {k: edges(m, k) for k in ("road", "knn")}; info["edges"] = {k: len(x[0]) for k, x in E.items()}
    for mo in (a.cal, a.test):
        P = np.concatenate([prof[day_kind(mo, d)] for d in range(1, 13)])
        Z = np.concatenate([pd.DataFrame(x).ffill(limit=3).values for x in Zs[mo].reshape(12, 288, -1)]); Z = np.where(np.isfinite(Z), Z, P)
        inc = load_inc(D / f"incidents_y{mo}.csv", mo); info[f"types_{mo}"] = inc.Type.value_counts().to_dict()
        cases, log = windows(m, inc, rng, a.max_cases, mo); info[f"cases_{mo}"] = log; print(mo, log, flush=True)
        G.update(m=m, Z=Z, P=P, E=E, inc=inc, cases=cases)
        with Pool(4) as pool: res = [x for x in pool.imap(one, [(k, i) for k in E for i in range(len(cases))], 8) if x]
        d = pd.DataFrame([r for x in res for r in x[0]], columns=COL); d["month"] = mo; W.append(d)
        l = pd.DataFrame([r for x in res for r in x[1]]); l["month"] = mo; L.append(l)
    W, L = pd.concat(W), pd.concat(L); W.to_csv(O / "windows.csv", index=False); L.to_csv(O / "localization_cases.csv", index=False)
    T, Q = [], []
    for g in E:
        c, t = W[(W.graph == g) & (W.month == a.cal)], W[(W.graph == g) & (W.month == a.test)]
        for sub in ("all", "visible"):
            vis = set(t[(t.window == 0) & t.visible].case); tt = t if sub == "all" else t[t.case.isin(vis)]
            ids = tt.case.unique()
            for me in METH:
                th = np.quantile(c[c.window > 0][me], .95); A = {i: x[me].values for i, x in tt.groupby("case")}
                def f(I): x = np.array([A[i][0] for i in I]); y = np.concatenate([A[i][1:] for i in I]); return auc(x, y), (x > th).mean(), (y > th).mean()
                b = np.array([f(rng.choice(ids, len(ids))) for _ in range(300)]); q = np.quantile(b, [.025, .975], 0); z = f(ids)
                T.append(dict(graph=g, subset=sub, method=me, cases=len(ids), controls=int((tt.window > 0).sum()), AUC=z[0], AUC_lo=q[0, 0], AUC_hi=q[1, 0], TPR=z[1], TPR_lo=q[0, 1], TPR_hi=q[1, 1], FPR=z[2], threshold=th))
            l = L[(L.graph if "graph" in L else L.kind) == g]; l = l[l.month == a.test]; l = l if sub == "all" else l[l.visible]; x = l[l.k > 0]
            for me in ("MSF", "CAD", "DeltaCon", "EdgeDiff", "random"):
                h, p = x[f"hit_{me}"].values, x[f"prec_{me}"].values
                bb = np.array([(h[i].mean(), p[i].mean()) for i in (rng.integers(len(h), size=len(h)) for _ in range(1000))]) if len(h) else np.full((1, 2), np.nan)
                q = np.quantile(bb, [.025, .975], 0); Q.append(dict(graph=g, subset=sub, method=me, cases=len(l), non_empty_certificate=len(x), median_k=x.k.median(), hit=h.mean() if len(h) else np.nan, hit_lo=q[0, 0], hit_hi=q[1, 0], precision=p.mean() if len(p) else np.nan, prec_lo=q[0, 1], prec_hi=q[1, 1]))
    T, Q = pd.DataFrame(T), pd.DataFrame(Q); T.to_csv(O / "detection.csv", index=False); Q.to_csv(O / "localization.csv", index=False)
    info["median_subgraph"] = W[W.window == 0].groupby("graph")[["n", "edges", "cycles"]].median().to_dict(); json.dump(info, open(O / "info.json", "w"), indent=1, default=int)
    pd.set_option("display.width", 220); print(T.round(3).to_string()); print(Q.round(3).to_string()); print(json.dumps(info, default=int))
if __name__ == "__main__": main()
