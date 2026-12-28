#!/usr/bin/env python3
"""Rankings of culprit edges and nodes: Table VII and Figures 5-6 of the DeltaCon article (Koutra et al., TKDD 2016), which reports
DeltaCon-Attr and the CAD of its authors on the same small graphs. usage: attribution_table7.py <out csv>
Order in a list: decreasing score; '=' joins ties. Rows whose changed edge is not drawn (P100-mP100) or with one trivial tie are left out."""
import sys, itertools, numpy as np, pandas as pd
import two_stage as T, variants as X
cfg = T.load_cfg("cfg.json")
cl = lambda a, b: {e: 1. for e in itertools.combinations(range(a, b + 1), 2)}; pa = lambda a, b: {(i, i + 1): 1. for i in range(a, b)}; star = lambda n: {(1, i): 1. for i in range(2, n + 1)}
def ch(G, rm=(), **w): H = {e: x for e, x in G.items() if e not in rm}; H.update({tuple(map(int, k[1:].split("_"))): float(v) for k, v in w.items()}); return H
K5, K, S5, S = cl(1, 5), cl(1, 100), star(5), star(100); B = {**cl(1, 5), **cl(6, 10), (5, 6): 1.}; L = {**cl(1, 5), **pa(5, 10)}; BB = {**cl(1, 100), **cl(101, 200), (100, 101): 1.}
Cu = {(1, 2): 1., (2, 3): 1., (3, 4): 1., (4, 5): 1., (1, 5): 1., (5, 6): 10., (4, 7): 20., **cl(6, 10), **pa(11, 14), (10, 11): 1., (8, 15): 1., **pa(15, 18)}
m10 = [(80, i) for i in range(82, 93, 2)] + [(30, 50), (30, 60), (30, 70), (1, 4)]
# name, n, A, B, published CAD edges, CAD nodes, DeltaCon-Attr edges, DeltaCon-Attr nodes ("" = not given explicitly)
R = [("K5-m2K5", 5, K5, ch(K5, [(3, 4), (3, 5)]), "3-4=3-5", "3,4=5", "3-4=3-5", "3,4=5"),
     ("B10-mB10+mmB10", 10, B, ch(B, [(5, 6), (6, 7)]), "5-6,6-7", "6,5,7", "5-6,6-7", "6,5,7"),
     ("L10-mL10+mmL10", 10, L, ch(L, [(4, 5), (5, 6)]), "5-6,4-5", "5,6,4", "5-6,4-5", "6,5,4"),
     ("S5-mS5", 5, S5, ch(S5, [(1, 5)]), "1-5", "1=5", "1-5", "5,1"),
     ("mK100-w5K100", 100, ch(K, [(3, 4)]), ch(K, e6_9=5), "6-9,3-4", "6=9,3=4", "6-9,3-4", "6=9,3=4"),
     ("K100-m3K100", 100, K, ch(K, [(4, 5), (7, 80), (7, 81)]), "7-80=7-81,4-5", "7,80=81,4=5", "7-80=7-81,4-5", "7,80=81,4=5"),
     ("K100-m10K100", 100, K, ch(K, m10), "first: 80-*", "80,30,then 80's partners", "", "80,30,then 80's partners"),
     ("w2P100-w5P100", 100, ch(pa(1, 100), e3_4=2), ch(pa(1, 100), e6_7=5), "6-7,3-4", "6=7,3=4", "6-7,3-4", "6/7 then 3/4"),
     ("w20B200-m3B200", 200, ch(BB, e100_101=20), ch(BB, [(2, 4), (100, 101), (101, 150)]), "100-101,101-150,2-4", "101,100,150,2=4", "100-101,101-150,2-4", "101,100,150,2=4"),
     ("S100-m3S100", 100, S, ch(S, [(1, 4), (1, 67), (1, 81)]), "1-4=1-67=1-81", "1,4=67=81", "1-4=1-67=1-81", "4=67=81,1"),
     ("wS100-m3S100", 100, ch(S, e1_81=5), ch(S, [(1, 4), (1, 67), (1, 81)]), "1-4=1-67,1-81", "1,4=67,81", "1-81,1-4=1-67", "81,4=67,1"),
     ("Custom18-m2Custom18", 18, Cu, ch(Cu, [(10, 11), (17, 18)]), "17-18,10-11", "18,17,10,11", "10-11,17-18", "11,10,18,17"),
     ("Custom18-m2Custom18b", 18, Cu, ch(Cu, [(5, 6), (17, 18)]), "5-6,17-18", "5=6,17=18", "5-6,17-18", "5,6,18,17")]
def series(A):                                                             # inverse of the authors' code: 7 terms of the power series
    d = A.sum(1); c1 = 2 + d.sum(); c2 = (d ** 2).sum() - 1; h = np.sqrt((-c1 + np.sqrt(c1 ** 2 + 4 * c2)) / (8 * c2)); M = (2 * h * A - 4 * h * h * np.diag(d)) / (1 - 4 * h * h); I = P = np.eye(len(A))
    for _ in range(6): P = P @ M; I = I + P
    return np.sqrt(I.clip(0))
X.fabp_bound = series
def order(s):                                                              # s: {label: score}
    o = sorted(s, key=lambda k: -s[k]); out = o[0] if o else ""; top = max(s.values())
    for a, b in zip(o, o[1:]): out += ("=" if abs(s[a] - s[b]) <= 1e-7 * top else ",") + b
    return ",".join("=".join(sorted(g.split("="), key=lambda x: [int(q) for q in x.split("-")])) for g in out.split(","))
rows = []
for nm, n, A, Bg, ce, cn, de, dn in R:
    E = sorted(set(A) | set(Bg)); U, V = np.array(E).T - 1; sn = [(np.array([1 / G.get(e, 1.) - cfg.eps for e in E]), np.array([e in G for e in E])) for G in (A, Bg)]
    s1, s2 = [T.Snap(n, U, V, c, a, np.arange(n), .01, cfg, True) for c, a in sn]; _, dE, dc, w, _ = T.scores(s1, s2, cfg); _, e, wb = X.scores(*[X.Snap(n, U, V, c, a, cfg.eps) for c, a in sn])
    k = np.flatnonzero(np.abs(s1.a - s2.a) > 1e-6); lab = [f"{E[i][0]}-{E[i][1]}" for i in k]; tn = sorted({x for i in k for x in E[i]})
    def lists(x): N = np.bincount(np.r_[U, V], np.r_[x, x], n); return order(dict(zip(lab, x[k]))), order({str(v): N[v - 1] for v in tn})
    at = lambda q: (order(dict(zip(lab, (q[U] + q[V])[k]))), order({str(v): q[v - 1] for v in tn}))
    for m, (oe, on), pe, pn in (("CAD (article v6)", lists(dE), ce, cn), ("CADwalk", lists(e[1]), ce, cn), ("CADres", lists(e[2]), ce, cn), ("DeltaCon-Attr (article v6)", at(w), de, dn), ("DeltaCon-Attr, bound h", at(wb), de, dn)):
        rows.append((nm, m, pe, oe, pn, on, pe == oe, pn == on))
D = pd.DataFrame(rows, columns="comparison method published_edges our_edges published_nodes our_nodes edges_identical nodes_identical".split()); D.to_csv(sys.argv[1], index=False)
pd.set_option("display.width", 250, "display.max_colwidth", 60)
for m, g in D.groupby("method", sort=False): print("\n" + m, "edges", g.edges_identical.sum(), "nodes", g.nodes_identical.sum(), "of", len(g)); print(g[~(g.edges_identical & g.nodes_identical)].drop(columns=["method"]).to_string(index=False))
