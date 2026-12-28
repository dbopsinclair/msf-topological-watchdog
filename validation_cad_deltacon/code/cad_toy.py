#!/usr/bin/env python3
"""Toy example of the CAD article (Figure 1, Tables 1 and 2). The text gives no edge weight; "the edge weight is
indicated by the width of the lines". The widths are read in the vector figure of the PDF: they are the multiples 1 to 7 of one unit.
usage: cad_toy.py <SIGMOD14_cad.pdf>   (needs pymupdf; two_stage.py and its two companions in the same folder)"""
import sys, numpy as np, pymupdf, two_stage as T
C = dict(b1=(108.5, 103.6), b2=(138, 110.5), b3=(120.3, 135), b4=(92.5, 129.3), b5=(103, 165.3), b6=(131.2, 156.8), b7=(155.2, 137.5), b8=(161.8, 171.6),
         r1=(236.9, 81.3), r2=(218.3, 98), r3=(205.6, 118), r4=(258.8, 98), r5=(236.8, 116.5), r6=(264.6, 121.6), r7=(220.4, 142.2), r8=(253.5, 135), r9=(270.4, 142.2))
names = list(C); XY = np.array(list(C.values())); W = [{}, {}]
for q in pymupdf.open(sys.argv[1])[2].get_drawings():
    if q["type"] != "s" or (len(q["items"]) == 4 and abs(q["rect"].width - 10.9) < .6 and abs(q["rect"].height - 10.9) < .6): continue
    a, b = q["items"][0][1], q["items"][-1][-1]; side = int(a.x > 300); e = []
    for p in (a, b): d = np.hypot(*(XY - [p.x - 249.1 * side, p.y]).T); assert d.min() < 8, (p, d.min()); e.append(int(d.argmin()))
    W[side][min(e), max(e)] = q["width"] / .36591
print("unit widths:", sorted({round(x, 2) for w in W for x in w.values()})); print("edges t, t+1:", len(W[0]), len(W[1]))
E = sorted(set(W[0]) | set(W[1])); U, V = np.array(E).T; n = 17; cfg = T.load_cfg("cfg.json")
print("weights:", {f"{names[a]}-{names[b]}": (round(W[0].get((a, b), 0)), round(W[1].get((a, b), 0))) for a, b in E})
S = []
for w in W:
    al = np.array([e in w for e in E]); x = np.array([round(w.get(e, 1)) for e in E], float); S.append(T.Snap(n, U, V, 1 / x - cfg.eps, al, np.arange(n), .05, cfg, True))
dE = T.scores(*S, cfg)[1]; res = np.abs(S[1].a - S[0].a) * np.abs(S[1].c / S[1].vol - S[0].c / S[0].vol); print("volumes", S[0].vol, S[1].vol)
P = {"b1-r1": 10.6, "b4-b5": 9.56, "r7-r8": 8.99, "b1-b3": .1, "b2-b7": .22}
i = {f"{names[a]}-{names[b]}": k for k, (a, b) in enumerate(E)}; k = [i[p] for p in P]; pub = np.array(list(P.values()))
for lab, x in (("CAD, commute time", dE), ("CAD, resistance only", res)): r = x[k]; print(lab, dict(zip(P, r.round(3))), "| ratio to published", (r / pub).round(3), "| nonzero elsewhere", int((np.delete(x, k) > 1e-9).sum()))
