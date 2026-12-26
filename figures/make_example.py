#!/usr/bin/env python3
"""Small example of the introduction: four sites, three cases. The forests and costs are computed, not typed.
usage: make_example.py <out dir> [en|fr] [name]"""
import sys
from pathlib import Path
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O = Path(sys.argv[1]); L = sys.argv[2] if len(sys.argv) > 2 else "en"; N = sys.argv[3] if len(sys.argv) > 3 else "example"
plt.rcParams.update({"font.size": 9, "text.color": "#191919", "pdf.fonttype": 42, "ps.fonttype": 42})
B, OR, G = "#257de0", "#f47230", "#9c9c9c"
P = {"A": (0, 1), "B": (1, 1), "C": (1, 0), "D": (0, 0)}
W = {"AB": 1, "BC": 2, "AC": 2.1, "CD": 3, "AD": 5}
def kruskal(w):
    r = {v: v for v in P}; F = set()
    for e in sorted(w, key=lambda e: (w[e], e)):
        a, b = r[e[0]], r[e[1]]
        if a != b: F.add(e); r = {v: a if x == b else x for v, x in r.items()}
    return F
tot = lambda w: round(sum(w[e] for e in kruskal(w)), 6)
cases = [(W, None), ({k: v for k, v in W.items() if k != "AC"}, "AC"), ({k: v for k, v in W.items() if k != "BC"}, "BC"), ({**W, "BC": 2.2}, None)]
f0 = kruskal(W)
assert f0 == {"AB", "BC", "CD"} and [tot(w) for w, _ in cases] == [6, 6, 6.1, 6.1]
assert kruskal(cases[1][0]) == f0 and kruskal(cases[2][0]) == kruskal(cases[3][0]) == {"AB", "AC", "CD"}
T = {"en": [("Before", "Backbone cost: {}"), ("Spare line AC fails", "Backbone unchanged: {}"), ("Backbone line BC fails", "BC out, AC in: {}"), ("BC drifts, no failure", "BC out, AC in: {}")],
     "fr": [("Avant", "Coût de l'ossature : {}"), ("AC en panne (réserve)", "Ossature inchangée : {}"), ("BC en panne (ossature)", "BC sort, AC entre : {}"), ("BC dérive, sans panne", "BC sort, AC entre : {}")]}[L]
num = lambda x: f"{x:g}".replace(".", "," if L == "fr" else ".")
OFF = {"AB": (.5, 1.10), "BC": (1.11, .5), "CD": (.5, -.10), "AD": (-.11, .5), "AC": (.36, .42)}
f, A = plt.subplots(1, 4, figsize=(7.4, 2.15))
for a, (w, dead), (t, s), l in zip(A, cases, T, "abcd"):
    F = kruskal(w)
    for e in W:
        (x, y), (u, v) = P[e[0]], P[e[1]]
        if e == dead:
            a.plot([x, u], [y, v], color=OR, lw=1.6, ls=(0, (2, 2)), zorder=1); a.plot((x + u) / 2, (y + v) / 2, marker="x", color=OR, ms=9, mew=2.4, zorder=3); continue
        a.plot([x, u], [y, v], color=B if e in F else G, lw=4 if e in F else 1.1, solid_capstyle="round", zorder=1)
        ch = w[e] != W[e]; a.text(*OFF[e], num(w[e]), ha="center", va="center", fontsize=9, color="#c14d10" if ch else "#191919", fontweight="bold" if ch else "normal", zorder=2)
    for v, (x, y) in P.items(): a.plot(x, y, "o", ms=15, mfc="white", mec="#191919", mew=1, zorder=4); a.text(x, y - .01, v, ha="center", va="center", zorder=5)
    a.set_title(f"({l}) {t}", fontsize=8.5); a.text(.5, -.36, s.format(num(tot(w))), ha="center", va="center", fontsize=8.5)
    a.set_xlim(-.25, 1.25); a.set_ylim(-.46, 1.2); a.set_aspect("equal"); a.axis("off")
f.tight_layout(w_pad=1.2)
f.savefig(O / f"{N}.pdf", bbox_inches="tight"); f.savefig(O / f"{N}.png", dpi=200, bbox_inches="tight")
if N.startswith("Fig"):
    f.savefig(O / f"{N}.tif", dpi=300, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
