#!/usr/bin/env python3
"""Published differences of DeltaCon0 (Koutra et al., SDM 2013, tables 4-6) against (i) the formula printed in the article, eps = 1/(1+dmax), as in
our two_stage.py, and (ii) the coefficients of the authors' Matlab code (convergence bound, 7 terms, factor 0.01). usage: deltacon_formula.py <out csv>
Graphs of their figure 2. When the removed edge changes the value, the range over all ordinary edges is given."""
import sys, itertools, numpy as np, pandas as pd
def adj(n, E): A = np.zeros((n, n)); [A.__setitem__((a, b), 1) or A.__setitem__((b, a), 1) for a, b in E]; return A
def cut(A, *E): A = A.copy(); [A.__setitem__((a, b), 0) or A.__setitem__((b, a), 0) for a, b in E]; return A
def wt(A, e, w): A = A.copy(); A[e] = A[e[::-1]] = w; return A
def formula(A): d = A.sum(1); e = 1 / (1 + d.max()); return np.linalg.inv(np.eye(len(A)) + e * e * np.diag(d) - e * A)
def code(A):
    d = A.sum(1); c1 = 2 + d.sum(); c2 = (d ** 2).sum() - 1; h = np.sqrt((-c1 + np.sqrt(c1 ** 2 + 4 * c2)) / (8 * c2)); M = (2 * h * A - 4 * h * h * np.diag(d)) / (1 - 4 * h * h); I = P = np.eye(len(A))
    for _ in range(6): P = P @ M; I = I + P
    return .01 * I
def sim(f, A, B): return 1 / (1 + np.linalg.norm(np.sqrt(f(A).clip(0)) - np.sqrt(f(B).clip(0))))
K = lambda o: list(itertools.combinations(range(o, o + 5), 2)); wh = lambda o: [(o + i, o + (i + 1) % 5) for i in range(5)] + [(o + 5, o + i) for i in range(5)]; P = lambda a, b: [(i, i + 1) for i in range(a, b)]
def edges(A): return [tuple(e) for e in np.argwhere(np.triu(A))]
def rng(f, A, br, k=1): x = [sim(f, A, cut(A, *e)) - sim(f, A, cut(A, *br)) for e in itertools.combinations([e for e in edges(A) if e not in br and e not in ((1, 10), (4, 7))], k)]; return min(x), max(x)
B, L, H = adj(10, K(0) + K(5) + [(0, 5)]), adj(10, K(0) + [(0, 5)] + P(5, 9)), adj(12, wh(0) + wh(6) + [(1, 10), (4, 7)]); m, mm, w5, w2 = cut(B, (8, 9)), cut(B, (0, 5)), wt(B, (0, 5), 5), wt(B, (0, 5), 2); R = []
def add(t, nm, pub, g): a, b = g(formula), g(code); R.append((t, nm, pub, *(round(float(x), 5) for x in (*np.broadcast_to(a, 2), *np.broadcast_to(b, 2)))))
add("P1", "B10 mB10 mmB10", .07, lambda f: rng(f, B, [(0, 5)])); add("P1", "L10 mL10 mmL10", .04, lambda f: rng(f, L, [(0, 5)])); add("P1", "WhB mWhB mmWhB", .03, lambda f: rng(f, H, [(1, 10)])); add("P1", "WhB m2WhB mm2WhB", .07, lambda f: rng(f, H, [(1, 10), (4, 7)], 2))
for nm, p, a, b, c, d in (("B mB B w5B", .09, B, m, B, w5), ("mmB B mmB w5B", .10, mm, B, mm, w5), ("B mB w5B w2B", .06, B, m, w5, w2), ("w5B w2B w5B mmB", .10, w5, w2, w5, mm), ("w5B w2B w5B B", .03, w5, w2, w5, B)): add("P2", nm, p, lambda f: sim(f, a, b) - sim(f, c, d))
for n, ps in ((5, (.03, .03, .003)), (100, (.03, 1e-4, .05))):
    G = [adj(n, itertools.combinations(range(n), 2)), adj(n, P(0, n - 1) + [(0, n - 1)]), adj(n, P(0, n - 1)), adj(n, [(0, i) for i in range(1, n)])]; one = [cut(g, edges(g)[len(edges(g)) // 2]) for g in G]
    for i, p in enumerate(ps): add("P3", f"{'KCP'[i]}{n} vs {'CPS'[i]}{n}, one edge", p, lambda f: sim(f, G[i], one[i]) - sim(f, G[i + 1], one[i + 1]))
D = pd.DataFrame(R, columns="property graphs published formula_min formula_max authors_code_min authors_code_max".split()); D.to_csv(sys.argv[1], index=False); print(D.to_string())
for k in ("formula", "authors_code"): print(k, "published value within the range, to its rounding:", sum(lo - .0051 <= p <= hi + .0051 if p >= .01 else lo - .0006 <= p <= hi + .0006 for p, lo, hi in zip(D.published, D[k + "_min"], D[k + "_max"])), "of", len(D))
