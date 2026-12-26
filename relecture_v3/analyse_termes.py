#!/usr/bin/env python3
"""TPR@10 a fausses alarmes egales (seuil par famille, comme robustesse/code/roc.py). usage: analyse_termes.py f.npz [...]"""
import sys, numpy as np
from scipy.stats import binomtest
rng = np.random.default_rng(1); N = ['d_H', 'd_W', 'score 0.7/0.3', 'cout total']
for path in sys.argv[1:]:
    z = np.load(path); s, tp, ts, S = z['s'], z['tp'], z['ts'], z['S']; ev = np.flatnonzero(ts > 0); print('##', path)
    free = {t: np.concatenate([S[i, 60:(ts[i] if ts[i] > 0 else 601)] for i in np.flatnonzero(tp == t)]) for t in np.unique(tp)}
    M = np.array([np.nanmax(S[i, ts[i]:ts[i] + 11], 0) for i in ev]); ec = M[:, 4] > 0
    for far in (.02, .1, .5, 2):
        H = {}
        for j, n in enumerate(N):
            th = {t: np.quantile(f[:, j], 1 - far / 100, method='higher') for t, f in free.items()}
            H[n] = M[:, j] > np.array([th[t] for t in tp[ev]]); H[n + ' | aretes'] = H[n] | ec
        for n, h in H.items():
            b = h[rng.integers(0, len(h), (2000, len(h)))].mean(1); print(far, f'{n:24s} {h.mean():.3f} [{np.quantile(b, .025):.3f}, {np.quantile(b, .975):.3f}]', ' '.join(f'{k[:12]}={h[s[ev] == k].mean():.3f}' for k in np.unique(s[ev])))
        for a, b in (('d_W', 'd_H'), ('d_W', 'score 0.7/0.3'), ('d_W', 'cout total'), ('d_W | aretes', 'cout total | aretes'), ('d_W | aretes', 'score 0.7/0.3 | aretes')):
            x, y = int((H[a] & ~H[b]).sum()), int((H[b] & ~H[a]).sum()); print(f'   McNemar {a} vs {b}: {x}/{y} p={binomtest(x, x + y).pvalue if x + y else 1:.2g}')
