"""Shared definitions."""
import numpy as np
WU, H = 60, 10
D = {"MSF score": ["MSFscore"], "lambda2": ["Lambda2"], "EdgeCount": ["EdgeCount"], "lambda2|EdgeCount": ["Lambda2", "EdgeCount"],
     "MSF score|EdgeCount": ["MSFscore", "EdgeCount"], "CAD": ["CAD"], "DeltaCon": ["DeltaCon"], "DeltaCon (fixed eps)": ["DeltaConFixEps"], "EdgeDiff (control)": ["EdgeDiff"]}
rng = np.random.default_rng(20261222)
def ci(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if not len(x): return np.nan, np.nan, np.nan, 0
    b = x[rng.integers(len(x), size=(2000, len(x)))].mean(1); return x.mean(), *np.quantile(b, [.025, .975]), len(x)
def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); a = np.maximum.accumulate(p[o] * np.arange(len(p), 0, -1)).clip(max=1); r = np.empty(len(p)); r[o] = a; return r

