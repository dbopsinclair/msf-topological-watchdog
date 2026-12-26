#!/usr/bin/env python3
"""Event-free streams used only to set thresholds. usage: calibration.py <out.npz> [streams per family]
Needs two_stage.py, score_terms.py, experiments_watchdog_revised.py and cfg.json in the same folder. The two modules draw the same random numbers."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys, numpy as np
from multiprocessing import Pool
import two_stage as T, score_terms as Q
cfg = T.load_cfg("cfg.json")
def run(j):
    tp, r, seed = j; a = T.run(("virtual_drift", tp, seed, cfg, None, r))[5]; b = Q.run(("virtual_drift", tp, r, seed))[4]
    assert np.allclose(a[60:, 0], b[60:, 2], atol=1e-9); return tp, r, a, b
if __name__ == "__main__":
    R = int(sys.argv[2]) if len(sys.argv) > 2 else 60; J = [(tp, r, 110_000_000 + 10_000 * i + r) for r in range(R) for i, tp in enumerate(T.TOPOS)]; X = []
    with Pool(4) as p:
        for i, x in enumerate(p.imap_unordered(run, J)):
            X.append(x)
            if i % 20 == 0: print(i, len(J), flush=True)
    X.sort(key=lambda x: (x[0], x[1])); np.savez_compressed(sys.argv[1], tp=[x[0] for x in X], S=np.array([x[2] for x in X]), Q=np.array([x[3] for x in X]))
