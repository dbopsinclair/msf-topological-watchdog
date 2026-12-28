#!/usr/bin/env python3
"""robustesse/code/robust.py with the DeltaCon coefficients of the authors' code (fabp_bound in variants.py), detection only.
The streams, events and other detectors are unchanged; the efficiencies of the repair task are not computed.
usage: robust_deltacon.py cal|event|n1 <out dir> --only strength,n250,n1000,grid118,grid1354
Not possible on grid300: the coefficients do not give a convergent system on its weights. Same folder as robust.py and variants.py."""
import numpy as np, robust as B, two_stage as T, variants as X
_init = T.Snap.__init__


def init(s, n, U, V, cost, alive, nodes, eps0, cfg, full, v0=None):
    _init(s, n, U, V, cost, alive, nodes, eps0, cfg, full, v0)
    if full: A = np.zeros((n, n)); A[U, V] = A[V, U] = s.a; s.R = X.fabp_bound(A)


T.Snap.__init__ = init; B.eff = lambda *a: 1.0
if __name__ == "__main__": B.main()
