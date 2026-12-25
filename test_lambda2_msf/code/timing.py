#!/usr/bin/env python3
"""Per-snapshot cost of each method (single thread, n=500, dense exact inverses). usage: timing.py <out.csv>"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys, time, numpy as np, pandas as pd
import experiments_watchdog_revised as W
from two_stage import spd_inv, TOPOS
rows=[]
for tp in TOPOS:
    for s in range(5):
        G=W.generate_graph(500,tp,8,np.random.default_rng(s)); L=W.capacity_laplacian(G,sorted(G,key=str)).toarray(); n=500; d=np.diag(L).copy(); e=1/(1+d.max())
        F=W.compute_canonical_msf(G)[0]
        fs={"MSF (Kruskal, submitted code)":lambda:W.compute_canonical_msf(G),"redundancy margins (submitted code)":lambda:W.compute_cycle_margins(G,F),
            "lambda2 (submitted code)":lambda:W.algebraic_connectivity_capacity(G),"EdgeCount":lambda:G.number_of_edges(),
            "CAD (exact dense inverse)":lambda:spd_inv(np.asfortranarray(L+1/n)),
            "DeltaCon (exact dense inverse)":lambda:np.sqrt(spd_inv(np.asfortranarray(np.eye(n)+e*e*np.diag(d)+e*(L-np.diag(d)))).clip(0))}
        for k,f in fs.items():
            ts=[]
            for _ in range(7): t=time.perf_counter(); f(); ts.append(time.perf_counter()-t)
            rows.append((tp,s,G.number_of_edges(),k,1e3*np.median(ts)))
r=pd.DataFrame(rows,columns="topology seed m method ms".split()); r=r.groupby(["method","topology"]).ms.median().unstack(); r["median"]=r.median(axis=1); r.to_csv(sys.argv[1]); print(r.round(3))
