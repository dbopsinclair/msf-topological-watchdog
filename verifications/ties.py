#!/usr/bin/env python3
"""Forest of SciPy against the canonical forest (cost, then identifier) on the grids."""
import sys;from pathlib import Path;H=Path(__file__).resolve().parents[1];sys.path[:0]=[str(H/'test_lambda2_msf/code'),str(H/'robustesse/code')]
import numpy as np,robust as R,scipy.sparse as sp,inspect
from scipy.sparse.csgraph import minimum_spanning_tree as M
rng=np.random.default_rng(5)
def canon(n,U,V,c):
  p=list(range(n))
  def f(x):
    while p[x]!=x:p[x]=p[p[x]];x=p[x]
    return x
  F=set()
  for i in np.lexsort((V,U,c)):
    a,b=f(U[i]),f(V[i])
    if a!=b:p[a]=b;F.add((int(U[i]),int(V[i])))
  return F
for c in R.GRID:
 for fr in (.1,1.):
  G=R.grid_case(c);n=G.number_of_nodes();E=list(G.edges(data=True));U=np.array([min(a,b) for a,b,_ in E]);V=np.array([max(a,b) for a,b,_ in E]);w=np.array([d['base_cost'] for *_,d in E]);m=len(w)
  isn=np.zeros(m,bool);isn[rng.choice(m,round(fr*m),replace=False)]=1;xi=np.zeros(m);pr=None;d1=d2=tot=ch=same=0
  T=300 if n<1000 else 100
  for t in range(T):
    xi=np.where(isn,.6*xi+rng.normal(size=m)*.02*w,0);co=np.maximum(.01,w+xi)
    t1=M(sp.csr_matrix((co,(U,V)),shape=(n,n))).tocoo();A=set(zip(np.minimum(t1.row,t1.col).tolist(),np.maximum(t1.row,t1.col).tolist()));B=canon(n,U,V,co)
    d1+=A!=B
    if pr: ch+=(A^pr[0])!=(B^pr[1])
    pr=A,B
  print(c,fr,'steps',T,'forest differs',d1,'certificate differs',ch)
