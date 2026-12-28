#!/usr/bin/env python3
"""Exhaustive check of Proposition 1, Corollary 2 and the example, and counts for the power grids. Uses robustesse/code and test_lambda2_msf/code."""
import sys;from pathlib import Path;H=Path(__file__).resolve().parents[1];sys.path[:0]=[str(H/'test_lambda2_msf/code'),str(H/'robustesse/code')]
import numpy as np,networkx as nx
from fractions import Fraction as Q
rng=np.random.default_rng(3)
def msf(E):  # Kruskal, strict order (weight,index)
  p={};f=lambda x:x if p.setdefault(x,x)==x else f(p[x]);F=set()
  for w,i,a,b in sorted(E):
    a,b=f(a),f(b)
    if a!=b:p[a]=b;F.add(i)
  return F
bad=n=0;ties=0
for k in range(1500):
  N=int(rng.integers(3,14));G=nx.gnp_random_graph(N,rng.uniform(.1,.9),seed=int(rng.integers(1e9)));es=list(G.edges)
  if not es:continue
  tie=k%2; ws=rng.integers(1,4,len(es)) if tie else rng.random(len(es))
  E=[(float(w),i,a,b) for i,(w,(a,b)) in enumerate(zip(ws,es))];F=msf(E);m=len(E);r=len(F);h=len(list(nx.bridges(G)))
  s=Q(0);inv=0;lv=Q(0)
  for x in E:
    F2=msf([y for y in E if y is not x]);C=F^F2;T={x[1]}
    inv+=not C; s+=Q(2*len(C&T),len(C)+1); L=F-F2; lv+=Q(2*len(L&T),len(L)+1)
  ok=(inv==m-r and s/m==Q(2*r+h,3*m) and lv/m==Q(r,m)); bad+=not ok;n+=1;ties+=tie
print('graphs',n,'integer weights',ties,'bad',bad)
ex={'AB':1,'BC':2,'AC':2.1,'CD':3,'AD':5}
def names(c): E=[(w,i,n[0],n[1]) for i,(n,w) in enumerate(c.items())]; F=msf(E); return {n for i,n in enumerate(c) if i in F}
A,B=names(ex),names({**ex,'BC':4,'AC':2.5}); C,P=A^B,{'BC','AC'}; f=lambda S:2*len(S&P)/(len(S)+len(P))
print('example: before',sorted(A),'after',sorted(B),'F1 certificate',f(C),'F1 leaving',round(f(A-B),3))
import robust as R
for c in R.GRID:
  G=R.grid_case(c);E=[(d['base_cost'],i,a,b) for i,(a,b,d) in enumerate(G.edges(data=True))];m=len(E);w=[e[0] for e in E]
  u,ct=np.unique(w,return_counts=True)
  F=msf(E);r=len(F);h=len(list(nx.bridges(G)))
  # is the MSF unique? edge non-forest with equal max on path / count
  T=nx.Graph();[T.add_edge(a,b,w=x) for x,i,a,b in E if i in F]
  amb=0
  for x,i,a,b in E:
    if i not in F:
      p=nx.shortest_path(T,a,b);amb+=max(T[y][z]['w'] for y,z in zip(p,p[1:]))==x
  import scipy.sparse as sp
  print(c,'n',G.number_of_nodes(),'m',m,'r',r,'h',h,'comps',nx.number_connected_components(G),'inv',1-r/m,'F1',(2*r+h)/(3*m),'leaving',r/m,'edges with tied cost',ct[ct>1].sum(),'nonforest edges tied with path max',amb)
  import re,importlib.util
  from pathlib import Path
  f=Path(importlib.util.find_spec("matpower").submodule_search_locations[0])/"data"/f"{c}.m";b=re.search(r"mpc\.branch\s*=\s*\[(.*?)\];",f.read_text(errors="replace"),re.S)[1]
  rows=[[float(q) for q in l.split("%")[0].replace(";"," ").split()] for l in b.splitlines()];rows=[q for q in rows if len(q)>10]
  s=[q for q in rows if q[10]>0];print('  branches',len(rows),'in service',len(s),'pairs',len({(min(q[0],q[1]),max(q[0],q[1])) for q in s}),'floored',sum(x<=.01 for x in w))
