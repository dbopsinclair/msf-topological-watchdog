#!/usr/bin/env python3
"""Distinct values and realized false-alarm rates of the turnover d_H.
usage: far_turnover.py <confirm.npz>, the per-stream file written by temoin_somme_couts/code/score_terms.py"""
import sys
import numpy as np
z=np.load(sys.argv[1]);s,tp,ts,S=z['s'],z['tp'],z['ts'],z['S'];ev=np.flatnonzero(ts>0)
free={t:np.concatenate([S[i,60:(ts[i] if ts[i]>0 else 601)] for i in np.flatnonzero(tp==t)]) for t in np.unique(tp)};free={t:f[~np.isnan(f).any(1)] for t,f in free.items()}
M=np.array([np.nanmax(S[i,ts[i]:ts[i]+11],0) for i in ev])
for t,f in free.items(): print(t,len(f),'distinct d_H',len(np.unique(f[:,0].round(9))),'FAR at thr',[(far,round((f[:,0]>np.quantile(f[:,0],1-far/100,method='higher')).mean()*100,4)) for far in(.02,.1,.5)])
for far in (.02,.1,.5):
  th={};r=[]
  for t,f in free.items():
    u=np.unique(f[:,0]); ra=np.array([(f[:,0]>x).mean()*100 for x in u[-60:]]) if len(u)>60 else np.array([(f[:,0]>x).mean()*100 for x in u]); uu=u[-60:] if len(u)>60 else u
    k=np.flatnonzero(ra>=far).max(); th[t]=uu[k]; r.append(ra[k])
  h=M[:,0]>np.array([th[t] for t in tp[ev]]); print(far,'d_H at first realized rate >= target',np.round(r,3),'mean',np.mean(r).round(4),'TPR',h.mean().round(4))
