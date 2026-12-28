#!/usr/bin/env python3
"""Scale of the two terms of the MSF score and detection rate against the weight of the turnover.
usage: composite.py <confirm.npz>, the per-stream file written by temoin_somme_couts/code/score_terms.py"""
import sys
import numpy as np
z=np.load(sys.argv[1],allow_pickle=True);s,tp,ts,S=z['s'],z['tp'],z['ts'],z['S'];print(S.shape,z.files)
ev=np.flatnonzero(ts>0)
FAM=np.unique(tp)
free={t:np.concatenate([S[i,60:(ts[i] if ts[i]>0 else 601)] for i in np.flatnonzero(tp==t)]) for t in FAM}
free={t:f[~np.isnan(f).any(1)] for t,f in free.items()}
A=np.concatenate(list(free.values()))
print('identity',np.abs(.7*A[:,0]+.3*A[:,1]-A[:,2]).max(), len(A), 'zero dH',(A[:,0]==0).mean())
for t in FAM:
  f=free[t];a,b=.7*f[:,0],.3*f[:,1];q=lambda x:np.quantile(x,.999,method='higher')
  top=f[:,2]>=np.quantile(f[:,2],.99); k=np.argsort(-f[:,2])[:20]
  print(t,'share dH in score sum %.3f'%(a.sum()/(a+b).sum()),'thr .7dH %.4f .3dW %.5f score %.4f'%(q(a),q(b),q(f[:,2])),'share in top20 %.3f'%(a[k].sum()/(a+b)[k].sum()),'sd',a.std().round(5),b.std().round(6),'corr',np.corrcoef(f[:,2],a)[0,1].round(4),np.corrcoef(f[:,2],b)[0,1].round(3))
M=np.array([np.nanmax(S[i,ts[i]:ts[i]+11],0) for i in ev])
W=np.nanmax
def H(j,far=.1):
  th={t:np.quantile(f[:,j],1-far/100,method='higher') for t,f in free.items()};return M[:,j]>np.array([th[t] for t in tp[ev]]),th
hH,tH=H(0);hW,tW=H(1);hS,tS=H(2)
print('TPR',hH.mean(),hW.mean(),hS.mean(),'thr mean',np.mean(list(tH.values())),np.mean(list(tW.values())),np.mean(list(tS.values())))
print('score=dH agree',(hS==hH).mean(),'dW only',(hW&~hS).sum(),'S only',(hS&~hW).sum())
m=hW&~hS
r=.3*M[m,1]; t0=np.array([tS[t] for t in tp[ev][m]]); print('missed by score, caught by dW: median .3dW',np.median(r),'score thr med',np.median(t0),'share .3dW<thr',(r<=t0).mean(), 'median .7dH',np.median(.7*M[m,0]))
for a in (0,.1,.3,.5,.7,.9,1):
  sc=lambda X:a*X[...,0]+(1-a)*X[...,1]
  Ms=np.array([np.nanmax(sc(S[i,ts[i]:ts[i]+11])) for i in ev]);th={t:np.quantile(sc(f),.999,method='higher') for t,f in free.items()}
  print(a,(Ms>np.array([th[t] for t in tp[ev]])).mean().round(4))
