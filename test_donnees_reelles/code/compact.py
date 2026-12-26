"""Keep only the 5-min steps that hold data. usage: compact.py <2024_p01.npy> <out.npz>"""
import sys,numpy as np,os
a=np.load(sys.argv[1],mmap_mode='r'); N,T,_=a.shape; assert N==16972
f=np.zeros(T,bool)
for s in range(0,N,500): f|=(np.asarray(a[s:s+500,:,0])>0).any(0)
k=np.flatnonzero(f); X=np.empty((len(k),N,3),np.float32)
for s in range(0,N,500): X[:,s:s+500]=np.asarray(a[s:s+500])[:,k].transpose(1,0,2)
np.savez(sys.argv[2],steps=k,X=X,T=T); d=k//288; print(sys.argv[1],T//288,'days; days with data',{int(x)+1:int((d==x).sum()) for x in np.unique(d)},'speed>0 share',round(float((X[:,:,2]>0).mean()),3),flush=True)
