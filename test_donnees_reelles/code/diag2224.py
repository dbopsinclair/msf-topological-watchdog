import os
"""Event study on 2022+2024 filled days, no graph: do speeds fall around reported accidents?"""
import sys,numpy as np,pandas as pd,warnings; warnings.simplefilter("ignore")
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import real_test_2224 as R
from pathlib import Path
D,C,O=map(Path,sys.argv[1:4]); O.mkdir(exist_ok=True,parents=True); nodes=np.load(D/"node_order.npy"); m=R.load_meta(D/"sensor_meta_feature.csv",None,nodes); col={x:i for i,x in enumerate(nodes)}
off=np.arange(-24,37); sg={"N":1,"E":1,"S":-1,"W":-1}; out=[]; pm=m["Abs PM"].values; key=pd.Series(m.index,index=pd.MultiIndex.from_arrays([m.num,m.dir])); grp={k:g.values for k,g in key.groupby(level=[0,1])}
for y in (2022,2024):
    Z=R.load_year(C,y,[col[x] for x in m.station_id]); K=[R.day_kind(y,d) for d in range(1,13)]
    if y==2022:
        nb=[(a,b) for _,g in m.groupby(["num","dir"]) for a,b in zip(g.sort_values("Abs PM").index[:-1],g.sort_values("Abs PM").index[1:]) if pm[b]-pm[a]<1]
    X=Z.reshape(12,288,-1); X=(X-np.nanmean(X[np.array(K)==0],0)).reshape(3456,-1); X=np.nan_to_num((X-np.nanmean(X,0))/np.nanstd(X,0)); r=np.random.default_rng(0)
    c=lambda P:float(np.median((X[:,P[:,0]]*X[:,P[:,1]]).mean(0))); print(y,"corr. of speed residuals: neighbours",round(c(np.array(nb)),3),"random",round(c(r.integers(len(m),size=(5000,2))),3))
    i=R.load_inc(D/f"incidents_y{y}.csv",y); i=i[i.is_acc]
    for x in i.itertuples():
        p=i.at[x.Index,"Abs PM"]; k=grp.get((x.num,x.dir)); q=x.slot%288; d0=x.slot//288
        if k is None or q<24 or q+37>288: continue
        k=k[abs(pm[k]-p)<=2]; w=[d*288+q for d in range(12) if d!=d0 and K[d]==K[d0]]
        if not len(k): continue
        ref=np.nanmean([Z[v+off][:,k] for v in w],0); e=Z[x.slot+off][:,k]-ref
        for j,kk in enumerate(k): out.append((y,x.incident_id,i.at[x.Index,"duration"],(p-pm[kk])*sg[x.dir],q//12,*e[:,j]))
d=pd.DataFrame(out,columns=["year","id","dur","up","hour",*off]); print("accidents",d.id.nunique(),"pairs",len(d)); sh=[-24,-12,-6,-3,-1,0,1,2,3,4,6,9,12,18,24,36]; T=[]
for n,q in (("downstream 0.5-2 mi",(d.up<-.5)),("within 0.5 mi",abs(d.up)<=.5),("upstream 0.5-2 mi",d.up>.5)):
    for tn,t in (("all",True),("dur>=30",d.dur>=30)): z=d[q&t]; v=z[sh].mean().round(2); T.append(dict(where=n,subset=tn,pairs=len(z),**{str(5*k)+" min":v[k] for k in sh})); 
T=pd.DataFrame(T); T.to_csv(O/"event_study.csv",index=False); print(T.to_string())
z=d[(abs(d.up)<=.5)&(d.dur>=30)]; f=lambda a,b:(z[list(b)].min(axis=1)-z[list(a)].mean(axis=1)<-15).mean(); print("drop >15 mph within 30 min after t0",f(range(-4,0),range(1,7)),"same rule 100 min earlier",f(range(-24,-20),range(-19,-13)))
