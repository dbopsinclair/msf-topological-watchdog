"""Synthetic input in the XTraffic format, to test the pipeline only."""
import sys, numpy as np, pandas as pd
from pathlib import Path
O=Path(sys.argv[1]); O.mkdir(parents=True,exist_ok=True); r=np.random.default_rng(0); S=[]
for f in range(6):
    for d in "EW" if f%2 else "NS":
        for k in range(50):
            x,y=(k*.9,f*4+4) if f%2 else (f*4+4,k*.9)
            S.append((f"{f+1}",4,"Mainline",k*.56,37+y/111,-122+x/88.6,d))
m=pd.DataFrame(S,columns=["Fwy","District","Type","Abs PM","Lat","Lng","Direction"]); m["station_id"]=range(1000,1000+len(m)); m["Name"]="x"; m.to_csv(O/"sensor_meta_feature.csv",index=False)
np.save(O/"node_list.npy",m.station_id.values); I=[]
for mo,n in ((1,8928),(2,8064)):
    q=np.arange(n)%288; a=np.empty((n,len(m),3),np.float32); a[...,2]=62-12*np.exp(-((q-96)/12)**2)[:,None]+r.normal(0,1.5,(n,len(m)))
    for _ in range(400):
        i=r.integers(len(m)); s=int(r.integers(30,n-40)); up=[j for j in range(i-2,i+1) if j//50==i//50 and j>=0]
        if r.random()<.7: a[s+1:s+12,up,2]*=.4
        I.append((len(I),60,m["Abs PM"][i],m.Fwy[i],pd.Timestamp(2023,mo,1)+pd.Timedelta(minutes=5*s+2),m.Lat[i],m.Lng[i],m.Direction[i],"NoInj","1182-Trfc Collision-No Inj","A","L"))
    np.save(O/f"p{mo:02d}_done.npy",a)
pd.DataFrame(I,columns="incident_id,duration,Abs PM,Fwy,dt,Latitude,Longitude,Freeway_direction,Type,DESCRIPTION,AREA,LOCATION".split(",")).to_csv(O/"incidents_y2023.csv",index=False,sep="\t")
