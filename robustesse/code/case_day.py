# Day of each 2024 road case. Run from the folder that contains compact/ (see test_donnees_reelles/LISEZMOI.md).
# usage: case_day.py <data dir with node_order.npy, sensor_meta_feature.csv and incidents_y*.csv> <out csv> (the output is tables/road_case_day.csv)
import sys
from pathlib import Path
REAL=Path(__file__).resolve().parents[2]/"test_donnees_reelles"; sys.path.insert(0,str(REAL/"code")); import real_test_2224 as R, numpy as np
import pandas as pd
D=Path(sys.argv[1]); nodes=np.load(D/"node_order.npy").astype(np.int64); m=R.load_meta(D/"sensor_meta_feature.csv",None,nodes); print("stations",len(m)); col={x:i for i,x in enumerate(nodes)}; Zs=[R.load_year(Path("compact"),y,[col[x] for x in m.station_id]) for y in (2022,2024)]; ok=np.all([np.isfinite(z).mean(0)>.5 for z in Zs],0); m=m[ok].reset_index(drop=True); del Zs; print("kept",len(m)); rng=np.random.default_rng(20261222)
for y in (2022,2024):
    inc=R.load_inc(D/f"incidents_y{y}.csv",y); cases,log=R.windows(m,inc,rng,600,y); print(y,log)
pd.DataFrame([(i,c[2]//288+1,len(c[4])) for i,c in enumerate(cases)],columns=["case","day","ctl"]).to_csv(sys.argv[2],index=False)
W=pd.read_csv(REAL/"tables/windows.csv"); w=W[(W.graph=="road")&(W.month==2024)&(W.window==0)].set_index("case"); U,V,km=R.edges(m,"road"); ok=bad=0
for i,(idx,near,s,cl,ct) in enumerate(cases):
    r=inc.loc[idx]; k=R.hav(m.Lat.values,m.Lng.values,r.Latitude,r.Longitude)<=5; k[near]=True; e=np.flatnonzero(k[U]&k[V]); _,lab=R.connected_components(R.sp.coo_matrix((np.ones(len(e)),(U[e],V[e])),shape=(len(m),)*2),directed=False); n=int((lab==lab[near]).sum())
    if i in w.index: ok+=n==w.n[i]; bad+=n!=w.n[i]
print("subgraph size identical",ok,"different",bad)
