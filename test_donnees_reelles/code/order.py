"""Which station order matches the columns of pXX_done.npy? Criterion: neighbouring stations on a freeway should correlate. No incident used."""
import sys,numpy as np,pandas as pd,warnings; warnings.simplefilter("ignore")
D=sys.argv[1]+"/"; f=sys.argv[2]; n=np.load(D+"node_order.npy"); m=pd.read_csv(D+"sensor_meta_feature.csv",sep="\t"); a=np.load(D+f,mmap_mode="r")
A=np.asarray(a[:2016:3]).astype(np.float32); print(A.shape)
C={"node_order":n,"meta rows":m.station_id.values,"sorted int":np.sort(n),"sorted str":np.array(sorted(n.tolist(),key=str)),"meta sorted fwy/pm":m.sort_values(["Fwy","Abs PM"]).station_id.values}
C["inverse perm of node_order"]=np.sort(n)[np.argsort(np.argsort(n))][np.argsort(n)]; r=np.random.default_rng(0)
ml=m[m.Type=="Mainline"]; P=[]
for _,g in ml.groupby("Fwy Name"):
    g=g.sort_values("Abs PM"); s,p=g.station_id.values,g["Abs PM"].values; P+= [(x,y) for x,y,d in zip(s[:-1],s[1:],np.diff(p)) if d<1]
P=[P[k] for k in r.choice(len(P),2500,False)]
for ch,nm in ((0,"flow"),(1,"occ"),(2,"speed")):
    X=A[:,:,ch]; hr=np.arange(len(X))%96
    for q in range(96): X[hr==q]-=np.nanmean(X[hr==q],0)      # remove the daily cycle
    for k,o in C.items():
        c={x:i for i,x in enumerate(o.tolist())}; v=[]
        for x,y in P:
            u,w=X[:,c[x]],X[:,c[y]]; z=np.isfinite(u)&np.isfinite(w)
            if z.sum()>300: v.append(np.corrcoef(u[z],w[z])[0,1])
        print(nm,k,len(v),round(float(np.nanmedian(v)),3))
# HOV / ramps have no speed: per type, share of columns with speed
for k,o in C.items():
    t=m.set_index("station_id").Type.reindex(o).values; h=np.isfinite(A[:,:,2]).mean(0)>.5; print(k,{q:round(float(h[t==q].mean()),2) for q in ("Mainline","On Ramp","Off Ramp","HOV")})
