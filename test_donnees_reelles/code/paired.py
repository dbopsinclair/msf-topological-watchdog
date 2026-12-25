"""Paired differences on 2024 cases (bootstrap by incident, and by day as a stricter check) and the full pipeline lambda2 alarm -> MSF certificate."""
import sys,numpy as np,pandas as pd
O=sys.argv[1]+"/"; W=pd.read_csv(O+"windows.csv"); L=pd.read_csv(O+"localization_cases.csv"); r=np.random.default_rng(1); ME=["MSF score","lambda2 | EdgeCount","CAD","DeltaCon","EdgeDiff","MeanCost"]; T=[]
def ranks(t):
    out={}
    for me in ME:
        y=np.sort(t[t.window>0][me].values); x=t[t.window==0].set_index("case")[me]; out[me]=pd.Series((np.searchsorted(y,x.values,"left")+np.searchsorted(y,x.values,"right"))/2/len(y),x.index)
    return pd.DataFrame(out)
def boot(d):
    v=d.values; b=np.array([v[r.integers(len(v),size=len(v))].mean() for _ in range(2000)]); return np.quantile(b,[.025,.975])
for g in ("road","knn"):
    for sub in ("all","visible"):
        t=W[(W.graph==g)&(W.month==2024)]; 
        if sub=="visible": t=t[t.case.isin(t[(t.window==0)&t.visible].case)]
        R=ranks(t)      # mean over cases of the rank among all controls = AUC
        for a,b in (("MSF score","lambda2 | EdgeCount"),("MSF score","EdgeDiff"),("MSF score","MeanCost"),("MSF score","CAD"),("MSF score","DeltaCon"),("lambda2 | EdgeCount","EdgeDiff"),("lambda2 | EdgeCount","CAD"),("lambda2 | EdgeCount","MeanCost")):
            d=R[a]-R[b]; q=boot(d); T.append(dict(graph=g,subset=sub,measure="AUC",a=a,b=b,n=len(d),diff=d.mean(),lo=q[0],hi=q[1]))
        l=L[(L.kind==g)&(L.month==2024)&(L.k>0)]; l=l[l.visible] if sub=="visible" else l
        for ms in ("hit","prec"):
            for b in ("random","CAD","DeltaCon","EdgeDiff"):
                d=(l[f"{ms}_MSF"]-l[f"{ms}_{b}"]).astype(float); q=boot(d); T.append(dict(graph=g,subset=sub,measure=ms,a="MSF",b=b,n=len(d),diff=d.mean(),lo=q[0],hi=q[1]))
    c=W[(W.graph==g)&(W.month==2022)&(W.window>0)]; th=c["lambda2 | EdgeCount"].quantile(.95); t=W[(W.graph==g)&(W.month==2024)&(W.window==0)].set_index("case"); l=L[(L.kind==g)&(L.month==2024)].set_index("case")
    al=t["lambda2 | EdgeCount"]>th; k=l.k>0; h=(l.hit_MSF.fillna(0)>0); print(g,"cases",len(t),"alarm",int(al.sum()),"alarm+certificate",int((al&k).sum()),"alarm+certificate touching incident",int((al&k&h).sum()),"| no cycle",int((t.cycles==0).sum()))
T=pd.DataFrame(T); T.to_csv(O+"paired_differences.csv",index=False); print(T.round(3).to_string())
