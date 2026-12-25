#!/usr/bin/env python3
"""Road test, 2024: paired differences with a bootstrap by day (12 days) next to the bootstrap by accident.
usage: day_bootstrap.py <test_donnees_reelles/tables> <case_day.csv> <out csv>"""
import sys, numpy as np, pandas as pd
P=sys.argv[1]+"/"; W=pd.read_csv(P+"windows.csv"); L=pd.read_csv(P+"localization_cases.csv"); day=pd.read_csv(sys.argv[2]).set_index("case").day; r=np.random.default_rng(1); T=[]
ME=["MSF score","lambda2 | EdgeCount","CAD","DeltaCon","EdgeDiff","MeanCost"]
def ranks(t):
    o={}
    for me in ME:
        y=np.sort(t[t.window>0][me].values); x=t[t.window==0].set_index("case")[me]; o[me]=pd.Series((np.searchsorted(y,x.values,"left")+np.searchsorted(y,x.values,"right"))/2/len(y),x.index)
    return pd.DataFrame(o)
def add(g,ms,a,b,d):
    d=d.dropna().astype(float); v=d.values; q=np.quantile([v[r.integers(len(v),size=len(v))].mean() for _ in range(5000)],[.025,.975]); G=[x.values for _,x in d.groupby(day.reindex(d.index).values)]
    S=np.array([x.sum() for x in G]); N=np.array([len(x) for x in G]); i=r.integers(len(G),size=(5000,len(G))); z=np.quantile(S[i].sum(1)/N[i].sum(1),[.025,.975]); T.append((g,ms,a,b,len(v),len(G),v.mean(),*q,*z))
for g in ("road","knn"):
    t=W[(W.graph==g)&(W.month==2024)]; R=ranks(t)
    assert (t.groupby("case").size()-1).eq(pd.read_csv(sys.argv[2]).set_index("case").ctl.reindex(t.case.unique())).all()     # same number of controls: the day map is aligned
    for b in ME[1:]: add(g,"AUC","MSF score",b,R["MSF score"]-R[b])
    for m in ME: add(g,"AUC-0.5",m,"chance",R[m]-.5)
    l=L[(L.kind==g)&(L.month==2024)&(L.k>0)].set_index("case")
    for ms in ("hit","prec"):
        for b in ("random","CAD","DeltaCon","EdgeDiff"): add(g,ms,"MSF",b,l[f"{ms}_MSF"]-l[f"{ms}_{b}"])
D=pd.DataFrame(T,columns="graph measure a b n days diff lo_accident hi_accident lo_day hi_day".split()); D.to_csv(sys.argv[3],index=False); print(D.round(3).to_string())
