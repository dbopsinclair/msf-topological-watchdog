"""CAD against independent computations: simulated random walks, exact hitting times, the resistances of netrd, the embedding of
CADDeLaG; DeltaCon against netrd. usage: independent_checks.py  (pip install netrd ortools scikit-learn; same folder as two_stage.py)"""

import numpy as np, networkx as nx, two_stage as T
cfg=T.load_cfg('cfg.json'); r=np.random.default_rng(1)
def snap(G,E,al=None):
    U=np.array([e[0] for e in E]);V=np.array([e[1] for e in E]); al=np.array([G.has_edge(*e) for e in E]); w=np.array([G[a][b]['weight'] if G.has_edge(a,b) else 1. for a,b in E]); return U,V,T.Snap(len(G),U,V,1/w-cfg.eps,al,np.arange(len(G)),.05,cfg,True)
G=nx.connected_watts_strogatz_graph(30,4,.3,seed=1)
for u,v in G.edges(): G[u][v]['weight']=r.uniform(.5,2)
E=sorted(tuple(sorted(e)) for e in G.edges()); U,V,S=snap(G,E)
# 1 random-walk simulation of the round trip
A=nx.to_numpy_array(G,nodelist=range(30)); P=(A/A.sum(1)[:,None]).cumsum(1); 
def hit(u,v,N=20000):
    x=np.full(N,u);t=np.zeros(N);act=np.ones(N,bool)
    while act.any():
        i=np.flatnonzero(act); x[i]=np.minimum((P[x[i]]<r.random(len(i))[:,None]).sum(1),29); t[i]+=1; act[i]=x[i]!=v
    return t
for i in (0,20,45): 
    x=hit(U[i],V[i])+hit(V[i],U[i]); print('edge',E[i],'formula',round(S.c[i],3),'walk',round(x.mean(),3),'+-',round(1.96*x.std()/len(x)**.5,3))
# exact hitting times by linear system on all edges
def H(v):
    k=[i for i in range(30) if i!=v]; Q=(A/A.sum(1)[:,None])[np.ix_(k,k)]; h=np.zeros(30); h[k]=np.linalg.solve(np.eye(29)-Q,np.ones(29)); return h
HH=np.array([H(v) for v in range(30)]); print('max rel gap to linear-system commute times',np.abs(S.c/(HH[V,U]+HH[U,V])-1).max())
# 2 netrd
from netrd.distance import DeltaCon, ResistancePerturbation
from netrd.distance.resistance_perturbation import get_resistance_matrix
G2=G.copy(); G2.remove_edge(*E[3]); G2[E[7][0]][E[7][1]]['weight']*=3; G2.add_edge(0,15,weight=1.3) if not G2.has_edge(0,15) else None
E2=sorted(set(E)|{(0,15)}); _,_,a=snap(G,E2); U2,V2,b=snap(G2,E2); v,dE,*_=T.scores(a,b,cfg)
def ref(G): 
    H_=nx.Graph(); H_.add_nodes_from(range(30)); H_.add_weighted_edges_from(G.edges(data='weight')); return H_
R1,R2=[get_resistance_matrix(ref(g)) for g in (G,G2)]; A1,A2=[nx.to_numpy_array(ref(g)) for g in (G,G2)]
full=np.abs(A2-A1)*np.abs(A2.sum()*R2-A1.sum()*R1); print('CAD edge scores vs formula on netrd resistances: max gap',np.abs(dE-full[U2,V2]).max(),'max',dE.max(),'outside edge list',full.sum()/2-dE.sum())
import warnings; warnings.simplefilter('ignore')
L=lambda g:g.degree(weight='weight')
print('DeltaCon ours',v[4],'netrd',DeltaCon().dist(ref(G),ref(G2)))
# embedding of CADDeLaG: Z = L^+ B^T W^1/2 Q / sqrt(k)
k=200000; Lp=np.linalg.pinv(np.diag(A1.sum(1))-A1); e=np.array(E); B=np.zeros((len(e),30)); w=A1[e[:,0],e[:,1]]; B[range(len(e)),e[:,0]]=1; B[range(len(e)),e[:,1]]=-1
Z=Lp@(B.T*np.sqrt(w))@r.choice([-1.,1.],(len(e),k))/k**.5; q=((Z[e[:,0]]-Z[e[:,1]])**2).sum(1); print('CADDeLaG squared embedding distance / our resistance: mean',(q/(S.c/S.vol)).mean(),'max dev',np.abs(q/(S.c/S.vol)-1).max())
# 3 disconnection
for name,cut in (('bridge',None),):
    H1=nx.barbell_graph(5,0); nx.set_edge_attributes(H1,1.,'weight'); H2=H1.copy(); H2.remove_edge(4,5); E3=sorted(tuple(sorted(x)) for x in H1.edges()); U3,V3,a=snap(H1,E3); _,_,b=snap(H2,E3); i=E3.index((4,5)); print('bridge removal: c before',a.c[i],'after (ours)',b.c[i],'score',T.scores(a,b,cfg)[1][i],'pinv',(lambda P:(np.diag(P)[4]+np.diag(P)[5]-2*P[4,5])*40)(np.linalg.pinv(nx.laplacian_matrix(H2).toarray().astype(float))))
