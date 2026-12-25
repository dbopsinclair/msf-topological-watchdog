import pandas as pd,numpy as np
from scipy.stats import wilcoxon
from pathlib import Path
H=Path(__file__).resolve().parent;R=str(H.parent)+'/';K=['scenario','topology','run']
d=pd.read_csv(H/'reclassement_msf_k20.csv');P=d.pivot_table(index=K,columns='method',values='R_eff');print(len(P));print(P.mean().round(3))
o=pd.read_csv(R+'test_critere_externe/tables/repair_runs.csv');o=o[(o.k==20)].pivot_table(index=K,columns='method',values='R_eff')
print('max diff vs stored',(P.MSF-o.MSF).abs().max(),(P.CAD-o.CAD).abs().max(),(P.Changed_cheapest-o.Changed_cheapest).abs().max())
r=np.random.default_rng(1)
def ci(x):x=np.asarray(x);b=x[r.integers(len(x),size=(5000,len(x)))].mean(1);return [round(float(v),3) for v in(x.mean(),*np.quantile(b,[.025,.975]))]
for a,b in[('MSF_cheapest','Changed_cheapest'),('MSF_cheapest','CAD'),('MSF_cheapest','MSF'),('MSF_betw','Changed_betw'),('MSF_random','MSF'),('MSF_then_cheapest','Changed_cheapest'),('MSFcheap_then_cheapest','Changed_cheapest'),('MSFcheap_then_cheapest','CAD'),('CADset_cheapest','Changed_cheapest')]:
  q=P[a]-P[b];print(a,'-',b,ci(q),'win/loss',(q>1e-12).sum(),(q<-1e-12).sum(),'p',wilcoxon(q).pvalue)
print(P.groupby('topology')[['MSF','MSF_cheapest','MSFcheap_then_cheapest','Changed_cheapest','CAD']].mean().round(3))
e=o.copy();x=pd.read_csv(R+'test_critere_externe/tables/repair_runs.csv').drop_duplicates(K);print('median loss',((x.eff_restored-x.eff_event)/x.eff_restored).median())
