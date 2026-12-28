"""Detection rates of robustesse/tables/detection_at_event.csv against robust_deltacon.py. usage: compare_robust.py <out csv> <robust_deltacon out dir> <robustesse/tables>"""
import pandas as pd, glob, sys, numpy as np
R=sys.argv[3]+'/'; o=pd.read_csv(R+'detection_at_event.csv'); K='block drift scenario extent multiplier'.split()
f=pd.concat([pd.read_csv(x) for x in glob.glob(sys.argv[2]+'/events_*.csv')]); g=f.groupby(K)[['hit_CAD','hit_DeltaCon','hit_EdgeDiff','hit_MSFscore']].mean().reset_index()
m=g.merge(o,on=K,suffixes=('','_v6')); print(len(m),'CAD identical',np.allclose(m.hit_CAD,m.hit_CAD_v6),'MSF identical',np.allclose(m.hit_MSFscore,m.hit_MSFscore_v6))
m['hit_DeltaCon_published_coefficient']=m.hit_DeltaCon; t=m[K+['hit_CAD_v6','hit_DeltaCon_v6','hit_DeltaConFixEps','hit_DeltaCon_published_coefficient','hit_MSFscore_v6']]; t.round(4).to_csv(sys.argv[1],index=False)
print(m.groupby(['block','drift'])[['hit_MSFscore_v6','hit_CAD_v6','hit_DeltaCon_v6','hit_DeltaConFixEps','hit_DeltaCon']].mean().round(3).to_string())
print(m[(m.block=='strength')&(m.multiplier.isin([1.05,1.1]))][K+['hit_CAD_v6','hit_DeltaCon_v6','hit_DeltaConFixEps','hit_DeltaCon']].round(3).to_string())
print('conditions where MSF score >= DeltaCon bound', (m.hit_MSFscore_v6>m.hit_DeltaCon).sum(), 'old',(m.hit_MSFscore_v6>m.hit_DeltaCon_v6).sum())
for x in glob.glob(sys.argv[2]+'/n1_*.csv'): n=pd.read_csv(x); print(n.groupby(['case','drift'])[['hit_CAD','hit_DeltaCon']].mean())
