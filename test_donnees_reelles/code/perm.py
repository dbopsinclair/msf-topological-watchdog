import numpy as np,pandas as pd,warnings; warnings.simplefilter("ignore")
D='data/'; n=np.load(D+'node_order.npy'); m=pd.read_csv(D+'sensor_meta_feature.csv',sep='\t').set_index('station_id')
a=np.load(D+'p01_done.npy',mmap_mode='r'); A=np.asarray(a[288*8:288*13]).astype(np.float32); sp=np.isfinite(A[:,:,2]).mean(0)>.5; fl=np.nanmean(A[:,:,0],0)
T=m.Type.reindex(n).values
print('by declared type, node_order:'); print(pd.DataFrame(dict(t=T,speed=sp,flow=fl)).groupby('t').agg(n=('flow','size'),speed=('speed','mean'),flow=('flow','median')).round(2))
print('expected share with speed if ramps/connectors have none',(~m.Type.isin(['On Ramp','Off Ramp','Fwy-Fwy'])).mean(),'observed',sp.mean())
print('speed flag autocorr along columns',[round(np.corrcoef(sp[:-k],sp[k:])[0,1],3) for k in (1,2,3,5)])
Z=np.nan_to_num((A[:,:,0]-np.nanmean(A[:,:,0],0))/np.nanstd(A[:,:,0],0)); print('flow corr adjacent cols',np.median((Z[:,:-1]*Z[:,1:]).mean(0)),'random',np.median((Z*Z[:,np.random.default_rng(0).permutation(Z.shape[1])]).mean(0)))
print('node_order: district runs',(m.District.reindex(n).values[1:]==m.District.reindex(n).values[:-1]).mean(), 'first',n[:12].tolist(), 'mod 32768', (n[:12]%32768).tolist())
ids=m.index.values; C={'set(meta)':list(set(ids.tolist())),'set(sorted)':list(set(sorted(ids.tolist()))),'set(str)?':None,'district,id':m.reset_index().sort_values(['District','station_id']).station_id.tolist(),'type':m.reset_index().sort_values(['Type','station_id']).station_id.tolist()}
print('node_order == set order?',C['set(meta)']==n.tolist())
for k,o in C.items():
    if o: t=~m.Type.reindex(o).isin(['On Ramp','Off Ramp','Fwy-Fwy']).values; print(k,'phi speed~mainline',round(np.corrcoef(t,sp)[0,1],3))
for k,M in (('dis','dis_matrix'),): pass
