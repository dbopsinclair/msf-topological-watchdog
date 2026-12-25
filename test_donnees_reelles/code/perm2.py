import numpy as np,pandas as pd,warnings; warnings.simplefilter("ignore")
D='data/'; n=np.load(D+'node_order.npy'); m=pd.read_csv(D+'sensor_meta_feature.csv',sep='\t').set_index('station_id'); r=np.random.default_rng(0)
a=np.load(D+'p01_done.npy',mmap_mode='r'); A=np.asarray(a[288*8:288*13]).astype(np.float32); hr=np.arange(len(A))%288
def resid(X):
    X=X.copy()
    for q in range(288): X[hr==q]-=np.nanmean(X[hr==q],0)
    return X
X=resid(A[:,:,0]); X=np.nan_to_num(X/np.nanstd(X,0))
def test(name,P): P=np.array(P); print(name,len(P),'median residual flow corr',round(float(np.median((X[:,P[:,0]]*X[:,P[:,1]]).mean(0))),3))
test('random',r.integers(16972,size=(5000,2)))
for f in ('dis_matrix','adj_matrix'):
    M=np.load(D+f+'.npy',mmap_mode='r'); print(f,M.shape,M.dtype); I=r.choice(16972,3000,False); P=[]
    for i in np.sort(I):
        x=np.asarray(M[i]).astype(float); x[i]=0; z=np.flatnonzero((x>0)&np.isfinite(x)); 
        if len(z): P.append((i,z[x[z].argmin()] if f[0]=='d' else z[x[z].argmax()]))
    test(f+' nearest',P); P=np.array(P); 
    for k,o in (('node_order',n),('meta',m.index.values),('sorted',np.sort(n))):
        la,lo=m.Lat.reindex(o).values,m.Lng.reindex(o).values; print('  km between matrix neighbours if rows =',k,round(float(np.nanmedian(np.hypot((la[P[:,0]]-la[P[:,1]])*111,(lo[P[:,0]]-lo[P[:,1]])*89))),2))
# order-free: does any column have a strongly correlated partner at all?
S=X[:,r.choice(16972,300,False)]; C=(S.T@X)/len(X); C.sort(1); print('best partner corr, quartiles',np.quantile(C[:,-2],[.25,.5,.75]).round(2))
c=np.load(D+'2024_p01.npy',mmap_mode='r'); B=np.asarray(c[:,:2016]); nz=(B[:,:,0]!=0); print('2024: rows with any flow',nz.any(1).mean(),'steps with any',nz.any(0).mean(),'fill in active rows',nz[nz.any(1)].mean()); act=nz.any(1); s=(B[:,:,2]!=0).any(1)
for k,o in (('node_order',n),('meta',m.index.values),('sorted',np.sort(n))): print('2024',k,pd.DataFrame(dict(t=m.Type.reindex(o).values,act=act,sp=s,fl=np.where(act,B[:,:,0].max(1),np.nan))).groupby('t').agg(dict(act='mean',sp='mean',fl='median')).round(2).to_dict('index'))
