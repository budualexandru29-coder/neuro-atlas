# Un rest de foaie de scoarta (circa 8 mm2) ramas in interiorul nucleului accumbens drept, la (12,7,-11), unde nici scanarea, nici sectiunile nu au scoarta: triunghiurile din acel loc se scot din piesele de care tin
# (pack.py le alipea ariei subcaloase).       -> out/rep_zzzzzz_zd_rest.pkl     python3 rest_subcalosal.py ; apoi pack.py
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *;import glob
F={}
for r in pickle.load(open(W+'out/b_cortex.pkl','rb')): F[(r['la'],r['side'])]=r
for p in sorted(glob.glob(W+'out/rep_*.pkl')):
    if 'zd_rest' in p: continue
    for k,r in pickle.load(open(p,'rb')).items():
        if k!='noi' and k in F and r and r.get('v') is not None: F[k]=r
R={}
for k in F:
    if k[1]!='r': continue
    r=F[k];p=ap(Ti,np.asarray(r['v'],float));f=np.asarray(r['f'],np.int64);c=p[f].mean(1);q=(c[:,0]>11)&(c[:,0]<15.4)&(c[:,1]>4.2)&(c[:,1]<8.6)&(c[:,2]>-15.05)&(c[:,2]<-9)
    if not q.any(): continue
    a=np.linalg.norm(np.cross(p[f[:,1]]-p[f[:,0]],p[f[:,2]]-p[f[:,0]]),axis=1)/2;g=f[~q];u,ix=np.unique(g,return_inverse=True);n_=len(p);print(k,'scos',a[q].sum().round(1),'mm2 din',a.sum().round(1))
    R[k]={b:np.asarray(r[b])[u] for b in('v','n','ao','lim') if r.get(b) is not None and len(r[b])==n_};R[k]['f']=ix.reshape(-1,3).astype(np.asarray(r['f']).dtype)
pickle.dump(R,open(W+'out/rep_zzzzzz_zd_rest.pkl','wb'));print(list(R))
