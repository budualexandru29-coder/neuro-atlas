# Artera cerebrala posterioara si vena bazala ocolesc fata noua a pedunculului cerebral (crus_fata.py): vechiul traseu trecea prin tesut. Impingere lina a tubului, dupa campul de distanta pana la marginea tesutului.
# -> out/rep_zzzzzz_zdzz_vase.pkl     python3 vase_crus.py ; apoi pack.py
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from fibre_forme import *
from common import ap,T,Ti;from scipy.ndimage import map_coordinates as mc,gaussian_filter as gf;import trimesh
REP='rep_zzzzzz_zdzz_vase';K_=np.load(W+'ex/crus_sM.npz');o,H=K_['o'],float(K_['H']);sM=K_['sM'];GR=[d for d in np.gradient(gf(sM,2.),H)][::-1];at=lambda D,p,c=-9.:mc(D,((p-o)/H)[:,::-1].T,order=1,mode='constant',cval=c)
V05=np.load('/tmp/f/final15.npy',mmap_mode='r');OA=np.array([-72,-107.5,-69.]);G=np.array(['-']+[s['g'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']]) if 'json' in globals() else None
def cort(p): k=np.round((p-OA)*2).astype(int);return np.char.startswith(G[V05[k[:,2],k[:,1],k[:,0]]].astype(str),('cx'))|np.isin(G[V05[k[:,2],k[:,1],k[:,0]]],['hp','am'])
R={}
for la,l in (('Arteria cerebri posterior','l'),('Arteria cerebri posterior','r'),('Vena basalis','l'),('Vena basalis','r')):
    r=ultima(la,l,REP)
    if r is None: print('lipsa',la,l);continue
    v0=ap(Ti,np.asarray(r['v'],float));v=v0.copy();f=np.asarray(r['f']);zona=lambda p:(np.abs(p[:,0])>6)&(p[:,2]<-10.5)&(p[:,2]>-22)&(p[:,1]>-33);z=zona(v0);d=lambda p:np.where(z,-at(sM,p),9.);i0=d(v).min();c0=cort(v0[z]).mean()
    for it in range(400):
        e=d(v);k=e.argmin()
        if e[k]>=.12: break
        u=-np.array([at(D,v[k:k+1],0.)[0] for D in GR]);u/=max(np.linalg.norm(u),1e-6);v+=u*min(.12-e[k]+.03,.25)*np.exp(-(np.linalg.norm(v-v[k],axis=1)/2.5)**2)[:,None]
    w=ap(T,v);m=trimesh.Trimesh(w,f,process=False);print(la,l,'distanta pana la peduncul',i0.round(2),'->',d(v).min().round(2),'mutat cel mult',np.linalg.norm(v-v0,axis=1).max().round(2),'pasi',it,'; in scoarta',c0.round(3),'->',cort(v[z]).mean().round(3))
    if np.linalg.norm(v-v0,axis=1).max()<.02: continue
    n=np.asarray(m.vertex_normals);n0=np.asarray(r['n'],float) if r.get('n') is not None else n;n=n*np.sign(np.einsum('ij,ij->',n,n0));R[(la,l)]={**{k:r[k] for k in r if k in('ao','fid','vol')},'v':w.astype(np.float32),'f':f,'n':n.astype(np.float32)}
pickle.dump(R,open(W+'out/'+REP+'.pkl','wb'))
