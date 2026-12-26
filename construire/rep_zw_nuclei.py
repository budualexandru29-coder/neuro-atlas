# Aduna formele trasate pe scanarea la 0,2 mm (tras.py, hipocamp.py, ventricule.py, caudat.py) si talamusul din neted.py -> out/rep_zw_nuclei.pkl
import sys,pickle,json;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
from common import *
import fast_simplification as fs
from rep_n import umple,vol_
from scipy.ndimage import gaussian_filter as gf,map_coordinates as mc
S={s['id']:s for s in json.load(open('/home/user/w/ex/atlas3/atlas.json'))['structuri']};LS={'s':'l','d':'r',None:'m','m':'m','':'m'}
INTREG={'nucleus-caudatus','thalamus','hippocampus','corpus-amygdaloideum','nucleus-subthalamicus','substantia-nigra','nucleus-ruber'}
def umbra(v,f,h=.4,raza=1.1):
    o=v.min(0)-3;n=np.ceil((v.max(0)+3-o)/h).astype(int);U=gf(umple(v,f,o,n,h).astype(np.float32),raza/h);a=mc(U,((v-o)/h).T[::-1],order=1);return np.clip(1-1.5*(a-.52),.45,1)
def norm(v,f): P=v[f];c=np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]);N=np.zeros_like(v);[np.add.at(N,f[:,k],c) for k in range(3)];return N/np.maximum(np.linalg.norm(N,axis=1,keepdims=True),1e-9)
def corp(v,f,n=None): # cadrul scanarii -> cadrul corpului, fetele orientate in afara
    n_=n;w=ap(T,np.asarray(v,float));f=np.asarray(f,np.int64);P=w[f];c=np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]);vs=np.einsum('ij,ij->i',P[:,0]-w.mean(0),c).sum()
    if vs<0: f=f[:,::-1];c=-c
    if n_ is None: return w,f,norm(w,f)
    q=n_@np.linalg.inv(T[:3,:3]);q/=np.linalg.norm(q,axis=1,keepdims=True)
    if (c*q[f[:,0]]).sum()<0: q=-q
    return w,f,q
def rar(v,f,tinta):
    if len(f)<=tinta: return np.asarray(v,float),np.asarray(f,np.int64)
    a,b=fs.simplify(np.ascontiguousarray(v,np.float32),np.ascontiguousarray(f,np.int32),target_count=int(tinta),agg=4);return a.astype(float),b.astype(np.int64)
if __name__=='__main__':
    F={};A={};N={}
    for q in('tras','tras_ve','tras_nc','tras_se'): A.update(pickle.load(open(W+f'out/{q}.pkl','rb')))
    for sd in 'sd':
        for i,r in pickle.load(open(W+f'out/net_{sd}.pkl','rb')).items():
            if i in S and S[i]['g']=='th' or i=='thalamus-'+sd: N[i]=r
    N.update(pickle.load(open(W+'out/tras_hp.pkl','rb')))
    lipsa=[i for i in [*A,*N] if i not in S];print('fara pereche in atlas',lipsa)
    def arie(v,f): P=np.asarray(v)[f];return np.linalg.norm(np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]),axis=1).sum()/2
    for i,r in A.items():
        if i in N or i not in S: continue
        a=arie(r['v'],r['f']);v,f=rar(r['v'],r['f'],max(1500,min(a*{'ventriculus-tertius':9}.get(i,7),42000)));w,f,n=corp(v,f);m=dict(v=w,f=f,n=n,vol=r['vol'],src='E',fid='S');b=i[:-2]
        if b in INTREG: m['ao']=umbra(v,f)
        F[S[i]['la'].replace(')',''),LS[S[i].get('s')]]=m
    for i,r in N.items():
        if i not in S: continue
        b=i[:-2];v,f=np.asarray(r['v'],float),np.asarray(r['f'],np.int64)
        w,f,n=corp(v,f,r['n']);m=dict(v=w,f=f,n=n,vol=r['vol'],ao=np.ones(len(v)))
        if 'd' in r: m['dist']=r['d']
        if b in INTREG: m.update(ao=umbra(v,f),src='E',fid='S')
        else: m['fis']='nuclei-parti'
        F[S[i]['la'].replace(')',''),LS[S[i].get('s')]]=m
    pickle.dump(F,open(W+'out/rep_zw_nuclei.pkl','wb'));print(len(F),sum(len(m['f']) for m in F.values()),{k[0][:20]+k[1]:len(m['f']) for k,m in F.items() if len(m['f'])>9000})
