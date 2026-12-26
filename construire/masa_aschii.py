# Bucatile mici, desprinse, ale regiunilor de substanta alba (sub 170 mm3 si sub 18% din regiune) trec la regiunea vecina cu care au cea mai mare suprafata de contact. Dupa masa_forme.py -> out/rep_zx_masa-{s,d}.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts')
import pickle,numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components as cc
from scipy.spatial import cKDTree as KD
W='/home/user/w/'
for sd in 'sd':
    fn=W+f'out/rep_zx_masa-{sd}.pkl';R=pickle.load(open(fn,'rb'));P=[]
    for k,r in R.items():
        if not isinstance(r,dict) or 'f' not in r: continue
        v,f=np.asarray(r['v'],float),np.asarray(r['f'],np.int64);u,i=np.unique(np.round(v,3),axis=0,return_inverse=True);g=i.ravel()[f]
        n,l=cc(coo_matrix((np.ones(len(g)*2),(np.r_[g[:,0],g[:,1]],np.r_[g[:,1],g[:,2]])),shape=(len(u),)*2),directed=False);lf=l[g[:,0]];t=u[g]-u.mean(0)
        V=np.bincount(lf,np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2]))/6,n);mic=(V>=0)&(V<170)&(V<.18*V.max());P+=[(k,lf==j,V[j]) for j in np.flatnonzero(mic)]
    if not P: print(sd,'nimic');continue
    muta={}
    for k,q,_ in P: muta.setdefault(k,[]).append(q)
    ramas={}
    for k,r in R.items():
        if not isinstance(r,dict) or 'f' not in r: continue
        f=np.asarray(r['f'],np.int64);z=np.zeros(len(f),bool);[np.logical_or(z,q,out=z) for q in muta.get(k,[])];ramas[k]=f[~z]
    T={k:KD(np.asarray(R[k]['v'],float)[np.unique(f)]) for k,f in ramas.items() if len(f)};dat={}
    for k,q,vol in P:
        r=R[k];f=np.asarray(r['f'],np.int64)[q];p=np.asarray(r['v'],float)[np.unique(f)]
        s={c:np.exp(-(t.query(p,distance_upper_bound=4)[0]/.6)**2).sum() for c,t in T.items() if c!=k};c=max(s,key=s.get) if max(s.values())>1 else None
        print(sd,k[0],round(vol,1),'->',c and c[0]);dat.setdefault(c,[]).append((k,f)) if c and vol>1 else None
    for k in muta: # regiunea ramasa
        r=R[k];f=ramas[k];u,i=np.unique(f,return_inverse=True);N=len(r['v']);R[k]={a:(np.asarray(b)[u] if isinstance(b,np.ndarray) and len(b)==N and a!='f' else b) for a,b in r.items()};R[k]['f']=i.reshape(-1,3)
    R0=pickle.load(open(fn,'rb'))
    for c,L in dat.items():
        if c is None: continue
        r=R[c];N=len(r['v']);cols={a:[np.asarray(b)] for a,b in r.items() if isinstance(b,np.ndarray) and len(b)==N and a!='f'};F=[np.asarray(r['f'],np.int64)];o=N
        for k,f in L:
            u,i=np.unique(f,return_inverse=True);[cols[a].append(np.asarray(R0[k][a])[u]) for a in cols];F.append(i.reshape(-1,3)+o);o+=len(u)
        r.update({a:np.concatenate(b) for a,b in cols.items()});r['f']=np.concatenate(F)
    pickle.dump(R,open(fn,'wb'))
