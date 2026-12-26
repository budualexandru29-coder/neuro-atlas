# Capatul nervilor intercostali si al ramurilor simpatice ramane lipit de radacinile spinale dupa mutarea lor din os: deplasare locala, stinsa in 3 mm -> out/rep_zzzzzz_v_legaturi.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *
import pickle,glob
from scipy.spatial import cKDTree as KD
from scipy.sparse.csgraph import connected_components as cc
import scipy.sparse as sp
OUT=W+'out/rep_zzzzzz_v_legaturi.pkl';U={}
for p in sorted(glob.glob(W+'out/rep_*.pkl')):
    if p==OUT: continue
    for k,v in pickle.load(open(p,'rb')).items():
        if k!='noi' and k[0].replace(')','').lower() in('nervi intercostales','radices anteriores nervorum spinalium','nervi sympathici'): U[(k[0].lower(),k[1])]=(k,v,p)
print([(k,v[2][-30:]) for k,v in U.items()])
O={}
def lipeste(ce,de_ce,prag,maxd):
    for l in 'lr':
        A=U.get((ce,l)) if (ce,l) not in O else (O[(ce,l)][0],O[(ce,l)][1],'');B=O[(de_ce,l)][1:2]+(0,) if (de_ce,l) in O else U[(de_ce,l)][1:]
        if A is None: print('lipseste',ce,l);continue
        k,r=A[0],dict(A[1]);v=np.asarray(r['v'],float).copy();f=np.asarray(r['f']);b=np.asarray(B[0]['v'],float);K=KD(b)
        _,iv=np.unique(v.round(3),axis=0,return_inverse=True);iv=iv.ravel();g=iv[f];n=iv.max()+1;c=cc(sp.coo_matrix((np.ones(2*len(g)),(np.r_[g[:,0],g[:,1]],np.r_[g[:,1],g[:,2]])),shape=(n,n)),directed=False)[1][iv]
        for q in np.unique(c):
            w=np.where(c==q)[0];d,j=K.query(v[w]);i=d.argmin()
            if prag<d[i]<maxd:
                a=v[w[i]];t=b[j[i]]-a;v[w]+=t*(1-.1/d[i])*np.exp(-(np.linalg.norm(v[w]-a,axis=1)/3)**2)[:,None];print(ce,l,a.round(0),'gol',d[i].round(2),'->',K.query(v[w])[0].min().round(2))
        r['v']=v.astype(np.float32);r.pop('ao',None);O[(ce,l)]=(k,r)
lipeste('nervi intercostales','radices anteriores nervorum spinalium',.25,2.)
lipeste('nervi sympathici','nervi intercostales',.3,1.5)
pickle.dump({k:r for k,r in O.values()},open(OUT,'wb'))
