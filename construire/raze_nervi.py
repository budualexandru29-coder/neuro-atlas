# Raza locala a unui nerv sau vas: bila inscrisa tangenta in fiecare varf (folosit de grosimi.py)
import sys;sys.path.insert(0,'/home/user/w/scripts')
import numpy as np,scipy.sparse as sp
from scipy.spatial import cKDTree as KD
def sudat(v): # varfurile suprapuse unite; intoarce punctele unice si indicele fiecarui varf
    u,i=np.unique(np.round(v,2),axis=0,return_inverse=True);i=i.ravel();P=np.zeros((len(u),3));np.add.at(P,i,v);return P/np.bincount(i)[:,None],i
def normale(P,F):
    n=np.zeros_like(P);k=np.cross(P[F[:,1]]-P[F[:,0]],P[F[:,2]]-P[F[:,0]])
    for a in range(3): np.add.at(n,F[:,a],k)
    return n/np.linalg.norm(n,axis=1).clip(1e-12)[:,None]
def vecini(P,F):
    e=np.r_[F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]];M=sp.coo_matrix((np.ones(2*len(e)),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),(len(P),)*2).tocsr();M.data[:]=1;return M
def raze(P,F,n,rmax=8.,it=3):
    c=P[F].mean(1);Q=np.r_[P,c,(P[F[:,0]]+P[F[:,1]])/2,(P[F[:,1]]+P[F[:,2]])/2,(P[F[:,2]]+P[F[:,0]])/2];r=np.full(len(P),rmax);t=KD(Q)
    for i,v in enumerate(P):
        j=t.query_ball_point(v-n[i]*min(3.,rmax),rmax+.5);d=v-Q[j];s=(d*n[i]).sum(1);q=(d**2).sum(1);k=(s>.6*np.sqrt(q))&(q>1e-3) # numai peretele din fata, nu si laturile vecine ale inelului
        if k.any(): r[i]=min(rmax,(q[k]/(2*s[k])).min())
    M=vecini(P,F)
    for _ in range(it): # mediana vecinilor: ramificatiile si capetele nu strica raza
        r=np.array([np.median(r[np.r_[i,M.indices[M.indptr[i]:M.indptr[i+1]]]]) for i in range(len(P))])
    return r,M
