import sys;sys.path.insert(0,'/home/user/w/scripts')
import os;os.environ.setdefault('ATLAS','/home/user/w/ex/atlas3/')
import numpy as np,re
from citire import S,ia
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components,dijkstra
I={s['id']:s for s in S}
def comp(P,f): u,iv=np.unique(P.round(2),axis=0,return_inverse=True);F=iv.ravel()[f];k,l=connected_components(coo_matrix((np.ones(len(F)*2),(F[:,:2].T.ravel(),F[:,1:].T.ravel())),shape=(len(u),)*2),directed=False);return [u[l==q] for q in range(k)],u,F,l
def linie(P,f,start=None,pas=4.): # linia centrala a fiecarei bucati: distanta geodezica de la un capat, medie pe inele
    cs,u,F,l=comp(P,f);O=[]
    for q in range(len(cs)):
        k=np.flatnonzero(l==q);
        if len(k)<8: continue
        e=np.r_[F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]];e=e[l[e[:,0]]==q];m={a:b for b,a in enumerate(k)};mm=np.full(len(u),-1);mm[k]=np.arange(len(k));a,b=mm[e[:,0]],mm[e[:,1]];w=np.linalg.norm(u[e[:,0]]-u[e[:,1]],axis=1);G=coo_matrix((w,(a,b)),shape=(len(k),)*2).tocsr()
        s0=0 if start is None else np.linalg.norm(u[k]-start,axis=1).argmin();d=dijkstra(G,directed=False,indices=s0)
        if start is None: s0=d.argmax();d=dijkstra(G,directed=False,indices=s0)
        t=(d//pas).astype(int);O.append((len(k),[(u[k][t==j].mean(0).round(1).tolist(),np.ptp(u[k][t==j],axis=0).max().round(1)) for j in range(t.max()+1) if (t==j).any()]))
    return O
if __name__=='__main__':
    pas=float(sys.argv[1])
    for i in sys.argv[2:]:
        P,f=ia(I[i])[:2];print('==',i)
        for n,L in linie(np.asarray(P,float),np.asarray(f),pas=pas): print(' bucata',n,'puncte',len(L),' '.join(f'({a[0]:.1f},{a[1]:.0f},{a[2]:.1f})'+(f'!{r}' if r>pas*2.5 else '') for a,r in L)[:900])
