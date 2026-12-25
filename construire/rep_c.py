# Lobulii cerebelului ca benzi continue: ordinea lor (I-IV ... X) devine un camp neted pe suprafata, iar granitele sunt liniile lui de nivel -> out/rep_c.pkl, ex/cbl_nou.npz
# In atlasul SUIT fiecare lobul este dintr-o bucata, dar legatura dintre vermis si emisfere trece uneori prin santuri si pe suprafata aparea rupta.
import sys;sys.path.insert(0,'/home/user/w/scripts')
s_=open('/home/user/w/scripts/ex_cbl4.py').read();a_=s_.index("z=np.round(ap(iv,v[:,::-1]");b_=s_.index("from scipy.spatial import cKDTree;kv=")
exec(s_[:b_])
from scipy.sparse.linalg import spsolve
from scipy.sparse.csgraph import connected_components as cc
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree
LOB=['I_IV','V','VI','CrusI','CrusII','VIIb','VIIIa','VIIIb','IX','X'];KO=np.array([-1]+[LOB.index(x.split('|')[0]) if x.split('|')[0] in LOB else -1 for x in K])
o0=KO[l];x_=vm[:,0];h_=o0<0;print("fara lobul",int(h_.sum()));o0[h_]=o0[~h_][cKDTree(vm[~h_]).query(vm[h_])[1]]
ar=np.linalg.norm(np.cross(vb[t[:,1]]-vb[t[:,0]],vb[t[:,2]]-vb[t[:,0]]),axis=1)/2;av=np.zeros(len(v));[np.add.at(av,t[:,i],ar/3) for i in range(3)]
ED=np.unique(np.sort(np.r_[t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]],1),axis=0);dl=np.linalg.norm(vb[ED[:,0]]-vb[ED[:,1]],axis=1)
def graf(m,w=None): e=ED[m];w=np.ones(len(e)) if w is None else w[m];return sp.coo_matrix((np.r_[w,w],(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),shape=(len(v),)*2).tocsr()
def insule(o): # bucatile fiecarui lobul: (lobul, arie, centru)
    k,c=cc(graf(o[ED[:,0]]==o[ED[:,1]]),False);q=np.bincount(c,av,k);return c,q
def raport(o,n):
    c,q=insule(o);print(n,{x:[int(a) for a in sorted((q[j] for j in np.unique(c[o==i])),reverse=True) if a>=1] for i,x in enumerate(LOB)},flush=True)
S=np.eye(10,dtype=np.float32)[o0]
for _ in range(16): S=.3*S+.7*(M@S)
o=S.argmax(1);raport(o,'initial')
# petele mici iau eticheta vecinilor
for _ in range(6):
    c,q=insule(o);mic=q[c]<25
    if not mic.any(): break
    Z=np.eye(10,dtype=np.float32)[o];Z[mic]=0
    for _ in range(60): Z[mic]=(M@Z)[mic]
    o[mic]=Z[mic].argmax(1)
raport(o,'fara pete')
do=abs(o[ED[:,0]]-o[ED[:,1]]);xm=abs(x_[ED].mean(1));lg=(do<=1)|((do==2)&(xm<22)) # unde ordinea sare mai mult (hilul), granita ramane cum este
g=graf(lg,dl);b=np.unique(ED[(do>0)&lg]);b2=np.unique(ED[(do==2)&lg]);D1=dijkstra(g,indices=b,min_only=True,limit=8);D2=dijkstra(g,indices=b2,min_only=True,limit=9)
lib=(D1<1.6)|(D2<3.4);gg=graf(lg,1/np.maximum(dl,.05));Lp=(sp.diags(np.asarray(gg.sum(1)).ravel())-gg).tocsr();i=np.flatnonzero(lib);f_=np.flatnonzero(~lib);u=o.astype(float)
u[i]=spsolve((Lp[i][:,i]+sp.eye(len(i))*1e-9).tocsc(),-Lp[i][:,f_]@u[f_]);G_=graf(lg);G_=sp.diags(1/np.maximum(np.asarray(G_.sum(1)).ravel(),1))@G_
for _ in range(14): u=.4*u+.6*(G_@u)
on=np.clip(np.round(u),0,9).astype(int);raport(on,'final');print('varfuri schimbate',float((on!=o0).mean()))
np.savez(X+'cbl_nou.npz',v=vm,vechi=o0,nou=on)
# latimea vermisului la fiecare lobul, din atlas
pas=ap(As,np.argwhere(L>0));ll=L[L>0];lat=np.zeros(10)
for j,x in enumerate(LOB):
    if x+'|v' in K: q=pas[ll==K.index(x+'|v')+1];lat[j]=np.percentile(abs(q[:,0]),90)
lat[3]=lat[4];print('latime vermis',dict(zip(LOB,lat.round(1))))
KL=[(x,s) for x in LOB for s in 'lvr' if s!='v' or lat[LOB.index(x)]>0];uw=np.interp(u,range(10),lat)
C=np.stack([-abs(u-LOB.index(x))+.02*np.clip({'v':uw-abs(x_),'l':(-x_-uw) if lat[LOB.index(x)]>0 else -x_,'r':(x_-uw) if lat[LOB.index(x)]>0 else x_}[s],-3,3)*1. for x,s in KL],1).astype(np.float32)
V2,F2,L2=split(vb,t,np.c_[n,ao],C,C.argmax(1));R={}
lk=np.array([LOB.index(x) for x,_ in KL])[L2];mn=np.full(len(V2),99);mx=np.full(len(V2),-1);[(np.minimum.at(mn,F2[:,i],lk),np.maximum.at(mx,F2[:,i],lk)) for i in range(3)];lim=mx>mn # granita intre lobuli, nu intre vermis si emisfera aceluiasi lobul
for k,(x,s) in enumerate(KL):
    q=F2[L2==k];w,i=np.unique(q,return_inverse=True);ro,la,g=NM[('C',x)];print(x,s,len(q));R[la,s]=dict(v=V2[w,:3],f=i.reshape(-1,3),n=V2[w,3:6]/np.maximum(np.linalg.norm(V2[w,3:6],axis=1,keepdims=True),1e-9),ao=np.clip(V2[w,6],.05,1),lim=lim[w])
pickle.dump(R,open(W+'out/rep_c.pkl','wb'));say('gata')
