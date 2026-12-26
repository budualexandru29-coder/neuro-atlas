# Trei varfuri ale substantei albe a cerebelului strapungeau fata lobulilor langa pedunculul cerebelos mijlociu drept, la (17,-38,-48), ca niste firimituri albe: varfurile din afara se trag la 0,3 mm sub suprafata.
# -> out/rep_zzzzzz_zc_cbl.pkl     python3 cbl_firimituri.py (dupa punte_lobuli.py) ; apoi pack.py
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *;from scipy.spatial import cKDTree
MD=('Corpus medullare cerebelli, arbor vitae','m');R=pickle.load(open(W+'out/rep_zzzzzz_zb_punte.pkl','rb'));na=len(pickle.load(open(W+'out/cbl_alb2.pkl','rb'))['v']);r=dict(R[MD]);v=np.asarray(r['v'],float).copy();n0=len(v)-na
z=np.load(W+'ex/cbl3_punte.npz');P=z['v'].astype(float);P=ap(Ti,P) if np.abs(P).max()>300 else P;F=z['f'].astype(np.int64);fn=np.cross(P[F[:,1]]-P[F[:,0]],P[F[:,2]]-P[F[:,0]]);n1=np.stack([np.bincount(F.ravel(),np.repeat(fn[:,k],3),len(P)) for k in range(3)],1);n1/=np.maximum(np.linalg.norm(n1,axis=1,keepdims=True),1e-9);n1*=np.sign(np.einsum('ij,ij->',fn,P[F].mean(1)-P.mean(0)))
p=ap(Ti,v[:n0]);k=np.flatnonzero(np.linalg.norm(p-[17,-38,-48.5],axis=1)<6);T3=cKDTree(P)
def semn(q): d,j=T3.query(q,k=6);w=1/(d+.05);m=(n1[j]*w[...,None]).sum(1);return (np.einsum('ijk,ijk->ij',q[:,None]-P[j],n1[j])*w).sum(1)/w.sum(1),m/np.linalg.norm(m,axis=1,keepdims=True)
for _ in range(3):
    e,m=semn(p[k]);s=np.maximum(e+.3,0);print('varfuri mutate',int((s>0).sum()),'cel mult',s.max().round(2),'mm; afara raman',int((e>0).sum()));p[k]-=m*s[:,None]
v[k]=ap(T,p[k]);r['v']=v.astype(np.float32);pickle.dump({MD:r},open(W+'out/rep_zzzzzz_zc_cbl.pkl','wb'))
