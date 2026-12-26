# Scoarta (din scanare) atinge pe alocuri fata interna a craniului (alt subiect, asezat pe acelasi cap): osul se retrage local pana la scoarta, cu ambele fete, iar miscarea se stinge pe cativa milimetri. -> out/rep_zzzzz_oase.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');import os;os.environ['ATLAS']='/home/user/w/ex/atlas6/';sys.argv=['x']
from common import *
import pickle,re
from scipy.spatial import cKDTree as KD
src=open('/home/user/w/scripts/rep_zzzz_baza.py').read().split('\n');un=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9);A_=np.asarray
from citire import S,ia
def bloc(n): # o functie luata din rep_zzzz_baza.py
    i=[k for k,l in enumerate(src) if l.startswith('def '+n+'(')][0];j=i+1
    while src[j].startswith((' ','\t')): j+=1
    return '\n'.join(src[i:j])
exec(bloc('esant'));exec(bloc('intra'))
# scoarta este cea de acum (site/data), oasele cele dinaintea acestui pas
import importlib.util;os.environ['ATLAS']='/home/user/w/site/data/';sp_=importlib.util.spec_from_file_location('acum','/home/user/w/scripts/citire.py');AC=importlib.util.module_from_spec(sp_);sp_.loader.exec_module(AC)
CX={s['id']:s for s in AC.S};R={}
for os_,ids in (('os-sphenoidale',('polus-temporalis-s','polus-temporalis-d','planum-polare-s','gyrus-temporalis-superior-s')),('os-frontale',('gyrus-frontalis-inferior-pars-orbitalis-d','gyrus-frontalis-inferior-pars-orbitalis-s','gyri-orbitales-d','gyrus-rectus-s')),('os-temporale-d',('gyrus-temporalis-inferior-d',)),('os-occipitale',('polus-occipitalis-s',))):
    s=next(q for q in S if q['id']==os_);P,f=ia(s)[:2];P=A_(P,float).copy();f=A_(f);P0=P.copy();uq,iv=np.unique(P.round(3),axis=0,return_inverse=True);iv=iv.ravel();P=uq.copy();g=iv[f]
    Q=np.concatenate([(lambda v,t:np.concatenate([v,v[t].mean(1)]))(A_(AC.ia(CX[i])[0],float),AC.ia(CX[i])[1]) for i in ids])
    for pas in range(6):
        Q_=Q[(Q>P.min(0)-1).all(1)&(Q<P.max(0)+1).all(1)];m=intra(Q_,P,g);q=Q_[m]
        if not len(q): break
        E,N=esant(P,g,.4);d,j=KD(E).query(q);b=E[j];v=(q-b)*(1+.2/np.maximum(d,.15))[:,None]
        if pas in(0,5): print(os_,'pas',pas,'puncte',len(q),'adanc',d.max().round(2))
        if d.max()<.12: break
        k=np.flatnonzero(KD(b).query(P)[0]<14);M=np.linalg.norm(v,axis=1);r=np.linalg.norm(P[k][:,None]-b[None],axis=2);w=M[None]*np.exp(-(np.maximum(r-1.5,0)/4)**2);a=w.argmax(1);D=np.zeros_like(P);D[k]=v[a]*(w[np.arange(len(k)),a]/M[a])[:,None]
        e=np.unique(np.sort(np.r_[g[:,[0,1]],g[:,[1,2]],g[:,[2,0]]],1),axis=0);dg=np.maximum(np.bincount(e.ravel(),minlength=len(P)),1)
        for _ in range(2): z=np.zeros_like(D);np.add.at(z,e[:,0],D[e[:,1]]);np.add.at(z,e[:,1],D[e[:,0]]);D=.6*D+.4*z/dg[:,None]
        P=P+D
    v=P[iv];cr=np.cross(P[g[:,1]]-P[g[:,0]],P[g[:,2]]-P[g[:,0]]);n=np.zeros_like(P);[np.add.at(n,g[:,c],cr) for c in range(3)];mm=np.linalg.norm(P-uq,axis=1);print('  mutat',int((mm>.05).sum()),'varfuri, cel mult',mm.max().round(1),'mm')
    n0=ia(s,True);R[s['la'].replace(')',''),{'s':'l','d':'r'}.get(s['s'],'m')]=dict(v=v.astype(np.float32),f=f,n=un(n)[iv].astype(np.float32))
# ce trece pe langa osul mutat si pe langa cel de sub cerebel: portiunea atinsa se da la o parte
exec(bloc('intins'));LA=lambda i:(CX[i]['la'].replace(')',''),{'s':'l','d':'r'}.get(CX[i]['s'],'m'))
def impinge(i,o,raza=9.,c=None,marg=.25,s=3.):
    B=R[LA(o)] if LA(o) in R else dict(zip('vf',AC.ia(CX[o])[:2]));V=A_(B['v'],float);F=A_(B['f']);E,N=esant(V,F,.4);K=KD(E);q0=pickle.load(open('/home/user/w/out/rep_zzzzz_artere.pkl','rb')).get(LA(i));P,f=(q0['v'],q0['f']) if q0 else ia(next(q for q in S if q['id']==i))[:2];P=A_(P,float);uq,iv=np.unique(P.round(3),axis=0,return_inverse=True);iv=iv.ravel();P=uq.copy();g=iv[A_(f)];x0=0
    for pas in range(8):
        z=np.flatnonzero(K.query(P)[0]<12) if pas==0 else z;q=P[z];d,j=K.query(q);b=intra(q,V,F);x=np.where(b,d+marg,np.maximum(marg-d,0));x0=x0 or x.max()
        if x.max()<.06: break
        v=un(np.where(b[:,None],E[j]-q,q-E[j]));v=np.where((d<.08)[:,None],N[j],v)
        for k in np.array_split(np.arange(len(z)),1): P[z]=q+intins(q,v*x[:,None],s)
    cr=np.cross(P[g[:,1]]-P[g[:,0]],P[g[:,2]]-P[g[:,0]]);n=np.zeros_like(P);[np.add.at(n,g[:,c_],cr) for c_ in range(3)];R[LA(i)]=dict(v=P[iv].astype(np.float32),f=A_(f),n=un(n)[iv].astype(np.float32));print(' ',i,'din',o,x0.round(2),'->',x.max().round(2),'mutat',np.linalg.norm(P-uq,axis=1).max().round(1))
impinge('nervus-ophthalmicus-s','os-sphenoidale');impinge('anulus-tendineus-communis-s','os-sphenoidale',marg=.1,s=2.);impinge('arteria-inferior-posterior-cerebelli-d','os-occipitale')
pickle.dump(R,open('/home/user/w/out/rep_zzzzz_oase.pkl','wb'));print(list(R))
