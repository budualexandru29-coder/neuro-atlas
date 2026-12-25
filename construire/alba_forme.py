# Formele 3D ale regiunilor corectate de alba_cor.py, desenate fara sa se rupa in bucati la netezire -> out/rep_zu_alba-{s,d}.pkl. Ruleaza dupa alba_cor.py
import sys,os,re,pickle;sys.path.insert(0,'/home/user/w/scripts');sd=sys.argv[1]
import neted
from neted import *
import citire,json
from citire import S
from skimage.graph import route_through_array
neted.h=h=.5;q=json.load(open(citire.D+'irm.json'));O=np.array(q['org'],float);L=np.load(W+'out/Lw.npy',mmap_mode='r');SI={'s':'l','d':'r'};R={};T_=np.array(json.load(open(citire.D+'atlas.json'))['meta']['T']).reshape(3,4)
# pasul de netezire (mm), grosimea legaturii (mm)
CFG_={'corpus-callosum':(1.1,1.6),'forceps-minor':(1.5,2.2),'forceps-major':(1.3,2.),'tapetum':(.75,1.3),'fasciculus-uncinatus':(1.2,1.9),'cingulum':(1.1,1.6),'capsula-externa':(.55,.9),'capsula-extrema':(.55,.9),'substantia-alba-lobi-parietalis':(.8,0),'substantia-alba-lobi-frontalis':(.8,0),'substantia-alba-basalis':(.7,0),'substantia-alba-insulae':(.7,0),'substantia-alba-lobi-temporalis':(.8,0),'capsula-interna-crus-posterius':(1.1,1.6)} # raza 0: bucatile lobului (lame ale girurilor) raman despartite, cum sunt in harta
from rep_n import simp
def usor(phi,o,r,q=.38): # foitele subtiri: aceeasi forma, cu mai putine triunghiuri
    v,f=simp(r['v'],r['f'],int(len(r['f'])*q));v=np.asarray(v,float);f=np.asarray(f,np.int64);x=((v-o)/h)[:,::-1].T;g=np.gradient(gf(phi,1.));return v,f,un(-np.stack([mc(d,x,order=1,mode='nearest') for d in g],1))[:,::-1]
def legate(phi,M,raza): # bucatile rupte de netezire se leaga pe drumul cel mai gros prin masca de plecare
    for _ in range(12):
        l,c=label(phi>0,np.ones((3,3,3)));s=np.bincount(l.ravel());s[0]=0
        if c<2: break
        o_=[a for a in np.argsort(-s) if s[a]>0]
        if s[o_[1]]<60: phi=np.where((l>0)&(l!=o_[0]),-.2,phi);break
        a=l==o_[0];b=l==o_[1];cost=np.where(M,1+4/(1+E(M)),40.);i0=np.array(np.unravel_index(np.where(b,E(~a),1e9).argmin(),a.shape));i1=np.array(np.unravel_index(np.where(a,((np.indices(a.shape)-i0[:,None,None,None])**2).sum(0),1e12).argmin(),a.shape))
        T,_c=route_through_array(cost,i0,i1,geometric=True);tr=np.zeros(a.shape,bool);tr[tuple(np.array(T).T)]=True;say('   leg',len(T)*h,'mm');f=raza-E(~tr);k=.8;phi=np.maximum(phi,f)+np.maximum(k-np.abs(phi-f),0)**2/(4*k)
    return phi
for nume,(sg,raza) in CFG_.items():
    i=nume+'-massa-alba-'+sd;k,s=next((k+1,s) for k,s in enumerate(S) if s['id']==i);M=np.asarray(L==k);nz=[np.flatnonzero(M.any(tuple(b for b in range(3) if b!=a))) for a in range(3)];lo=[max(0,a[0]-8) for a in nz];sl=tuple(slice(p,a[-1]+9) for p,a in zip(lo,nz));M=M[sl];n=np.array(M.shape);M=np.pad(M,[(0,int(x%2)) for x in n]);v0=M.sum()*h**3
    l,c=label(M,np.ones((3,3,3)));s_=np.bincount(l.ravel());s_[0]=0;M=s_[l]>(.02*s_.max() if raza else 240);phi=net(M,sg,1 if sg<1 else 2);phi=legate(phi,M,raza) if raza else phi;r=intreg(phi,O+h*np.array(lo[::-1]),1 if sg<1 else 2)
    if sg<1 and not raza: r['v'],r['f'],r['n']=usor(phi,O+h*np.array(lo[::-1]),r,.07)
    elif sg<1: r['v'],r['f'],r['n']=usor(phi,O+h*np.array(lo[::-1]),r)
    P=r['v']@T_[:,:3].T+T_[:,3];N_=un(r['n']@np.linalg.inv(T_[:,:3]));f=r['f'];f=f[:,::-1] if np.linalg.det(T_[:,:3])<0 else f
    if (np.cross(P[f[:,1]]-P[f[:,0]],P[f[:,2]]-P[f[:,0]])*N_[f[:,0]]).sum()<0: N_=-N_
    R[(s['la'].replace(')',''),SI[sd])]=dict(v=P,f=f,n=N_,vol=round(float(v0)));say(i,'harta',round(v0),'forma',round((phi>0).sum()*h**3),'bucati',label(phi>0)[1],'fete',len(f))
pickle.dump(R,open(W+f'out/rep_zu_alba-{sd}.pkl','wb'))
