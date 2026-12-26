# Arterele creierului asezate in lichid: linia centrala a fiecarei artere este trasa neted (contur activ) spre cel mai apropiat spatiu subarahnoidian vazut pe scanarea la 0,2 mm (santuri, fisuri, suprafata);
# cerebeloasele raman sub cort si pe suprafata cerebelului, cerebrala posterioara trece deasupra cortului. Ramurile perforante urmeaza trunchiul din care pleaca. -> out/rep_zz_vase.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts')
import os,re,glob;os.environ['ATLAS']='/home/user/w/ex/atlas4/'
from common import *
from citire import S,ia
import edt as edt_
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components,dijkstra
from scipy.ndimage import map_coordinates,gaussian_filter as gf,label,zoom
from scipy.spatial import cKDTree as KD
W='/home/user/w/';OX=np.array([-98.05,-134.05,-72.05]);h=.4;un=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9)
U=np.load(W+'ex/u200.npy',mmap_mode='r');u=np.asarray(U[::2,::2,::2]);C=np.ascontiguousarray(gf(u.astype(np.float32),.6)<62);n=C.shape;z,y,x=[OX[2-i]+h*np.arange(n[i]) for i in range(3)]
Hc=np.load(W+'out/cort_H.npy');YY,XX=np.meshgrid(y,x,indexing='ij');HZ=map_coordinates(Hc,[(YY-(-107.5)).ravel(),(XX-(-72)).ravel()],order=1,mode='nearest').reshape(YY.shape);zona=(YY<-40+0*XX)|((np.abs(XX)>17)&(YY<-22))
sus=z[:,None,None]>np.where(zona,HZ+1.2,-99)[None];jos=z[:,None,None]<np.where(zona,HZ+.5,99)[None];pat=zona[None]&(z[:,None,None]>HZ[None]+.5)&(z[:,None,None]<HZ[None]+1.9) # stratul dintre cort si fata bazala a lobilor occipital si temporal
def camp(M): return np.clip(gf((edt_.edt(np.ascontiguousarray(~M),parallel=4)-edt_.edt(np.ascontiguousarray(M),parallel=4)).astype(np.float32)*h,.8),-6,25).astype(np.float16) # + in tesut
def inchis(M,r): d=edt_.edt(np.ascontiguousarray(~M),parallel=4)*h;D=d<=r;return ~(edt_.edt(np.ascontiguousarray(D),parallel=4)*h<=r)
O=np.array([-72,-107.5,-69.]);from oase_craniu import masti
L,f_=masti();ID_={i+1:(s['id'],s['g']) for i,s in enumerate(S)};k=[i for i,(a,g) in ID_.items() if g in('cbl','cbn') or 'cerebell' in a or g in('ms','bs')];cb=np.isin(L,k)&~f_;l,_=label(cb);c=np.bincount(l.ravel());c[0]=0;cb=l==c.argmax()
Fx=np.load(W+'out/coasa_X.npy');ZZ,Y1=np.meshgrid(z,y,indexing='ij');XF=map_coordinates(Fx,[(ZZ-O[2]).ravel(),(Y1-O[1]).ravel()],order=1,mode='nearest').reshape(ZZ.shape)
ix=[np.clip(np.round((q-O[2-i])/.5).astype(int),0,cb.shape[i]-1) for i,q in enumerate((z,y,x))];CB=cb[np.ix_(*ix)];cx=np.isin(L,[0]+[i for i,(a,g) in ID_.items() if g[:2]=='cx'])[np.ix_(*ix)];med=(np.abs(x[None,None]-XF[:,:,None])<.8)&cx&(ZZ<78)[:,:,None]&(ZZ>-30)[:,:,None] # santul dintre emisfere, si unde peretii lui se ating
C|=med;F={'gen':camp(C),'sus':camp((C&sus)|pat)};CB=inchis(CB,2.4);F['jos']=camp((edt_.edt(np.ascontiguousarray(CB),parallel=4)*h<.25)&jos);print('campuri',flush=True)
def tri(V,q): # interpolare triliniara doar in punctele cerute
    q=np.clip(q,0,np.array(V.shape)[:,None]-1.001);i=q.astype(int);f=q-i;o=0
    for a in(0,1):
        for b in(0,1):
            for c in(0,1): o=o+V[i[0]+a,i[1]+b,i[2]+c].astype(np.float32)*np.abs(1-a-f[0])*np.abs(1-b-f[1])*np.abs(1-c-f[2])
    return o
def esant(k,p,g=False):
    q=((p-OX)/h)[:,::-1].T
    if not g: return tri(F[k],q)
    e=np.eye(3)*1.;return np.stack([tri(F[k],q+e[:,[a]])-tri(F[k],q-e[:,[a]]) for a in(2,1,0)],-1)

PERF='striat|thalam|perfor|pontin|hypothal|choroid|chorioid|labyrinth|communicans-post|spinalis';FIX='carotis|basilaris|vertebral|ophthalm|mening|subclav|arcus|truncus-br|spinalis'
AR=[s for s in S if s['g']=='ar' and not s.get('ln')];ST=[];BK=[]
for s in AR: # statii: inelele de varfuri la aceeasi distanta geodezica, pe fiecare ramura
    P,f=ia(s)[:2];P=np.asarray(P,float);f=np.asarray(f);p=ap(Ti,P)
    if p[:,2].max()<-75 or p[:,2].min()>200: continue
    uq,iv=np.unique(P.round(2),axis=0,return_inverse=True);iv=iv.ravel();q=ap(Ti,uq);Fq=iv[f];e=np.r_[Fq[:,[0,1]],Fq[:,[1,2]],Fq[:,[2,0]]];w=np.linalg.norm(q[e[:,0]]-q[e[:,1]],axis=1)+1e-6;M=sp.coo_matrix((w,(e[:,0],e[:,1])),shape=(len(q),)*2).tocsr();nc,lb=connected_components(M,directed=False);ring=np.zeros(len(q),int);gd=np.zeros(len(q))
    for c in range(nc):
        k=np.flatnonzero(lb==c);d=dijkstra(M,directed=False,indices=k[0])[k];s0=k[np.argmax(d)];d=dijkstra(M,directed=False,indices=s0)[k];gd[k]=d;ring[k]=(d/1.6).astype(int)
    same=(ring[e[:,0]]==ring[e[:,1]]);M2=sp.coo_matrix((np.ones(same.sum()),(e[same,0],e[same,1])),shape=(len(q),)*2);ns,ls=connected_components(M2,directed=False)
    cen=np.stack([np.bincount(ls,q[:,a],ns)/np.bincount(ls,minlength=ns) for a in range(3)],-1);r=np.bincount(ls,np.linalg.norm(q-cen[ls],axis=1),ns)/np.bincount(ls,minlength=ns);ee=np.unique(np.sort(np.c_[ls[e[~same,0]],ls[e[~same,1]]],1),axis=0)
    b=sum(len(a['cen']) for a in ST);ST.append(dict(id=s['id'],s=s,cen=cen,r=np.minimum(r,2.6),e=ee+b,b=b,q=q,iv=iv,ls=ls,f=f,P=P))
C0=np.concatenate([a['cen'] for a in ST]);RZ=np.concatenate([a['r'] for a in ST]);own=np.concatenate([np.full(len(a['cen']),i) for i,a in enumerate(ST)]);E=np.concatenate([a['e'] for a in ST]);N=len(C0)
# legaturile dintre structuri: statii care se ating
T_=KD(C0);J=[(i,j) for i,j in T_.query_pairs(4.) if own[i]!=own[j] and np.linalg.norm(C0[i]-C0[j])<RZ[i]+RZ[j]+.5]
cp=connected_components(sp.coo_matrix((np.ones(len(E)),(E[:,0],E[:,1])),shape=(N,N)),directed=False)[1]
J+=[(i,j) for i,j in T_.query_pairs(4.) if own[i]==own[j] and cp[i]!=cp[j] and np.linalg.norm(C0[i]-C0[j])<RZ[i]+RZ[j]+.3];J=np.array(J);print('statii',N,'muchii',len(E),'legaturi',len(J))
names=np.array([ST[o]['id'] for o in own]);is_=lambda r:np.array([bool(re.search(r,a)) for a in names]);fix=is_(FIX);perf=is_(PERF)&~fix;inf=is_('cerebelli');sup=is_('cerebri-posterior|occipital')
fam=np.where(inf,2,np.where(sup&(C0[:,1]<-36),1,0));cimp=['gen','sus','jos']
wa=np.where(fix,8.,np.where(perf,.05,.0));wl=np.where(fix|perf,0,1.) # ancora, atractie
edges=np.r_[E,J];wt=np.r_[np.full(len(E),1.),np.full(len(J),1.2)];Lp=sp.coo_matrix((np.r_[wt,wt],(np.r_[edges[:,0],edges[:,1]],np.r_[edges[:,1],edges[:,0]])),shape=(N,N)).tocsr();dg=np.asarray(Lp.sum(1)).ravel();Lp=sp.diags(dg)-Lp
Lp=Lp+.6*(Lp@Lp) # intindere si incovoiere
ro=np.array([re.sub('-[sd]$','',a) for a in names]);u=np.zeros((N,3));tau=.6;A=sp.identity(N)*(1/tau)+sp.diags(wa)+1.6*Lp
from scipy.sparse.linalg import splu
lu=splu(A.tocsc())
def sd(p): d=np.zeros(N);[d.__setitem__(fam==k,esant(c,p[fam==k])) for k,c in enumerate(cimp) if (fam==k).any()];return d
def gr(p): d=np.zeros((N,3));[d.__setitem__(fam==k,esant(c,p[fam==k],True)) for k,c in enumerate(cimp) if (fam==k).any()];return un(d)
cer=np.where(inf,.35,np.minimum(.5*RZ,.7));rap=lambda t,p:print(t,'in tesut >1mm',((sd(p)>1)&(wl>0)).sum(),'din',int(wl.sum()),'max',sd(p)[wl>0].max().round(1))
cis=(np.abs(C0[:,0])<26)&(C0[:,1]>-48)&(C0[:,1]<26)&(C0[:,2]<8);DEP=np.where(cis,50.,cer+.35) # la suprafata artera sta lipita de creier, nu pluteste; in cisternele bazei ramane unde este
rap('inainte',C0)
for it in range(420):
    p=C0+u;d=sd(p);g=gr(p);pas=(np.clip(d+cer,0,1.2)-np.clip(-d-DEP,0,1.)*.8)*wl;tn=u/tau-(pas[:,None]*g)*1.5
    u=np.stack([lu.solve(tn[:,a]) for a in range(3)],-1)
rap('dupa',C0+u);p=C0+u;d=sd(p);k=(wl>0)&~cis;print('plutesc >2mm',(d[k]<-2).sum(),'>3mm',(d[k]<-3).sum(),'inainte',(sd(C0)[k]<-2).sum())
for a in np.unique(names[wl>0]):
    k=names==a;m=(d[k]>1).mean()
    if m>.08 or d[k].max()>2.5: print(' ',a,'>1mm',round(m*100),'% max',d[k].max().round(1),'la',p[k][d[k].argmax()].round(0),'mutat max',np.linalg.norm(u[k],axis=1).max().round(1))
R={};mx=np.linalg.norm(u,axis=1)
for a in ST:
    k=slice(a['b'],a['b']+len(a['cen']))
    if mx[k].max()<.12 or re.search(FIX,a['id']): continue
    # deplasarea varfurilor: medie a statiilor vecine, dupa distanta, ca suprafata sa ramana neteda
    cen,uu=a['cen'],u[k];ee=a['e']-a['b'];nb=[[i] for i in range(len(cen))];[(nb[i].append(j),nb[j].append(i)) for i,j in ee];mm=max(map(len,nb));NB=np.array([q+[q[0]]*(mm-len(q)) for q in nb]);q=a['q'];I_=NB[a['ls']];dd=np.linalg.norm(q[:,None]-cen[I_],axis=2);w=np.exp(-(dd/1.3)**2)+1e-9
    for j in range(1,mm): w[:,j]*=(I_[:,j]!=I_[:,0])
    q2=q+(uu[I_]*w[...,None]).sum(1)/w.sum(1)[:,None];v=ap(T,q2)[a['iv']];f=a['f'];cr=np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]);nn=np.zeros_like(a['q']);[np.add.at(nn,a['iv'][f[:,c]],cr) for c in range(3)]
    s=a['s'];R[s['la'].replace(')',''),{'s':'l','d':'r'}.get(s['s'],'m')]=dict(v=v,f=f,n=un(nn)[a['iv']])
# artera spinala posterioara pleaca din cerebeloasa posteroinferioara, langa bulb
A_=np.asarray;exec('def tub('+open(W+'scripts/nervi2.py').read().split('def tub(')[1].split('def bila(')[0])
for sd,sg in(('s',-1),('d',1)):
    pi=next(a for a in ST if a['id']=='arteria-inferior-posterior-cerebelli-'+sd);k=slice(pi['b'],pi['b']+len(pi['cen']));pc=p[k];s=next(s for s in S if s['id']=='arteria-spinalis-posterior-'+sd);P,f=ia(s)[:2];v=ap(Ti,np.asarray(P,float));st=v[v[:,2]>v[:,2].max()-1.5].mean(0)
    j=np.argmin(np.linalg.norm(pc-(st+[sg*5,4.5,6]),axis=1));Q=np.linspace(pc[j],st-[0,0,1.2],9)
    for _ in range(60):
        d=esant('gen',Q);Q[1:-1]-=un(esant('gen',Q,True))[1:-1]*np.clip(d[1:-1]+.6,0,.3)[:,None];Q[1:-1]=.5*Q[1:-1]+.25*(Q[:-2]+Q[2:])
    v2,f2,n2=tub(Q[::2],.5,.62,k=10);b=ap(T,v2);P=np.asarray(P,float);cr=np.cross(P[f[:,1]]-P[f[:,0]],P[f[:,2]]-P[f[:,0]]);uq,iv=np.unique(P.round(3),axis=0,return_inverse=True);iv=iv.ravel();nn=np.zeros_like(uq);[np.add.at(nn,iv[f[:,c]],cr) for c in range(3)]
    R[s['la'].replace(')',''),{'s':'l','d':'r'}[sd]]=dict(v=np.r_[P,b],f=np.r_[f,f2+len(P)],n=np.r_[un(nn)[iv],un(ap(T,v2+n2*.5)-b)]);print('spinala',sd,'din',pc[j].round(1),'la',st.round(1),'in tesut',esant('gen',Q).max().round(2))
pickle.dump(R,open(W+'out/rep_zz_vase.pkl','wb'));print('schimbate',len(R))
