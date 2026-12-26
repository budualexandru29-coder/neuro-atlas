# A doua corectare a nervilor: traiecte prin canalele osoase ale craniului, ordinea IX/X la bulb, vagul si nervul laringeu recurent, simpaticul de la C2 la coccige, ganglionii spinali L3-S5,
# plexul lombar cu un nivel mai jos, safenul, rusinosul, ramurile fasciculului medial. Reperele osoase si vasculare sunt citite din plasele modelului de referinta (Z-Anatomy, vezi os.py) -> out/rep_zy_nervi.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts')
import os;os.environ['ATLAS']='/home/user/w/ex/atlas3/'
import numpy as np,pickle,re
from citire import S,ia
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components,dijkstra
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d as g1
W='/home/user/w/';I={s['id']:s for s in S};SI={'s':'l','d':'r'};un=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9);A_=np.asarray
def normale(P,f): c=np.cross(P[f[:,1]]-P[f[:,0]],P[f[:,2]]-P[f[:,0]]);u,iv=np.unique(P.round(3),axis=0,return_inverse=True);iv=iv.ravel();n=np.zeros_like(u);[np.add.at(n,iv[f[:,k]],c) for k in range(3)];return un(n)[iv]
def tub(pts,r0,r1=None,k=10,pas=1.): # tub neted prin puncte, cu capete rotunjite
    p=A_(pts,float);r1=r0 if r1 is None else r1;t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1)**.8)];n0=max(3,int(np.linalg.norm(np.diff(p,axis=0),axis=1).sum()/pas)+1);q=np.linspace(0,t[-1],n0*3);C=CubicSpline(t,p,bc_type='natural')(q) if len(p)>2 else p[0]+(p[1]-p[0])*(q/t[-1])[:,None];d=np.r_[0,np.cumsum(np.linalg.norm(np.diff(C,axis=0),axis=1))];n=max(3,int(np.ceil(d[-1]/pas))+1);q=np.linspace(0,d[-1],n);C=np.stack([np.interp(q,d,C[:,a]) for a in range(3)],1);r=r0+(r1-r0)*q/d[-1] if np.isscalar(r0) else np.interp(q/d[-1],np.linspace(0,1,len(r0)),r0)
    T=un(np.gradient(C,axis=0));u=un(np.cross(T[0],[0,0,1.] if abs(T[0,2])<.9 else [1.,0,0]));rin=[(0,-1,.95,.3),(0,-1,.7,.72)]+[(j,1,0,1) for j in range(n)]+[(n-1,1,.7,.72),(n-1,1,.95,.3)];U=[u];V=[];N=[]
    for j in range(1,n): u=un(u-T[j]*(u@T[j]));U.append(u)
    for j,e,a,b in rin: x=U[j];y=np.cross(T[j],x);an=np.arange(k)*2*np.pi/k;d_=np.cos(an)[:,None]*x+np.sin(an)[:,None]*y;V.append(C[j]+T[j]*e*a*r[j]+d_*b*r[j]);N.append(un(d_*b+T[j]*e*a))
    m=len(rin);V=np.concatenate(V+[[C[0]-T[0]*r[0]],[C[-1]+T[-1]*r[-1]]]);N=np.concatenate(N+[[-T[0]],[T[-1]]]);F=[]
    for a in range(m-1):
        for b in range(k): c=(b+1)%k;F+=[(a*k+b,a*k+c,(a+1)*k+b),(a*k+c,(a+1)*k+c,(a+1)*k+b)]
    for b in range(k): c=(b+1)%k;F+=[(m*k,c,b),((m-1)*k+b,(m-1)*k+c,m*k+1)]
    F=np.array(F)
    if (np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]])*N[F].sum(1)).sum()<0: F=F[:,::-1]
    return V,F,N
def bila(c,r,ax=(0,1,0),n=12): # ganglion: elipsoid cu axa lunga ax, r=(raza lunga, raza scurta)
    ax=un(A_(ax,float));e1=un(np.cross(ax,[0,0,1.] if abs(ax[2])<.9 else [1.,0,0]));e2=np.cross(ax,e1);th=np.linspace(0,np.pi,n+1)[1:-1];ph=np.arange(n)*2*np.pi/n;d=np.concatenate([np.cos(t)*ax+np.sin(t)*(np.cos(ph)[:,None]*e1+np.sin(ph)[:,None]*e2) for t in th]+[[ax],[-ax]]);l=d@ax;q=d-l[:,None]*ax;V=A_(c)+l[:,None]*ax*r[0]+q*r[1];N=un(l[:,None]*ax/r[0]+q/r[1]);m=n-1;F=[]
    for a in range(m-1):
        for b in range(n): c_=(b+1)%n;F+=[(a*n+b,a*n+c_,(a+1)*n+b),(a*n+c_,(a+1)*n+c_,(a+1)*n+b)]
    for b in range(n): c_=(b+1)%n;F+=[(m*n,c_,b),((m-1)*n+b,(m-1)*n+c_,m*n+1)]
    F=np.array(F)
    if (np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]])*N[F].sum(1)).sum()<0: F=F[:,::-1]
    return V,F,N
G={};SCH=set()
def buc(i): # bucatile structurii
    if i not in G:
        P,f=ia(I[i])[:2];P=A_(P,float);f=A_(f);n=normale(P,f);u,iv=np.unique(P.round(2),axis=0,return_inverse=True);F=iv.ravel()[f];k,l=connected_components(coo_matrix((np.ones(len(F)*2),(F[:,:2].T.ravel(),F[:,1:].T.ravel())),shape=(len(u),)*2),directed=False);lf=l[F[:,0]];G[i]=[]
        for q in range(k):
            g=f[lf==q]
            if len(g): a,b=np.unique(g,return_inverse=True);G[i].append((P[a],b.reshape(-1,3),n[a]))
    return G[i]
def axa(B,A=None,pas=2.5): # linia centrala: distanta geodezica de la un capat; intoarce t pe varfuri, C(t), raza(t)
    P,f,_=B;u,iv=np.unique(P.round(2),axis=0,return_inverse=True);iv=iv.ravel();F=iv[f];e=np.r_[F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]];w=np.linalg.norm(u[e[:,0]]-u[e[:,1]],axis=1);M=coo_matrix((w,(e[:,0],e[:,1])),shape=(len(u),)*2).tocsr();d=dijkstra(M,directed=False,indices=0);d=np.where(np.isfinite(d),d,0);s=d.argmax();d=dijkstra(M,directed=False,indices=s);d=np.where(np.isfinite(d),d,0)
    e2=np.linspace(0,d.max(),max(4,int(d.max()/pas)+1));C=np.array([(u*np.exp(-((d-t)/pas)**2)[:,None]).sum(0)/np.exp(-((d-t)/pas)**2).sum() for t in e2]);C=g1(C,1,axis=0,mode='nearest');T_=un(np.gradient(C,axis=0));pp=lambda t,c,h:(lambda q:np.linalg.norm(q-(q@h)[:,None]*h,axis=1))(u[np.abs(d-t)<pas*.8]-c);r=np.array([np.median(np.sort(x)[:max(3,int(len(x)*.8))]) if len(x)>2 else np.nan for x in(pp(t,c,h) for t,c,h in zip(e2,C,T_))]);r=np.where(np.isfinite(r),r,np.nanmedian(r));r=np.minimum(r,1.6*np.median(r));return d[iv],e2,C,np.clip(r,.2,6)
def gaseste(i,*Q): # bucata cea mai apropiata de toate punctele
    B=buc(i);s=[sum(np.linalg.norm(b[0]-A_(q),axis=1).min() for q in Q) for b in B];k=int(np.argmin(s));return k,s[k]
def adauga(i,*T): buc(i);G[i]+=list(T);SCH.add(i)
def scoate(i,Q): k,s=gaseste(i,Q);assert s<3,(i,Q,s);b=G[i].pop(k);SCH.add(i);return b
def refa(i,A,B,pts,capat=False,r=None,k=10): # portiunea dintre A si B este inlocuita cu un tub prin pts; capat: B este capatul liber, nu se mai leaga
    j,s=gaseste(i,A,B);assert s<9,(i,A,B,s);P,f,n=G[i][j];t,e,C,R=axa(G[i][j]);ta,tb=(e[np.linalg.norm(C-A_(q),axis=1).argmin()] for q in(A,B));inv=ta>tb;lo,hi=min(ta,tb),max(ta,tb)
    if capat: lo,hi=((ta,1e9) if not inv else (-1e9,ta))
    x=(t>lo)&(t<hi);f2=f[~x[f].any(1)];L=lambda q:np.stack([np.interp(q,e,C[:,c]) for c in range(3)],-1);z=(-1 if not inv else 1)*2.2;ra=float(np.interp(ta,e,R));rb=float(np.interp(tb,e,R))
    w=x[f].any(1);tv=t[f[w]] if w.any() else np.array([ta]);cap_a=(min(tv.min(),ta) if not inv else max(tv.max(),ta))+z*.4;cap_b=(max(tv.max(),tb) if not inv else min(tv.min(),tb))-z*.4 # fetele lungi scoase la margini se acopera cu tub nou, pe linia veche
    sir=lambda a_,b_:[L(v) for v in np.linspace(a_,b_,max(2,int(abs(b_-a_)/3)+1))]
    q=sir(cap_a,ta)+[A_(p,float) for p in pts]+([] if capat else sir(tb,cap_b))
    q=[q[0]]+[b for a,b in zip(q[:-1],q[1:]) if np.linalg.norm(a-b)>.35];T=tub(q,ra if r is None else r,(ra if capat else rb) if r is None else r,k=k)
    if len(f2): a,b=np.unique(f2,return_inverse=True);G[i][j]=(P[a],b.reshape(-1,3),n[a]);G[i].append(T)
    else: G[i][j]=T
    SCH.add(i);return T
def pct(i,Q): b=np.concatenate([q[0] for q in buc(i)]);d=np.linalg.norm(b-A_(Q),axis=1);return b[d<d.min()+1.2].mean(0) # punctul de pe structura cel mai apropiat de Q
exec(open('/home/user/w/scripts/nervi2_date.py').read())
R={}
for i in sorted(SCH):
    B=G[i];o=np.cumsum([0]+[len(b[0]) for b in B]);R[I[i]['la'].replace(')',''),SI.get(I[i]['s'],'m')]=dict(v=np.concatenate([b[0] for b in B]),f=np.concatenate([b[1]+a for b,a in zip(B,o)]),n=np.concatenate([b[2] for b in B]),**NOTE.get(i[:-2] if i[-2:] in('-s','-d') else i,{}))
for i in STERSE: R[I[i]['la'].replace(')',''),SI.get(I[i]['s'],'m')]=None
R['noi']=NOI;pickle.dump(R,open(W+'out/rep_zy_nervi.pkl','wb'))
pickle.dump({i:(np.concatenate([b[0] for b in G[i]]),np.concatenate([b[1]+a for b,a in zip(G[i],np.cumsum([0]+[len(b[0]) for b in G[i]]))])) for i in SCH}|{r['la']+'-'+(r['side'].replace('l','s').replace('r','d')):(r['v'],r['f']) for r in NOI},open('/tmp/tr/nou.pkl','wb'));print('schimbate',len(SCH),'noi',len(NOI))
