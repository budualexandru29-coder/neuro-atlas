# Nervii intercostali: treceau prin coaste (pana la 2 mm) si intrau in stern (pana la 4,5 mm). Traseul se muta in santul de pe marginea de jos a coastei, spre interior, si se opreste la marginea sternului, unde da ramura cutanata anterioara.
# Nervul toracic lung se departeaza de coasta 1.  -> out/rep_zzzzz_intercostali.pkl
import sys,os;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba'];os.environ['ATLAS']='/home/user/w/ex/atlas9/'
from common import *
from citire import S,ia
from perforata import finala
import trimesh
from scipy.spatial import cKDTree as KD
from scipy.sparse.csgraph import connected_components as cc
import scipy.sparse as sp
D={s['id']:s for s in S};A_=np.asarray;R={};un=lambda a:a/np.maximum(np.linalg.norm(a,axis=-1,keepdims=True),1e-9)
class Os:
    def __init__(s,L_,n=8):
        P=[];N=[]
        for i in L_: m=trimesh.Trimesh(*[A_(x) for x in ia(D[i])[:2]],process=False);p,k=trimesh.sample.sample_surface(m,int(m.area*n),seed=1);P.append(p);N.append(m.face_normals[k])
        s.P=np.vstack(P);s.N=np.vstack(N);s.K=KD(s.P)
    def sd(s,v):
        d,j=s.K.query(v,k=7);t=((v[:,None]-s.P[j])*s.N[j]).sum(2);return np.where((t<0).sum(1)>=5,-d[:,0],d[:,0])
def tub(C_,r,k=8): # tub nou in jurul liniei, cu capete
    T_=un(np.gradient(C_,axis=0));nx=un(np.cross(T_[0],[0,1.,0.1]));V=[];N=[]
    a=np.linspace(0,2*np.pi,k,endpoint=False)
    for p,t,q in zip(C_,T_,r): nx=un(nx-t*(nx@t));ny=np.cross(t,nx);w=np.cos(a)[:,None]*nx+np.sin(a)[:,None]*ny;V.append(p+w*q);N.append(w)
    m=len(C_);F=[(i*k+j,i*k+(j+1)%k,(i+1)*k+j) for i in range(m-1) for j in range(k)]+[(i*k+(j+1)%k,(i+1)*k+(j+1)%k,(i+1)*k+j) for i in range(m-1) for j in range(k)]
    V=np.concatenate(V+[C_[:1]-T_[:1]*r[0]*.5,C_[-1:]+T_[-1:]*r[-1]*.5]);N=np.concatenate(N+[-T_[:1],T_[-1:]]);F+=[(m*k,(j+1)%k,j) for j in range(k)]+[(m*k+1,(m-1)*k+j,(m-1)*k+(j+1)%k) for j in range(k)];F=np.array(F)
    s_=(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]])*N[F].mean(1)).sum(1);F[s_<0]=F[s_<0][:,::-1];return V,F,N
for c,sg in(('s',1),('d',-1)):
    r=finala('Nervi intercostales',{'s':'l','d':'r'}[c],'rep_zzzzz_intercostali');v=A_(r['v'],float);f=A_(r['f'],np.int64);l=cc(sp.coo_matrix((np.ones(len(f)*2),(np.r_[f[:,0],f[:,1]],np.r_[f[:,1],f[:,2]])),(len(v),)*2),directed=False)[1]
    CO=Os(['costae-et-cartilagines-costales-'+c]+['vertebra-thoracica-t%d'%k for k in range(1,13)]);ST=Os(['sternum']);VV=[];FF=[];NN=[];n0=0
    for q in np.unique(l):
        i=np.flatnonzero(l==q);assert (len(i)-2)%8==0 and i[-1]-i[0]==len(i)-1,(q,len(i));w=v[i];m=(len(i)-2)//8;RI=w[:m*8].reshape(m,8,3);C_=RI.mean(1);rz=np.linalg.norm(RI-C_[:,None],axis=2).mean(1)
        if abs(np.diff(C_,axis=0)).max()>12: RI=w[2:].reshape(m,8,3);C_=RI.mean(1);rz=np.linalg.norm(RI-C_[:,None],axis=2).mean(1)
        if np.hypot(C_[0,0],C_[0,2]+60)>np.hypot(C_[-1,0],C_[-1,2]+60) and C_[0,2]>C_[-1,2]: C_=C_[::-1];rz=rz[::-1]
        L_=np.r_[0,np.cumsum(np.linalg.norm(np.diff(C_,axis=0),axis=1))];u=np.arange(0,L_[-1],1.);C_=np.c_[[np.interp(u,L_,C_[:,a]) for a in range(3)]].T;rz=np.interp(u,L_,rz);s0=CO.sd(C_);st=ST.sd(C_)
        k=len(C_) # capatul din fata se opreste la marginea sternului
        while k>30 and (st[k-1]<rz[k-1]+.8 or (st[:k].min()<rz[k-1]+.8 and k-1>st[:k].argmin()-3 and st[k-3:k].min()<3)): k-=1
        C0=C_[:k].copy();rz=rz[:k];P=C0.copy();ax=np.array([0,0,5.])
        for it in range(60):
            s_=CO.sd(P);lip=np.maximum(rz+.35-s_,0)
            if lip.max()<.03: break
            inn=un((ax-P)*[1,0,1]);dr=un(inn*.75+np.array([0,-1.,0])*.65);E=dr*np.minimum(lip,1.)[:,None]*.8
            w_=np.exp(-.5*((np.arange(-12,13))/3.5)**2);w_/=w_.sum();G=np.stack([np.convolve(np.pad(E[:,a],12,mode='edge'),w_,'valid') for a in range(3)],1);n_=np.linalg.norm(G,axis=1,keepdims=True);e_=np.linalg.norm(E,axis=1,keepdims=True);P=P+np.where(e_>n_,E,G)
            if it%4==3: Q=P.copy();Q[1:-1]=(P[:-2]+2*P[1:-1]+P[2:])/4;P=np.where((CO.sd(Q)>rz+.3)[:,None],Q,P)
        for _ in range(12): # neted, fara sa intre inapoi
            Q=P.copy();Q[2:-2]=(P[:-4]+4*P[1:-3]+6*P[2:-2]+4*P[3:-1]+P[4:])/16;P=np.where((CO.sd(Q)>np.minimum(rz+.3,CO.sd(P)))[:,None],Q,P)
        a=np.arange(0,k,2);a=np.r_[a,k-1] if a[-1]!=k-1 else a;V_,F_,N_=tub(P[a],rz[a]);VV.append(V_);FF.append(F_+n0);NN.append(N_);n0+=len(V_);print(c,q,'raza',rz.mean().round(2),'scurtat',len(C_)-k,'mm; adancime inainte',s0.min().round(2),'acum',(CO.sd(P)-rz).min().round(2),'stern',(ST.sd(P)-rz).min().round(2),'mutat max',np.linalg.norm(P-C0,axis=1).max().round(2),'la radacina',np.linalg.norm(P-C0,axis=1)[:25].max().round(2),'pasi',it)
    R[('Nervi intercostales',{'s':'l','d':'r'}[c])]=dict(v=np.concatenate(VV),f=np.concatenate(FF),n=np.concatenate(NN))
pickle.dump(R,open(W+'out/rep_zzzzz_intercostali.pkl','wb'))
