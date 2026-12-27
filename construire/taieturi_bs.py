# Fetele de taietura ale trunchiului, lipite exact de marginile pieselor. Un relief mic (oliva, piramida, tuberculii...) se decupeaza ca o lentila: fata lui de la suprafata, coborata in tesut cu o adancime
# care porneste de la zero pe contur; intre mezencefal, punte si bulb fata este o membrana intinsa pe conturul lor comun. Inlocuieste `taieturi.py bs` -> out/tai_bs.npz
import sys;sys.path.insert(0,'/home/user/w/scripts')
import os;os.environ.setdefault('ATLAS','/home/user/w/site/data/')
_b=sys.argv[:];sys.argv=['x','nimic']
from taieturi import *
import citire
from citire import S,ia
from scipy.spatial import Delaunay
from skimage.measure import points_in_poly
ID={s['id']:i for i,s in enumerate(S)}
ADA={'basis-pedunculi':5.,'pyramis':4.,'oliva':4.5,'lamina-tecti':4.5,'fossa-interp':2.6,'sulcus-basil':2.2,'decussatio':2.4,'tuberculum':2.4,'eminentia':1.8,'area-vest':2.,'colliculus-f':2.,'striae':1.3,'trigonum':1.2,'area-post':1.}
ids=[i for i,s in enumerate(S) if s['g']=='bs'];mari=[ID[a] for a in('mesencephalon','pons','medulla-oblongata')];mici=[i for i in ids if i not in mari]
import taieturi as _t;_ia=_t.ia
def ia_(s,*k): # pedunculul are si o parte plina (pedunculi_forme.py), inchisa; fata de taietura se intinde numai pe marginea reliefului
    r=_ia(s,*k)
    if not s['id'].startswith('basis-pedunculi'): return r
    from scipy.sparse.csgraph import connected_components as cc_
    P,f=np.asarray(r[0]),np.asarray(r[1]);_,iq=np.unique(np.round(P,2),axis=0,return_inverse=True);iq=iq.ravel();fq=iq[f];n=iq.max()+1;_,c=cc_(sp.coo_matrix((np.ones(2*len(f)),(np.r_[fq[:,0],fq[:,1]],np.r_[fq[:,1],fq[:,2]])),(n,n)),directed=False)
    e=np.sort(np.r_[fq[:,[0,1]],fq[:,[1,2]],fq[:,[2,0]]],1);ue,m=np.unique(e,axis=0,return_counts=True);nd=np.bincount(c[ue[:,0]],m==1,c.max()+1);cf=c[fq[:,0]];k=nd[cf]>8;print('relief',s['id'],'fete',int(k.sum()),'din',len(f));g,h=np.unique(f[k],return_inverse=True);return (P[g],h.reshape(-1,3),*[np.asarray(x)[g] if np.ndim(x) and len(x)==len(P) else x for x in r[2:]])
_t.ia=ia_;V,F,L,B=bucati(ids);_t.ia=_ia
u,iv=np.unique(np.round(V,2),axis=0,return_inverse=True);iv=iv.ravel();FU=iv[F];LF=L[F[:,0]];ok=(FU[:,0]!=FU[:,1])&(FU[:,1]!=FU[:,2])&(FU[:,0]!=FU[:,2]);FU=FU[ok];LF=LF[ok]
def vecini(n,f): e=np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]];A=sp.csr_matrix((np.ones(len(e)*2),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),(n,n));A.data[:]=1;return sp.diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A
def normale(p,f): c=np.cross(p[f[:,1]]-p[f[:,0]],p[f[:,2]]-p[f[:,0]]);n=np.stack([np.bincount(f.ravel(),np.repeat(c[:,a],3),len(p)) for a in range(3)],1);return n/np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-9)
NU=normale(u,FU);A_=vecini(len(u),FU);Vm=u.mean(0)
if np.einsum('ij,ij->',u[FU].mean(1)-Vm,np.cross(u[FU[:,1]]-u[FU[:,0]],u[FU[:,2]]-u[FU[:,0]]))<0: NU=-NU # spre exterior
for _ in range(12): NU=NU*.5+.5*(A_@NU)
NU/=np.maximum(np.linalg.norm(NU,axis=1,keepdims=True),1e-9)
pi_=[set() for _ in u]
for f,l in zip(FU,LF):
    for a in f: pi_[a].add(int(l))
GR=[('mesencephalon','basis','fossa','lamina'),('pons','sulcus-b'),('medulla','oliva','pyramis','decussatio','trigonum','area-post','tuberculum')];GR=[{i for i in ids if S[i]['id'].startswith(g)} for g in GR]
def plan(a,b): # hotarul dintre doua parti mari, cu reliefurile lor: planul potrivit si abaterea neteda de la plan
    k=np.array([bool(GR[a]&s) and bool(GR[b]&s) for s in pi_]);P=u[k];c=P.mean(0);w=np.linalg.svd(P-c)[2];w=w*np.sign(w[2,2]);x=(P-c)@w[:2].T;z=(P-c)@w[2];th=np.arctan2(x[:,1],x[:,0]);print('unghiuri acoperite',np.histogram(np.degrees(th),bins=12,range=(-180,180))[0],'intindere',np.ptp(P,axis=0).round(1))
    f=lambda q:np.stack([q[:,0]*0+1,q[:,0],q[:,1],q[:,0]**2,q[:,0]*q[:,1],q[:,1]**2,q[:,0]**3,q[:,0]**2*q[:,1],q[:,0]*q[:,1]**2,q[:,1]**3],1)/[1,10,10,100,100,100,1e3,1e3,1e3,1e3];M_=f(x);t=np.linalg.solve(M_.T@M_+np.eye(10)*.02*len(P)*np.r_[0,.01,.01,.1,.1,.1,1,1,1,1],M_.T@z);say('plan',S[mari[a]]['id'],S[mari[b]]['id'],c.round(1),w[2].round(2),'abatere',np.abs(z).max().round(2),'dupa netezire',np.abs(z-M_@t).max().round(2));
    from scipy.interpolate import RBFInterpolator
    q_,ii=np.unique(np.round(x/.35),axis=0,return_index=True);rb=RBFInterpolator(x[ii],(z-M_@t)[ii],kernel='linear',smoothing=.05,neighbors=40);hh=lambda y:f(y)@t+np.clip(rb(np.asarray(y)),-2.5,2.5)
    return c,w,lambda q:(q-c)@w[2]-hh((q-c)@w[:2].T),cKDTree(P),hh
from skimage.measure import find_contours
BD=[np.load(X+f) for f in('bulb_dep.npz','crus_dep.npz')];BD={k:np.concatenate([b[k] for b in BD]) for k in 'qd'};KB=cKDTree(BD['q']) # suprafata bulbului (bulb_fata.py) si a pedunculului (crus_fata.py), mutate pe scanare
_q=np.load(X+'rel2.npz');DD=_q['D'].astype(np.float32);oD=_q['o']
PL=[plan(0,1),plan(1,2)]
def mz(p): r=np.full(len(p),mari[1]);r[PL[0][2](p)>0]=mari[0];r[PL[1][2](p)<0]=mari[2];return r
Vo=[];Fo=[];Pa=[];k0=0
def pune(v,f,a,b):
    global k0
    q,g=np.unique(f,return_inverse=True);Vo.append(v[q]);Fo.append(g.reshape(-1,3)+k0);Pa.append((min(a,b),max(a,b),len(f)));k0+=len(q)
for i in mici:
    f=FU[LF==i];q,g=np.unique(f,return_inverse=True);g=g.reshape(-1,3);p=u[q];n=NU[q];e=np.sort(np.r_[g[:,[0,1]],g[:,[1,2]],g[:,[2,0]]],1);ue,c=np.unique(e,axis=0,return_counts=True);b=np.zeros(len(q),bool);b[ue[c==1].ravel()]=True
    m=ue[c==1];ln=np.concatenate([p[m[:,0]]*(1-t)+p[m[:,1]]*t for t in(0,.33,.67)]);s=cKDTree(ln).query(p)[0];D=next(v for k,v in ADA.items() if S[i]['id'].startswith(k));D=min(D,1.5*max(s.max(),.2));t=np.clip(s/D,0,1);dl=D*np.sqrt(1-(1-t)**2);x=p-n*dl[:,None];A2=vecini(len(q),g)
    for it in range(30): y=A2@x;x=np.where(b[:,None],p,x+(.55 if it%2==0 else -.5)*(y-x))
    if S[i]['id'].startswith('lamina-tecti'): # suprafata ei este adanc scobita la mijloc, iar lentila iesea prin spate: aici fata este membrana intinsa pe contur, tinuta la cel putin 1 mm sub suprafata
        li=np.flatnonzero(~b);I_=sp.eye(len(q)).tocsr()-A2;from scipy.sparse.linalg import splu;lu=splu(I_[li][:,li].tocsc());rs=-(I_[li][:,b]@p[b]);x=p.copy();x[li]=np.stack([lu.solve(np.asarray(rs[:,z]).ravel()) for z in range(3)],1)
        kp=cKDTree(p);_z=np.load(X+'apeduct_perete.npz');Pq,Nq=_z['p'],_z['n']/np.linalg.norm(_z['n'],axis=1,keepdims=True);kq=cKDTree(Pq) # fata ramane in spatele apeductului
        for it in range(40):
            d_,j_=kp.query(x[li],k=5);pw=1/(d_+.1)**2;h=((np.einsum('ijk,ijk->ij',p[j_]-x[li][:,None],n[j_])*pw).sum(1)/pw.sum(1));lip=(np.minimum(1.,.8*s[li])-h).clip(0,.4);nm_=(n[j_]*pw[...,None]).sum(1);nm_/=np.maximum(np.linalg.norm(nm_,axis=1,keepdims=True),1e-9);x[li]-=nm_*lip[:,None]
            y=A2@x;x[li]=x[li]+.3*(y-x)[li]
            d_,j_=kq.query(x[li],k=5);h=np.einsum('ijk,ijk->ij',Pq[j_]-x[li][:,None],Nq[j_]).mean(1);k_=(d_[:,0]<3.5)&(h<.5);x[li[k_]]-=(Nq[j_].mean(1)*(.5-h).clip(0,.5)[:,None])[k_]
        d_,j_=kp.query(x[li],k=5);h=np.einsum('ijk,ijk->ij',p[j_]-x[li][:,None],n[j_]).mean(1);print('lama: adancimea fetei sub suprafata',np.quantile(h,[0,.05,.5,1]).round(2))
    r=mz(x[g].mean(1))
    for a,gr_ in zip(mari,GR):
        if i in gr_: r[:]=a
    # o piesa sta aproape toata pe un organ: fata se imparte numai daca trece clar peste hotar
    for a in mari:
        if (r==a).mean()>.9: r[:]=a
    for a in np.unique(r): pune(x,g[r==a],i,a)
    say(S[i]['id'],'adancime',round(float(dl.max()),1),{S[a]['id'][:5]:int((r==a).sum()) for a in np.unique(r)})
for (a,b),(c,w,fi,Tb,h_) in zip(((0,1),(1,2)),PL):
    gx=np.arange(-26,26.01,.2);XX,YY=np.meshgrid(gx,gx);y_=np.stack([XX.ravel(),YY.ravel()],1);p=c+y_@w[:2]+h_(y_)[:,None]*w[2];d_,j_=KB.query(p,k=4);pw=1/(d_+.05)**2;dp=((BD['d'][j_]*pw[...,None]).sum(1)/pw.sum(1,keepdims=True))*np.clip((6-d_[:,:1])/3,0,1);cd=mc(DD,((p-dp-oD)/.2)[:,::-1].T,order=1,cval=-6.).reshape(XX.shape);k_=max(find_contours(cd,0.),key=len);x=np.stack([k_[:,1],k_[:,0]],1)*.2-26;x=x[:-1];R_=c+x@w[:2]+h_(x)[:,None]*w[2]
    d_=np.r_[0,np.cumsum(np.linalg.norm(np.diff(np.r_[R_,R_[:1]],axis=0),axis=1))];n_=int(d_[-1]/.22);R_=np.stack([np.interp(np.arange(n_)*d_[-1]/n_,d_,np.r_[R_,R_[:1]][:,z]) for z in range(3)],1)
    dd,jj=Tb.query(R_);z=dd<.6;R2=np.where(z[:,None],Tb.data[jj],R_);x=(R_-c)@w[:2].T;rez=((R2-c)@w[2]-h_(x))*0;gx=np.stack(np.meshgrid(np.arange(x[:,0].min(),x[:,0].max(),.45),np.arange(x[:,1].min(),x[:,1].max(),.45)),-1).reshape(-1,2);gx=gx[points_in_poly(gx,x)];gx=gx[cKDTree(x).query(gx)[0]>.3];y=np.r_[x,gx];t=Delaunay(y).simplices;t=t[points_in_poly(y[t].mean(1),x)];p=np.r_[R_,c+gx@w[:2]+h_(gx)[:,None]*w[2]]
    pune(p,t,mari[a],mari[b]);say('membrana',S[mari[a]]['id'],S[mari[b]]['id'],'contur',len(R_),'mm',round(d_[-1],1),'abatere de la hotarul pieselor, mediana',round(float(np.median(dd)),2),'fete',len(t))
gr=[ia(s) for s in S if s['g'] in('bn','cn')];o=V.min(0)-2;H=.3;n=np.ceil((V.max(0)+2-o)/H).astype(int)+1;w=np.ones(n[::-1],bool)
for a,b in gr: w&=~umple(ap(Ti,a),b,o,n,H)
Vo=np.concatenate(Vo).astype(float);Fo=np.concatenate(Fo);np.savez(W+'out/tai_bs.npz',v=mni(Vo),f=Fo,q=np.clip(camp(w,H,o)(Vo),-3,3),p=np.array(Pa));say('gata',len(Vo),len(Fo),len(Pa))
