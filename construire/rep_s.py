# Tractul olfactiv, chiasma cu nervii si tracturile optice, nucleii trigemenului -> out/rep_s.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts')
import rep_t as t_
from rep_t import *
from skimage.measure import marching_cubes
from scipy.ndimage import gaussian_filter,map_coordinates
import fast_simplification as fs
sys.argv=['x','nimic']
from ex_cx import split,adj
import scipy.sparse as sp
F={}
RT=pickle.load(open(W+'out/tub.pkl','rb'))
CX=[r for r in pickle.load(open(W+'out/b_cortex.pkl','rb')) if r['g'] in('cxf','cxl','cxt')]
Vx=np.concatenate([r['v'] for r in CX]);Nx=np.concatenate([r['n'] for r in CX]);tx=cKDTree(Vx)
def sdx(p,k=12): d,i=tx.query(p,k=k);w=1/(d+.05);return (((p[:,None]-Vx[i])*Nx[i]).sum(2)*w).sum(1)/w.sum(1),unit((Nx[i]*w[...,None]).sum(1))
def scoate(c,r,it=60,fix=None): # linia sta lipita de scoarta, in afara ei
    w=np.ones(len(c)) if fix is None else fix
    for _ in range(it):
        s,n=sdx(c);c=c+(np.where(s<r+.1,r+.1-s,0)*.5*w)[:,None]*n;m=c.copy();m[1:-1]=.25*c[:-2]+.5*c[1:-1]+.25*c[2:];c=m
    return c
def camp(caps,k,h=.22,pad=3): # uniune neteda de tuburi: caps = [(linie,raza,turtire (axa,factor) sau None)]
    P=np.concatenate([c for c,_,_ in caps]);lo=P.min(0)-pad;hi=P.max(0)+pad;n=np.ceil((hi-lo)/h).astype(int)+1;g=np.stack(np.meshgrid(*[lo[i]+h*np.arange(n[i]) for i in range(3)],indexing='ij'),-1).reshape(-1,3);acc=np.zeros(len(g))
    for c,r,tu in caps:
        c2,r2=esant(c,r,.35);q=g.copy();cc=c2.copy()
        if tu is not None: # turtire: spatiul este intins pe directia aratata, fata de linie
            d,i=cKDTree(c2).query(g,distance_upper_bound=6);ok=np.isfinite(d);i=np.where(ok,i,0);w=g-c2[i];x=(w*tu[0]).sum(1);w=w+np.outer(x*(tu[1]-1),tu[0]);d=np.where(ok,np.linalg.norm(w,axis=1)-r2[i],6)
        else: d,i=cKDTree(c2).query(g,distance_upper_bound=6);ok=np.isfinite(d);d=np.where(ok,d-r2[np.where(ok,i,0)],6)
        acc+=np.exp(-np.clip(d,-3,6)/k)
    return (-k*np.log(acc+1e-12)).reshape(n),lo,h
def mesh_(f,lo,h,target):
    v,t,_,_=marching_cubes(f,0.);v=v.astype(np.float32);t=t.astype(np.int32)
    if len(t)>target: v,t=fs.simplify(v,t,target_count=target,agg=4)
    G=np.gradient(gaussian_filter(f,.8));n=unit(np.stack([map_coordinates(g,v.T,order=1) for g in G],1));t=t.astype(np.int64)
    if (np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]])*n[t[:,0]]).sum()<0: t=t[:,::-1]
    return v*h+lo,t,n
# ---------- olfactiv ----------
for sd_,m in(('l',1),('r',-1)):
    X=lambda *p:np.array(p,float)*[m,1,1]
    T0_=RT[('Nervus, bulbus et tractus olfactorius',sd_)]['tub'];L=[arc(c)[-1] for c,_ in T0_];c0=T0_[int(np.argmax(L))][0];c0=c0 if c0[0][2]<c0[-1][2] else c0[::-1];fila=[c for (c,_),l in zip(T0_,L) if l<14 and c.mean(0)[2]>45]
    tr=c0[0];bu=c0[-1];c0=esant(c0,np.ones(len(c0)),1.)[0];sf=np.argmin(np.abs(c0[:,2]-66));c0=c0[:sf+1];c0[:,0]=m*np.maximum(m*c0[:,0],3.0)
    w=np.clip((c0[:,2]-c0[0,2])/6,0,1);c1=c0.copy()
    for _ in range(80): # numai in jos: impinsa dupa normala, linia ar sari in santul vecin
        s_,_n=sdx(c1);c1[:,1]-=np.where(s_<1.4,1.4-s_,0).clip(0,1)*.3;c1[:,1]=np.maximum(c1[:,1],c0[:,1]-4);c1[1:-1]=.25*c1[:-2]+.5*c1[1:-1]+.25*c1[2:]
    # tractul ramane sub fata orbitara a scoartei: sub cel mai jos punct al ei din jurul liniei
    jos=Nx[:,1]<-.2;Vj=Vx[jos];tj=cKDTree(Vj[:,[0,2]]);q_=np.array([Vj[i_,1][np.abs(Vj[i_,1]-c[1])<5].min(initial=c[1]+.6) for i_,c in zip(tj.query_ball_point(c1[:,[0,2]],1.3),c1)])
    d_=np.clip(c1[:,1]-(q_-.6),0,3.5);d_=nt(np.maximum.reduce([np.roll(d_,k_) for k_ in range(-3,4)]),3);d_[:3]*=[0,.3,.7];c1[:,1]-=d_;c1[1:-1]=.25*c1[:-2]+.5*c1[1:-1]+.25*c1[2:]
    c0=c1;print('tract',sd_,(c0[::6]).round(1).tolist());a=arc(c0);A_=a[-1];z=A_-a # de la varful bulbului
    r=np.interp(z,[0,1.2,4,8,11.5,14,A_-6,A_],[.5,1.35,1.95,2.0,1.6,1.05,1.1,1.75]);e0=c0[0]
    # triunghiul olfactiv se imparte in striile laterala (spre girusul parahipocampic) si mediala
    la=scoate(cale([e0,e0+X(3,-.4,-2.2),e0+X(7,-1.6,-3.4),e0+X(11,-3.4,-5.5)],.6),.45);me=scoate(cale([e0,e0+X(-2.2,.3,-1.4),e0+X(-4.6,1.2,-1.6)],.6),.4)
    f,lo,h=camp([(c0,r,(np.array([0,1.,0]),1.35)),(la,rp(len(la),(0,1.2),(.35,.65),(1,.3)),(np.array([0,1.,0]),1.3)),(me,rp(len(me),(0,1.1),(.5,.55),(1,.3)),(np.array([0,1.,0]),1.3))],.28,.25);P=[mesh_(f,lo,h,7000)]
    tb_=cKDTree(c0)
    for c in fila: # filetele trec prin lama ciuruita: scurte, subtiri, pornesc de pe fata inferioara a bulbului
        c=c if c[0][1]>c[-1][1] else c[::-1];z=np.clip(c[0][2],c0[-1][2]-9,c0[-1][2]-1.5);b=c0[np.argmin(np.abs(c0[:,2]-z))];dx=np.clip((c[0][0]-b[0]),-1.2,1.2);s=b+[dx,-.6,0];q=cale([s,s+[dx*.4,-1.8,.2],s+[dx*1.1,-3.6,.1+.5*dx],s+[dx*1.3,-5.4,.6*dx]],.7);P.append(tubul(Tub('f',sd_,'nc',q,rp(len(q),(0,.3),(.4,.17),(1,.08)))))
    o=np.cumsum([0]+[len(v) for v,_,_ in P]);F[('Nervus, bulbus et tractus olfactorius',sd_)]=dict(v=np.concatenate([p[0] for p in P]),f=np.concatenate([p[1]+q for p,q in zip(P,o)]),n=np.concatenate([p[2] for p in P]));print('olfactiv',sd_,c0[0].round(1),c0[-1].round(1),len(F[('Nervus, bulbus et tractus olfactorius',sd_)]['f']))
# ---------- chiasma ----------
lgn=[r for r in pickle.load(open(W+'out/b_sub.pkl','rb')) if r['la'].startswith('Corpus geniculatum laterale')]
caps=[];ch=np.array([0,1612.0,11.2])
for sd_,m in(('l',1),('r',-1)):
    X=lambda *p:np.array(p,float)*[m,1,1]
    c,r=RT[('Nervus opticus (II',sd_)]['tub'][0];c=c if c[0][2]<c[-1][2] else c[::-1];i=np.argmax(c[:,2]>27);rest=c[i:];g=[r['v'].mean(0) for r in lgn if r['side']==sd_][0]
    C=np.r_[cale([ch+X(2.6,.1,0),ch+X(3.6,-.1,4.2),rest[0]*.6+(ch+X(3.6,-.1,4.2))*.4+[0,.2,0],rest[0]],.5),rest[1:]];a=arc(C);re=np.interp(a,[0,3,8,30,a[-1]-1.5,a[-1]],[1.7,1.75,1.85,2.0,2.1,1.5]);caps.append((C,re,None))
    BT=RT[('Tractus opticus',sd_)]['bloc'][0][0];Q=[]
    for z in np.arange(4,-19,-4.): q=BT[np.abs(BT[:,2]-z)<2.5]; Q.append(q.mean(0)) if len(q)>4 else None
    print('lgn',sd_,g.round(1),[q.round(1).tolist() for q in Q])
    p1=np.array(X(5.2,1612.4,6.5));P=[ch+X(2.4,.2,-.3),p1]+[q for q in Q if q[2]<2 and q[2]>g[2]+3]+[g*.85+Q[-1]*.15]
    C=cale(P,.6);k=np.argmin(np.linalg.norm(C-p1,axis=1));C=impinge(C,1.15,k);C=nt(C,2);a=arc(C);caps.append((C,np.interp(a,[0,4,10,a[-1]-4,a[-1]],[1.7,1.6,1.5,1.5,1.9]),None));print('tract',sd_,a[-1].round(1))
caps.append((cale([ch+np.array([-2.8,.1,0]),ch,ch+np.array([2.8,.1,0])],.4),np.full(15,2.0)[:len(cale([ch+np.array([-2.8,.1,0]),ch,ch+np.array([2.8,.1,0])],.4))],(np.array([0,1.,0]),1.25)))
f,lo,h=camp(caps,.45,.3);v,t,n=mesh_(f,lo,h,22000)
z=v[:,2];x=v[:,0];ant=z-15.2;post=7.6-z;far=np.abs(x)>9;ant=np.where(far&(z<14),-9,ant);S_=np.full((len(v),5),-50.,np.float32)
S_[:,0]=-np.maximum(ant,post);S_[:,1]=np.where(x>=0,ant,-60);S_[:,2]=np.where(x<0,ant,-60);S_[:,3]=np.where(x>=0,post,-60);S_[:,4]=np.where(x<0,post,-60);lab=S_.argmax(1);V2,F2,L2=split(v,t,n,S_,lab)
for i,k in enumerate([('CH','m'),('Nervus opticus (II','l'),('Nervus opticus (II','r'),('Tractus opticus','l'),('Tractus opticus','r')]):
    u,ix=np.unique(F2[L2==i],return_inverse=True);F[k]=dict(v=V2[u,:3],f=ix.reshape(-1,3),n=unit(V2[u,3:6]));print(k,len(ix)//3)
q=[r for r in pickle.load(open(W+'out/b_sub.pkl','rb')) if 'chiasm' in r['la'].lower()][0];F[(q['la'],q['side'])]=F.pop(('CH','m'))
# ---------- nucleii trigemenului: in Z-Anatomy sunt numiti gresit "radacini" ----------
F['noi']=[]
for key,ro,la in(('Sensory root of trigeminal nerve','Nucleii senzitivi ai trigemenului, principal și spinal (V)','Nuclei sensorii nervi trigemini'),('Motor root of trigeminal nerve','Nucleul motor al trigemenului (V)','Nucleus motorius nervi trigemini')):
    for s_ in 'lr':
        a,b,_=Z('N')[key+'.'+s_];a=warp(a);a,b=fs.simplify(a.astype(np.float32),b.astype(np.int32),target_count=1500 if 'Sens' in key else 500,agg=4);a=a.astype(float);b=b.astype(np.int64)
        F['noi'].append(dict(src='N',key=key,side=s_,ro=ro,la=la,g='cn',v=a,f=b if (np.cross(a[b[:,0]],a[b[:,1]])*a[b[:,2]]).sum()>0 else b[:,::-1],n=None,fid='P',vol=None));print(la,s_,a.min(0).round(),a.max(0).round())
pickle.dump(F,open(W+'out/rep_s.pkl','wb'))
