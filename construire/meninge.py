# Coasa creierului, cortul cerebelului si sinusurile din peretii lor, asezate in spatiul real dintre emisfere si cerebel (din harta de etichete la 0,5 mm) si pe tablia interna a craniului potrivit (oase_craniu.py)
# -> out/rep_zz_meninge.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts')
import os;os.environ['ATLAS']='/home/user/w/ex/atlas3/'
from common import *
from citire import S,ia
from oase_craniu import masti,muta
from linii import linie
import edt as edt_
from scipy.ndimage import map_coordinates,label,gaussian_filter as gf,gaussian_filter1d as g1
from scipy.interpolate import CubicSpline,PchipInterpolator
import scipy.sparse as sp;from scipy.sparse.linalg import spsolve
W='/home/user/w/';O=np.array([-72,-107.5,-69.]);un=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9);A_=np.asarray;P_=lambda *p:np.array(p[0] if len(p)==1 else p,float)
exec(open(W+'scripts/nervi2.py').read().split("def bila(")[0].split("def tub(")[1].join(['def tub(','']))
_tub=tub
def tub(p,*a,**k): # fara puncte dublate
    q=[np.asarray(p[0],float)]
    for t in p[1:]:
        if np.linalg.norm(np.asarray(t,float)-q[-1])>.5: q.append(np.asarray(t,float))
    q[-1]=np.asarray(p[-1],float);return _tub(q,*a,**k)
L,f=masti();G={i+1:s['g'] for i,s in enumerate(S)};ID={i+1:s['id'] for i,s in enumerate(S)}
m=lambda t:np.isin(L,[k for k in G if t(G[k],ID[k])]);cb=m(lambda g,i:g=='cbl' or 'cerebell' in i)&~f;tr=m(lambda g,i:g in('ms','bs','cbn','cn'));l,_=label(cb);c=np.bincount(l.ravel());c[0]=0;cb=l==c.argmax()
# varful culmenului: eticheta ratacita deasupra lui (0,-48,5) nu e cerebel
z=np.arange(L.shape[0])*.5+O[2];y=np.arange(L.shape[1])*.5+O[1];x=np.arange(L.shape[2])*.5+O[0]
cb&=~((z[:,None,None]>2.2)&(np.abs(x)[None,None]<5));cr=(L>0)&~cb&~tr&~f
def neted(D,w,lam): # suprafata neteda (energie de incovoiere) prin datele D cu ponderile w
    a,b=D.shape;n=a*b;d2=lambda k:sp.diags([1.,-2.,1.],[0,1,2],shape=(k-2,k));Q=sp.vstack([sp.kron(d2(a),sp.identity(b)),sp.kron(sp.identity(a),d2(b))]).tocsr();d1=lambda k:sp.diags([-1.,1.],[0,1],shape=(k-1,k));X=sp.kron(d1(a),d1(b));M=sp.diags(w.ravel())+lam*(Q.T@Q+2*X.T@X);return spsolve(M.tocsc(),(w*np.nan_to_num(D)).ravel()).reshape(a,b)
# ---- cortul: inaltimea z(x,y) la mijlocul spatiului dintre varful cerebelului si fundul emisferelor
top=np.where(cb.any(0),z[len(z)-1-cb[::-1].argmax(0)],np.nan);bot_=cr&(z[:,None,None]>np.nan_to_num(top,nan=-48.)[None]);bot=np.where(bot_.any(0),z[bot_.argmax(0)],np.nan)
X2,Y2=np.meshgrid(x,y);D=np.full(top.shape,np.nan);w=np.zeros(top.shape);gol=bot-top;k=gol<7;D[k]=(top+bot)[k]/2+.1;w[k]=1.;k=np.isfinite(top)&~(gol<7)&(np.abs(x)[None]<12);D[k]=top[k]+1.6;w[k]=.6
ne=~(gol<3.5);d_,ix=edt_.edt(np.ascontiguousarray(ne))*.5,None;from scipy.ndimage import distance_transform_edt as _dt;ix=_dt(ne,return_distances=False,return_indices=True);k=ne&(d_<16)&(Y2<-30)&(np.abs(X2)>12);D[k]=np.minimum(((top+bot)/2)[tuple(ix)][k]-.5,-17.);w[k]=.5
k=top<-30;w[k&(gol>4)]=0
w[(Y2>-20)|(np.abs(X2)>66)]*=.3;w[(np.abs(X2)<9)&(Y2>-46)]=0;k=(np.abs(X2)<7)&(Y2<-76);D[k]=np.interp(-Y2[k],[76,99],[-12.8,-17.]);w[k]=.8;s2=slice(0,None,2);H=neted(D[s2,s2],w[s2,s2],6.)
cit=lambda H,a,b:map_coordinates(H,[np.ravel(a),np.ravel(b)],order=1,mode='nearest').reshape(np.shape(a));hz=lambda p:cit(H,p[...,1]-O[1],p[...,0]-O[0])
q=np.stack([X2,Y2],-1);Hf=hz(q);r=Hf-D;k=w>=.6;print('cortul fata de mijlocul spatiului: abatere medie',np.abs(r[k]).mean().round(2),'95%',np.percentile(np.abs(r[k]),95).round(2),'max',np.abs(r[k]).max().round(1))
np.save(W+'out/cort_H.npy',H)
# ---- tablia interna: raze prin oasele potrivite
K=pickle.load(open(W+'out/craniu.pkl','rb'));B=pickle.load(open(W+'out/rep_zz_craniu.pkl','rb'));tri=[]
for k_ in('Os occipitale','Os parietale','Os temporale','Os frontale'):
    for sd in 'lrm':
        if (k_,sd) in B: P=ap(Ti,B[k_,sd]['v']);tri.append(P[B[k_,sd]['f']])
tri=np.concatenate(tri);tc=tri.mean(1)
def raza(o,d,lim=130): # prima fata atinsa
    d=un(d);v=tc-o;t=v@d;k=(t>0)&(np.linalg.norm(v-t[:,None]*d,axis=1)<14);a,b,c=tri[k].transpose(1,0,2);e1,e2=b-a,c-a;p=np.cross(d,e2);dt=(e1*p).sum(1);dt=np.where(np.abs(dt)<1e-12,1e-12,dt);s=o-a;u=(s*p).sum(1)/dt;q=np.cross(s,e1);v=(q@d)/dt;t=(e2*q).sum(1)/dt;h=(u>=-1e-6)&(v>=-1e-6)&(u+v<=1+1e-6)&(t>1);return t[h].min() if h.any() else None
def bordura(phi): # marginea prinsa a cortului: unde inaltimea lui atinge osul
    c=P_(0,-42);d=P_(np.sin(phi),-np.cos(phi));z0=-20.
    for _ in range(4): t=raza(np.r_[c,z0],np.r_[d,0]);p=c+d*(t or 55);z0=float(hz(p-d*2))
    return np.r_[p,z0]
def curba(P,n): P=np.asarray(P,float);t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1)**.7)];t=t/t[-1];q=CubicSpline(t,P)(np.linspace(0,1,600));s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))];return np.stack([np.interp(np.linspace(0,s[-1],n),s,q[:,j]) for j in range(P.shape[1])],-1)
R={}
def placa(V0,g,taie=None): # foaie cu grosime: retea (a,b,3) -> plasa inchisa
    a,b=V0.shape[:2];du=np.gradient(V0,axis=0);dv=np.gradient(V0,axis=1);N=un(np.cross(du,dv));V=np.concatenate([(V0+N*g/2).reshape(-1,3),(V0-N*g/2).reshape(-1,3)]);Nn=np.concatenate([N.reshape(-1,3),-N.reshape(-1,3)]);i=np.arange(a*b).reshape(a,b);A,B,C,D=[t.ravel() for t in(i[:-1,:-1],i[1:,:-1],i[1:,1:],i[:-1,1:])]
    F=[np.c_[A,B,C],np.c_[A,C,D],np.c_[A,C,B]+a*b,np.c_[A,D,C]+a*b];e=np.r_[i[:,0],i[-1,1:],i[-2::-1,-1],i[0,-2:0:-1]];e2=np.roll(e,-1);n0=len(V);V=np.concatenate([V,V[e],V[e+a*b]]);t=un(np.roll(V[e],-1,0)-np.roll(V[e],1,0));nm=un(np.cross(t,Nn[e]));cen=V0.reshape(-1,3).mean(0);nm*=np.sign(((V[e]-cen)*nm).sum(1).mean() or 1);Nn=np.concatenate([Nn,nm,nm]);m_=len(e);j=np.arange(m_);j2=(j+1)%m_;F+=[np.c_[n0+j,n0+m_+j,n0+j2],np.c_[n0+j2,n0+m_+j,n0+m_+j2]];F=np.concatenate(F);cc=np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]);x_=(cc*Nn[F].sum(1)).sum(1)<0;F[x_]=F[x_][:,::-1];return V,F,Nn
def pune(la,sd,v,f_,n=None,**k):
    B_=ap(T,v);d=dict(v=B_,f=np.asarray(f_),**k)
    if n is not None: d['n']=un(ap(T,v+n*.5)-B_)
    R[la,sd]=d
linM=lambda i,pas=5.:max(linie(ap(Ti,np.asarray(ia(next(s for s in S if s['id']==i))[0],float)),np.asarray(ia(next(s for s in S if s['id']==i))[1]),pas=pas),key=len)[1]
MARG={}
for sd,sg in(('l',-1),('r',1)):
    # marginea libera (incizura), de la varful stancii pe langa mezencefal pana inapoia lamei cvadrigemene
    fr=[(sg*13.2,-9.),(sg*16.2,-14.),(sg*18.2,-20.),(sg*18.6,-27.),(sg*17,-34.),(sg*13.2,-40.),(sg*7.4,-45.2),(0,-47.4)];fr=curba([(*p,float(hz(P_(*p)))) for p in fr],90)
    # marginea prinsa: creasta stancii (sinusul pietros superior), santul sinusului transvers, protuberanta occipitala interna
    sp_=np.array([a for a,_ in linM('sinus-petrosus-superior-'+('s' if sd=='l' else 'd'),4.)]);sp_=sp_ if abs(sp_[0,0])<abs(sp_[-1,0]) else sp_[::-1];sp_=sp_[np.r_[True,np.diff(np.abs(sp_[:,0]))>.5]];sp_=sp_[np.abs(sp_[:,0])<56]
    ph=np.radians(np.linspace(96,0,40));oc=np.array([bordura(sg*a) for a in ph]);oc[:,:2]=g1(oc[:,:2],1.2,axis=0,mode='nearest');oc[-1,0]=0;oc[:,2]=hz(oc[:,:2]);k=oc[:,1]<sp_[-1,1]-5;at=curba(np.r_[sp_[::2],oc[k][::2] if k.sum()%2 else np.r_[oc[k][:-1:2],oc[k][-1:]]],90);MARG[sd]=[oc[k],sp_]
    s=np.linspace(0,1,34)[None,:,None];P=fr[:,None]*(1-s)+at[:,None]*s;Z=hz(P[...,:2]);wz=np.clip(s[...,0]*2.2,0,1)*0+1.;an=np.clip((P[...,1]+30)/12,0,1);lin=fr[:,None,2]*(1-s[...,0])+at[:,None,2]*s[...,0];P[...,2]=Z*(1-an)+lin*an
    P[:,:,2]=np.where(np.abs(P[:,:,1]+30)<1e9,P[:,:,2],0);v,f_,n=placa(P,.9);pune('Tentorium cerebelli',sd,v,f_,n);d_=np.linalg.norm(P[:,-1,:2]-sp_[-1,:2],axis=1).argmin();MARG[sd][1]=P[1:d_+1:4,-1];print('cort',sd,len(v),'margine',at[[0,30,50,70,89]].round(0).tolist())
CREST=curba([(0,yy,float(hz(P_(0,yy)))) for yy in np.linspace(-47.4,MARG['l'][0][-1][1],14)],60) # linia pe care coasa se prinde de cort
# ---- coasa: x(y,z) la mijlocul santului dintre emisfere
Ls=np.isin(L,[k for k in ID if ID[k].endswith('-s') and G[k] not in('ar','vn','me')])&cr&(x[None,None]<7);Rd=np.isin(L,[k for k in ID if ID[k].endswith('-d') and G[k] not in('ar','vn','me')])&cr&(x[None,None]>-7)
nx=len(x);xl=np.where(Ls.any(2),x[nx-1-Ls[:,:,::-1].argmax(2)],np.nan);xr=np.where(Rd.any(2),x[Rd.argmax(2)],np.nan);k=(xl>-9)&(xr<9);D=np.where(k,(xl+xr)/2,np.nan);w=np.where(k&(np.abs(xr-xl)<9),1.,0);Z2,Yz=np.meshgrid(z,y,indexing='ij');w[(np.abs(D)>5)]=0;w[Z2<-32]=0;Fx=neted(np.nan_to_num(D)[s2,s2],w[s2,s2]+1e-4,40.);Fx=np.clip(Fx,-4,4)
np.save(W+'out/coasa_X.npy',Fx)
fx=lambda p:cit(Fx,p[...,2]-O[2],p[...,1]-O[1])
c0=P_(0,-15.,10.);an=np.radians(np.linspace(-34,196.5,70));EX=[];
for a in an:
    d=P_(0,np.cos(a),np.sin(a));t=[raza(c0+P_(u,0,0),d) for u in(-2.5,2.5)];t=[q for q in t if q];EX.append(c0+d*min(t) if t else [np.nan]*3)
EX=np.array(EX);k=np.isfinite(EX[:,0]);EX=EX[k];rr=np.hypot(EX[:,1]-c0[1],EX[:,2]-c0[2]);rr=g1(rr,1.6,mode='nearest');aa=np.arctan2(EX[:,2]-c0[2],EX[:,1]-c0[1]);aa=np.unwrap(aa);EX=np.c_[EX[:,0],c0[1]+rr*np.cos(aa),c0[2]+rr*np.sin(aa)]
print('tablia interna pe linia mediana',EX[::9].round(0).tolist(),'creasta',CREST[[0,20,40,59]].round(1).tolist())
IOP=CREST[-1];k=(EX[:,1]>0)|(EX[:,2]>IOP[2]+3);EX=np.r_[[[0,55.5,-35.]],EX[k][(EX[k][:,2]>-29)|(EX[k][:,1]<0)],[IOP]];n=150;E=curba(EX,n)
FI=curba([(0,54,-34.5),(0,55,-24.),(0,55.5,-12.),(0,54,2.),(0,49.5,15.),(0,41,27.),(0,28,35.6),(0,12,40.),(0,-5,40.),(0,-20,36.4),(0,-32,29.6),(0,-41.5,20.),(0,-46.4,10.5),CREST[0]],n)
t=np.linspace(0,1,n);s=np.linspace(0,1,40)[None,:,None];P=FI[:,None]*(1-s)+E[:,None]*s
w1=np.clip((t-.80)/.20,0,1);w1=(w1**2*(3-2*w1))[:,None];li=P[-1];cz=np.interp(-li[:,1],-CREST[:,1],CREST[:,2]);P[...,2]+=w1*(cz-li[:,2])[None];P[...,0]=fx(P);P[...,0]*=np.clip((P[...,2]+34)/8,0,1);v,f_,n_=placa(P,.8);pune('Falx cerebri','m',v,f_,n_)
print('coasa',len(v),'x',P[...,0].min().round(1),P[...,0].max().round(1))
# ---- sinusurile
CREST[:,0]=0
def sag(E,r0,r1): # sinusul sagital superior: sectiune triunghiulara cu baza pe os
    p=E.copy();tg=un(np.gradient(p,axis=0));u=np.tile([1.,0,0],(len(p),1));o=un(np.cross(u,tg));o*=np.sign(((p-c0)*o).sum(1))[:,None];r=np.interp(np.linspace(0,1,len(p)),[0,.25,.8,1],[r0*.7,r0,r1,r1*1.05]);k=14;a=np.linspace(0,2*np.pi,k,endpoint=False);ba=1-.28*np.cos(3*(a-np.pi/2+np.pi/3)) # trei colturi rotunjite
    ba=1+.26*np.cos(3*(a+np.pi/2));V=[];N=[]
    for j in range(len(p)): q=np.cos(a)[:,None]*u[j]+np.sin(a)[:,None]*o[j];V.append(p[j]-o[j]*r[j]*.75+q*(ba*r[j])[:,None]);N.append(q)
    V=np.concatenate(V+[[p[0]-o[0]*r[0]*.75],[p[-1]-o[-1]*r[-1]*.75]]);N=np.concatenate(N+[[-tg[0]],[tg[-1]]]);F=[];M_=len(p)
    for j in range(M_-1):
        for b in range(k): c_=(b+1)%k;F+=[(j*k+b,j*k+c_,(j+1)*k+b),(j*k+c_,(j+1)*k+c_,(j+1)*k+b)]
    for b in range(k): c_=(b+1)%k;F+=[(M_*k,c_,b),((M_-1)*k+b,(M_-1)*k+c_,M_*k+1)]
    F=np.array(F);x_=(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]])*N[F].sum(1)).sum(1)<0;F[x_]=F[x_][:,::-1];t=np.zeros_like(V);cc=np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]);[np.add.at(t,F[:,q],cc) for q in range(3)];return V,F,un(t)
E3=E.copy();E3[:,0]=fx(E3)*np.clip((E3[:,2]+34)/8,0,1);E3[-12:,0]*=np.linspace(1,0,12);v,f_,n_=sag(curba(E3[4:],140),1.9,3.4);pune('Sinus sagittalis superior','m',v,f_,n_)
F3=FI.copy();F3[:,0]=fx(F3);k=int(np.argmin(np.abs(FI[:,1]-30)+100*(FI[:,2]<20)));q=np.r_[F3[k:],[CREST[1]]];v,f_,n_=tub(q[::5].tolist()+[q[-1]],np.linspace(.6,1.25,6),k=10);pune('Sinus sagittalis inferior','m',v,f_,n_)
up=lambda p,h:p+P_(0,0,h);q=[up(p,.9) for p in CREST[1:-2:6]]+[IOP+P_(0,2.6,.4)];v,f_,n_=tub(q,np.array([1.7,1.9,2.1,2.4]),k=14);pune('Sinus rectus','m',v,f_,n_)
C_=IOP+P_(0,2.4,0);oc=[C_+P_(0,.6,-2.)]
for z0 in np.arange(IOP[2]-8,-63,-6): t=raza(P_(0,-52,z0),P_(0,-1,-.12));oc.append(P_(0,-52-(t or 30)+1.3,z0-.12*(t or 30)))
v,f_,n_=tub(oc,np.array([1.5,1.2,1.,.8]),k=10);pune('Sinus occipitalis','m',v,f_,n_)
for sd,sg in(('l',-1),('r',1)):
    s_='s' if sd=='l' else 'd';sig=np.array([a for a,_ in linM('sinus-sigmoideus-'+s_,3.)]);sig=sig if sig[0,2]>sig[-1,2] else sig[::-1];mu=muta(sig,K);wm=np.clip((sig[:,2]+58)/12,0,1)[:,None];sig=sig+(mu-sig)*wm
    oc,_=MARG[sd];c2=np.r_[P_(0,-42),0];q=[]
    for p in oc[::-1]: d=c2-p;d[2]=0;q.append(p+un(d)*1.9)
    q=np.array(q);k=q[:,1]<-54;q=np.r_[[C_],q[k][3::3]];sg_=sig[sig[:,2]<q[-1,2]-5]
    # impins de pe cerebel pe os: portiunea sigmoida sta in santul ei
    al=np.r_[q,sg_];J=len(q);r=np.interp(np.arange(len(al)),[0,J,len(al)-1],[2.7,2.9,2.7]);print('transvers',sd,q[::3].round(0).tolist(),'sigmoid',sg_[::2].round(0).tolist())
    C3=curba(al,120);d=np.linalg.norm(C3-q[-1],axis=1).argmin();v,f_,n_=tub(C3[:d+1:4].tolist()+[C3[d]],np.full(4,2.8),k=16);pune('Sinus transversus',sd,v,f_,n_);v,f_,n_=tub(C3[d-1::4].tolist()+([C3[-1]] if (len(C3)-d)%4 else []),np.array([2.8,2.9,2.7]),k=16);pune('Sinus sigmoideus',sd,v,f_,n_);SIG=C3[d]
    ps=MARG[sd][1];d_=np.linalg.norm(C3[:,None]-ps[None],axis=2);
    e=C3[np.linalg.norm(C3-SIG,axis=1).argmin()];q=[P_(sg*12.6,-6.5,-36.6)]+[p+P_(0,0,1.3) for p in ps]+[(ps[-1]+e)/2+P_(0,0,.4),e];v,f_,n_=tub(q,1.1,k=10);pune('Sinus petrosus superior',sd,v,f_,n_)
# ---- vena cerebrala mare: din unirea venelor interne, pe sub splenium, in sinusul drept
q=[(1.2,-40.6,2.6),(.6,-43.,3.),(.1,-45.4,3.7),tuple(CREST[1]+P_(0,0,.9))];v,f_,n_=tub(q,np.array([1.3,1.6,1.8]),k=14);pune('Vena cerebri magna','m',v,f_,n_)
pickle.dump(R,open(W+'out/rep_zz_meninge.pkl','wb'));print({k:len(r['v']) for k,r in R.items()})
