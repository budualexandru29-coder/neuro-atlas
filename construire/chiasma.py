# Calea optica anterioara dintr-o singura bucata: nerv, chiasma si tract cu suprafata continua, taiate apoi in structuri. Sectiunile chiasmei si ale nervului la ea sunt citite pe scanarea la 0,2 mm
# (plane coronare MNI, mm), tractul din contururi.py, nervul spre ochi pe linia modelului de referinta -> out/rep_zz_chiasma.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');
import os;os.environ['ATLAS']='/home/user/w/ex/atlas3/'
from common import *
from contururi import C as CT
from citire import S,ia
from linii import linie
from scipy.ndimage import map_coordinates,gaussian_filter as gf,gaussian_filter1d as g1
from scipy.interpolate import PchipInterpolator
from scipy.spatial import cKDTree as KD
from skimage.measure import marching_cubes
from rep_n import taubin,simp
W='/home/user/w/';h=.22;un=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9)
nr=lambda p:np.array([[float(x) for x in q.split(',')] for q in p.split()])
def el(cx,cz,a,b,g): t=np.linspace(0,2*np.pi,48,endpoint=False);g=np.radians(g);x=a*np.cos(t);z=b*np.sin(t);return np.c_[cx+x*np.cos(g)-z*np.sin(g),cz+x*np.sin(g)+z*np.cos(g)]
SC={'s':{0:(-7.9,-18.1,1.9,1.7,0),2:(-7.,-19.7,2.1,1.25,12),4:(-6.1,-20.9,2.2,1.15,14),6:(-5.6,-22.5,2.3,1.15,13),8:(-5.2,-24.1,2.7,1.2,12),10:(-6.5,-26.3,2.6,1.4,6),12:(-7.5,-28.,2.7,1.5,0)},
    'd':{0:(8.6,-17.5,2.1,1.5,15),2:(7.1,-19.1,2.1,1.25,-10),4:(6.,-20.4,2.2,1.15,-12),6:(5.1,-21.6,2.4,1.15,-10),8:(4.8,-22.8,2.8,1.2,-5),10:(6.2,-24.9,2.9,1.4,0),12:(7.8,-26.7,2.8,1.6,0)}}
def cg(p): a=p;b=np.roll(p,-1,0);w=a[:,0]*b[:,1]-b[:,0]*a[:,1];return ((a+b)*w[:,None]).sum(0)/(3*w.sum()) # centrul de greutate al unui poligon
def linia(sd): # statii: centru, axa mare, a, b
    sg=-1 if sd=='s' else 1;Q=[]
    for y,p in sorted(CT['tractus-opticus'][sd].items()):
        if y<=-3: q=nr(p);Q.append((y,q*[sg,1]))
    for y,e in SC[sd].items(): Q.append((y,el(*e)))
    c=np.array([[*cg(q),y] for y,q in Q])[:,[0,2,1]]
    # nervul spre ochi
    s=[s for s in S if s['id']=='nervus-opticus-ii-'+sd][0];w,f_=ia(s)[:2];w=np.asarray(w,float);L=max(linie(w,np.asarray(f_),start=ap(T,np.array([[-3.*(1 if sd=='s' else -1),2,-17]]))[0],pas=2.),key=len)[1];ce=ap(Ti,np.array([q for q,_ in L]));ce=ce if ce[0,1]<ce[-1,1] else ce[::-1];ce=ce[ce[:,1]>18];v=ap(Ti,w);tg=un(np.gradient(ce,axis=0));N=[]
    for i in range(len(ce)-1):
        w=v[np.linalg.norm(v-ce[i],axis=1)<6];w=w[np.abs((w-ce[i])@tg[i])<1.2];r=np.median(np.linalg.norm((w-ce[i])-((w-ce[i])@tg[i])[:,None]*tg[i],axis=1));N.append([*ce[i],r])
    N=np.array(N);TG=un(np.gradient(np.r_[c,N[:,:3]],axis=0));st=[]
    for i,(y,q) in enumerate(Q):
        t=TG[i];p=np.c_[q[:,0],np.full(len(q),y),q[:,1]];p=np.array(p)-c[i];pr=p-(p@t)[:,None]*t[None];
        # densitate egala pe contur, apoi elipsa cu aceeasi arie si aceeasi raportare a axelor
        L=np.linalg.norm(np.roll(pr,-1,0)-pr,axis=1);k_=np.concatenate([np.linspace(pr[j],pr[(j+1)%len(pr)],max(1,int(L[j]/.1)),endpoint=False) for j in range(len(pr))]);u,s_,vt=np.linalg.svd(k_-k_.mean(0),full_matrices=False);e=vt[0];f_=np.cross(t,e);X=k_@e;Y=k_@f_;A=.5*abs((X*np.roll(Y,-1)-Y*np.roll(X,-1)).sum());ra=min(s_[0]/s_[1],2.6);b=np.sqrt(A/np.pi/ra)
        st.append((c[i],e,b*ra,b))
    for i,n in enumerate(N): st.append((n[:3],None,n[3],n[3]))
    P=np.array([a[0] for a in st]);a=np.array([a[2] for a in st]);b=np.array([a[3] for a in st]);E=[];last=None
    for q in st:
        e=q[1] if q[1] is not None else last;e=e if last is None or e@last>=0 else -e;E.append(e);last=e
    E=np.array(E);t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))];tt=np.arange(0,t[-1],.12);I=lambda q,s_:g1(PchipInterpolator(t,q)(tt),s_/.12,axis=0,mode='nearest')
    P=I(P,1.6);E=un(I(E,2.));a=I(a,1.6);b=I(b,1.6);tg=un(np.gradient(P,axis=0));E=un(E-(E*tg).sum(1)[:,None]*tg);return P,tg,E,np.cross(tg,E),a,b
def tub(X,L): # camp cu semn, + inauntru
    P,tg,E,Fv,a,b=L;d,i=KD(P).query(X,distance_upper_bound=6.);k=np.isfinite(d);F=np.full(len(X),-3.,np.float32);j=i[k];e=X[k]-P[j];x=(e*E[j]).sum(1);y=(e*Fv[j]).sum(1);z=(e*tg[j]).sum(1)
    q=np.sqrt((x/a[j])**2+(y/b[j])**2+(z/b[j])**2);g=np.sqrt((x/a[j]**2)**2+(y/b[j]**2)**2+(z/b[j]**2)**2)+1e-6;F[k]=np.maximum(-q*(q-1)/g,-3);F[k]=np.where(q<.05,b[j],F[k]);return F
def netmax(a,b,k=.9): m=np.clip(.5+.5*(a-b)/k,0,1);return b+(a-b)*m+k*m*(1-m)
LS,LD=linia('s'),linia('d')
# corpul chiasmei: banda dintre cele doua fire, vazuta pe planul median ca un oval inclinat (y 1..7,4, z -17..-22,3)
tb=np.linspace(-6,6,101);cz=np.interp(tb,[-6,-3,0,3,6],[-21.3,-20.35,-19.75,-20.,-20.7]);BP=np.c_[tb,np.full(101,4.15),g1(cz,8,mode='nearest')];dv=un(np.array([0,6.3,-5.2]));tgb=un(np.gradient(BP,axis=0));EB=un(np.tile(dv,(101,1))-(tgb@dv)[:,None]*tgb);BL=(BP,tgb,EB,np.cross(tgb,EB),np.full(101,3.7),np.full(101,1.15))
def camp(lo,hi):
    n=np.ceil((np.array(hi)-lo)/h).astype(int);G=[lo[i]+h*np.arange(n[i]) for i in range(3)];X=np.stack(np.meshgrid(*G,indexing='ij'),-1).reshape(-1,3).astype(np.float32);F=netmax(tub(X,LS),tub(X,LD),.9);m=np.abs(X[:,1]-4)<8;F[m]=netmax(F[m],tub(X[m],BL),1.2);return gf(F.reshape(n),1.2),X.reshape(*n,3),np.array(lo)
def plasa(F,o,pas,tri):
    v,f,_,_=marching_cubes(np.pad(F,2,constant_values=-1),0.);v-=2;v=taubin(v,f,3);v=v*h+o;t=v[f];ar=np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1).sum()/2;v,f=simp(v,f,max(300,int(ar/tri)));return np.asarray(v,float),np.asarray(f)
R={}
for nume,lo,hi,fn in(('ch',(-14,-3,-28),(14,13,-12),None),('s',(-34,-26,-33),(-1,22,-3),None),('d',(1,-26,-33),(34,22,-3),None),('ns',(-40,5,-54),(0,58,-20),None),('nd',(0,5,-54),(40,58,-20),None)):
    F,X,o=camp(lo,hi);F0=F;y=X[...,1];x=X[...,0];z=X[...,2]
    # planele de despartire: nervul de chiasma la y 7,6 (unde se despart cele doua), tractul de chiasma la y 1, inclinat dupa mersul fiecaruia
    pn=(y-7.3)*.8+(np.abs(x)-4.6)*.45;pt=(1.-y)*.75+(np.abs(x)-7.6)*.6
    if nume=='ch': F=np.minimum(F,np.minimum(-pn,-pt))
    elif len(nume)==1: F=np.minimum(F,pt+.3)
    else: F=np.minimum(F,pn+.3)
    v,f=plasa(F,o,h,.12 if nume=='ch' else .2);nm,sd={'ch':('Chiasma opticum','m'),'s':('Tractus opticus','l'),'d':('Tractus opticus','r'),'ns':('Nervus opticus (II','l'),'nd':('Nervus opticus (II','r')}[nume]
    B=ap(T,v);t=B[f];
    if np.einsum('ij,ij->i',t[:,0]-B.mean(0),np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0])).sum()<0: f=f[:,::-1]
    g=gf(F0,.8);n=-un(np.stack([map_coordinates(np.gradient(g,axis=k),((v-o)/h).T,order=1) for k in range(3)],-1));n=un(ap(T,v+n*.5)-B);R[nm,sd]=dict(v=B,f=f,n=n)|(dict(src='E',fid='S') if nm[0]!='N' else {});print(nm,sd,len(v),len(f),'y',v[:,1].min().round(1),v[:,1].max().round(1))
pickle.dump(R,open(W+'out/rep_zz_chiasma.pkl','wb'))
