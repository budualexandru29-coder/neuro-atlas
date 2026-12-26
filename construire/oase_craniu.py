# Craniul din modelul de referinta este potrivit pe encefal: unde tablia interna intra in creier sau in cerebel, osul este impins radial spre afara, cu un camp neted comun tuturor oaselor
# (grosimea si suturile raman). Baza (stanca temporalului, clivusul, gaura occipitala, canalele nervilor) nu se misca. -> out/craniu.pkl (campul) si out/rep_zz_craniu.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts')
import os;os.environ['ATLAS']='/home/user/w/ex/atlas3/'
from common import *
from citire import S,ia
import edt as edt_
from scipy.ndimage import map_coordinates,label
from scipy.spatial import cKDTree as KD
W='/home/user/w/';O=np.array([-72,-107.5,-69.]);un=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9)
def masti(): # encefalul din volumul de etichete (0,5 mm); maduva pliata a specimenului, sub cerebel, nu se pune
    L=np.load('/tmp/tr/L.npy');z,y,x=np.meshgrid(*[np.arange(n)*.5+o for n,o in zip(L.shape,O[::-1])],indexing='ij',sparse=True)
    f=((np.abs(x)<14)&(y<-66)&(z<-52))|((np.abs(x)<12)&(z<-62));return L,f
if __name__=='__main__':
    L,f=masti();B=(L>0)&~f;l,k=label(B);c=np.bincount(l.ravel());c[0]=0;B=l==c.argmax();D=(edt_.edt(np.ascontiguousarray(~B),parallel=4)-edt_.edt(np.ascontiguousarray(B),parallel=4))*.5
    val=lambda p:map_coordinates(D,((p-O)/.5)[...,::-1].reshape(-1,3).T,order=1,mode='constant',cval=9.).reshape(p.shape[:-1])
    C=np.array([0,-18.,8]);n=14000;i=np.arange(n)+.5;ph=np.arccos(1-2*i/n);th=np.pi*(1+5**.5)*i;U=np.c_[np.cos(th)*np.sin(ph),np.sin(th)*np.sin(ph),np.cos(ph)];TU=KD(U)
    r=np.arange(110,20,-.5);RB=np.zeros(n)
    for k in range(0,n,2000): d=val(C+U[k:k+2000,None]*r[None,:,None])<1.6;RB[k:k+2000]=np.where(d.any(1),r[d.argmax(1)],0)
    q=C+U*RB[:,None];x,y,z=np.abs(q[:,0]),q[:,1],q[:,2]
    w=np.ones(n);w[(x<22)&(z<-10)&(y>-45)]=0;w[(y>-46)&(y<18)&(z<-20)&(x<50)]=0;w[(z<-54)&(y>-58)]=0;w[RB==0]=0
    G=TU.query_ball_point(U,np.radians(3.5));Gm=TU.query_ball_point(U,np.radians(14));sg=np.radians(4)
    mx=lambda a:np.array([a[g].max() for g in G]);nt=lambda a:np.array([(a[g]*np.exp(-((U[g]-u)**2).sum(1)/2/sg**2)).sum()/np.exp(-((U[g]-u)**2).sum(1)/2/sg**2).sum() for g,u in zip(Gm,U)])
    w=nt(w);A=np.zeros(n);BN=[s for s in S if s['g']=='sk' and s['id']!='mandibula'];V={s['id']:ap(Ti,np.asarray(ia(s)[0],float)) for s in BN}
    # raza tabliei interne pe fiecare directie: raza minima a varfurilor de os din dreptul ei
    P=np.concatenate([V[i] for i in V if i[:3]=='os-' and 'nasale' not in i and 'zyg' not in i]);R=np.linalg.norm(P-C,axis=1);k=(R>42)&~((np.abs(P[:,0])<42)&(P[:,1]>2)&(P[:,1]<36)&(P[:,2]>-34)&(P[:,2]<-10));P,R=P[k],R[k];j=TU.query(un(P-C))[1]
    CAP=np.where((q[:,1]>20)&(q[:,2]<8),4.8,7.5) # la tample osul e gros si radiala il ocoleste
    for it in range(7):
        a=A[j];rn=R+a;d=val(C+un(P-C)*rn[:,None]);x=np.where(d<1.5,np.clip(RB[j]-rn,0,7),0);nev=np.zeros(n);np.maximum.at(nev,j,x);A+=nt(mx(nev*w))*.8;A=np.minimum(A,CAP);o=(nev*w).argmax();print(it,q[o].round(0),'max',A.max().round(1),'ramas',(nev*w).max().round(1),'medie',A.mean().round(2))
    pickle.dump(dict(C=C,U=U,A=A),open(W+'out/craniu.pkl','wb'))
    K=dict(C=C,U=U,A=A)
def muta(p,K): # deplasarea unui punct MNI
    T_=KD(K['U']);u=un(p-K['C']);d,i=T_.query(u,k=6);w_=1/(d+1e-3)**2;a=(K['A'][i]*w_).sum(1)/w_.sum(1);r=np.linalg.norm(p-K['C'],axis=1);return p+u*(a*np.clip((r-40)/15,0,1))[:,None]
def aripa(V,val): # aripa mica a sfenoidului si tavanul orbitei coboara cu cat intra in lobul frontal; V: varfurile tuturor oaselor, camp neted in planul xy
    P=np.concatenate(V);z=(P[:,1]>4)&(P[:,1]<44)&(P[:,2]>-36)&(P[:,2]<-10)&(np.abs(P[:,0])>11)&(np.abs(P[:,0])<46);p=P[z];d=val(p);k=d<.9;T_=KD(p[k][:,:2]);n=np.minimum(.9-d[k],2.6);O_=[]
    for v in V:
        q=v.copy();m=np.flatnonzero((v[:,1]>0)&(v[:,1]<48)&(v[:,2]>-40)&(v[:,2]<-8)&(np.abs(v[:,0])>10)&(np.abs(v[:,0])<48))
        for i,g in zip(m,T_.query_ball_point(v[m,:2],7.)):
            if g: q[i,2]-=(n[g]*np.exp(-((p[k][g][:,:2]-v[i,:2])**2).sum(1)/2/2.6**2)).max()*np.clip((abs(v[i,0])-10)/5,0,1)*np.clip((v[i,2]+40)/6,0,1)*np.clip((-8-v[i,2])/4,0,1)
        O_.append(q)
    return O_
def orbita(p): # orbita ramane cum era: acolo creierul e departe, iar osul mutat ar intra peste muschii si nervii ochiului; p in coordonatele corpului
    n=lambda x,a,b:(lambda t:t*t*(3-2*t))(np.clip((x-a)/(b-a),0,1));x=np.abs(p[:,0]);return 1-n(p[:,2],37,43)*n(x,8,14)*(1-n(x,46,56))*(1-n(p[:,1],1599,1607))
if __name__=='__main__':
    R_={};PQ={};
    for s in BN: PQ[s['id']]=muta(V[s['id']],K)
    nm=['os-frontale','os-sphenoidale']
    PQ.update(zip(nm,aripa([PQ[i] for i in nm],val)))
    for s in BN:
        P,f_=ia(s)[:2];p=ap(Ti,np.asarray(P,float));q=PQ[s['id']];q=p+(q-p)*orbita(np.asarray(P,float))[:,None];d=np.linalg.norm(q-p,axis=1)
        if d.max()<.15: continue
        v=ap(T,q);t=v[f_];cr=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]);u,iv=np.unique(np.round(np.asarray(P,float),3),axis=0,return_inverse=True);iv=iv.ravel();nn=np.zeros_like(u);[np.add.at(nn,iv[f_[:,k]],cr) for k in range(3)]
        R_[s['la'].replace(')',''),{'s':'l','d':'r'}.get(s['s'],'m')]=dict(v=v,f=f_,n=un(nn)[iv]);dd=val(q);print(s['id'],'mutat max',d.max().round(1),'ramas in creier',(dd<0).sum(),dd.min().round(1))
    pickle.dump(R_,open(W+'out/rep_zz_craniu.pkl','wb'))
