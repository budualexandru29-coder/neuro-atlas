# Hotarele dintre lobulii cerebelului, in sectiuni, cad in fisurile vazute pe scanarea de 0,2 mm. La mijloc (|x| < 3 mm) se pleaca de la fisurile citite pe planurile sagitale (vermis.py),
# in emisfere de la harta de lobuli de pana acum, iar intre ele hotarul trece lin de la una la alta. Apoi, pe o banda ingusta in jurul lui, hotarul se aseaza pe fisura cea mai apropiata
# (linie intunecata intre doua foite), prin inundare de la cele doua maluri -> out/cbl_lob.npz (L = numarul lobulului, 0 in rest; pas 0,2 mm)
import sys,os,time,re,json;sys.path.insert(0,'/home/user/w/scripts');t0=time.time()
import numpy as np,edt as edt_,vermis
from scipy.ndimage import gaussian_filter as gf,grey_closing,label,distance_transform_edt as DT
from skimage.segmentation import watershed
W='/home/user/w/';S=json.load(open(W+'site/data/atlas.json'))['structuri'];ID=['']+[s['id'] for s in S];A=np.load(os.environ.get('HARTA','/tmp/tr/L3.npy'));OA=np.array([-72,-107.5,-69]);U=np.load(W+'ex/u200.npy',mmap_mode='r');OU=np.array([-98.05,-134.05,-72.05])
CL=['lobuli-i-iv','lobulus-v','lobulus-vi','lobulus-viia-crus-i','lobulus-viia-crus-ii','lobulus-viib','lobulus-viiia','lobulus-viiib','lobulus-ix','lobulus-x'];NRC=np.zeros(len(ID),np.uint8);SUF=np.zeros(len(ID),np.uint8);NR={}
for k,i in enumerate(ID):
    m=re.match(r'(.+?)-cerebelli-([sdv])$',i)
    if m and m[1] in CL: c=CL.index(m[1])+1;NRC[k]=c;SUF[k]='sdv'.index(m[2])+1;NR[c,'sdv'.index(m[2])+1]=k
print(sorted(NR.items()))
lo=np.array([-60,-98,-66.]);hi=np.array([60,-36,2.]);a=np.round((lo-OU)/.2).astype(int);b=np.round((hi-OU)/.2).astype(int);o=OU+a*.2;n=(b-a)[::-1];X,Y,Z=[o[i]+.2*np.arange(n[2-i]) for i in range(3)];ix=[np.clip(np.round((c-OA[i])/.5).astype(int),0,A.shape[2-i]-1) for i,c in enumerate((X,Y,Z))]
A5=A[ix[2].min():ix[2].max()+1,ix[1].min():ix[1].max()+1,ix[0].min():ix[0].max()+1];o5=OA+.5*np.array([ix[0].min(),ix[1].min(),ix[2].min()]);K=NRC[A5];n5=K.shape;x5,y5,z5=[o5[i]+.5*np.arange(n5[2-i]) for i in range(3)]
# 1. harta de pornire, la 0,5 mm: fisurile citite la mijloc, harta emisferelor in lateral, amestecate dupa departare
print('harta',K.shape,round(time.time()-t0));den=np.zeros(K.shape,np.float32);best=np.full(K.shape,-1e9,np.float32);N=K.copy()
def sd2(m): m=np.ascontiguousarray(m);return (edt_.edt(m)-edt_.edt(~m))*.5 if m.any() and not m.all() else np.full(m.shape,-20. if not m.any() else 20.,np.float32)
yy,zz=np.meshgrid(y5,z5)
def cv(x): # clasele la mijloc, la |x|<=3
    p=np.c_[np.full(yy.size,x),yy.ravel(),zz.ravel()];k=vermis.puncte(p).reshape(yy.shape).astype(np.uint8);r=np.where(k>0,k+2,0).astype(np.uint8);r[(k==0)]=K[:,:,np.argmin(abs(x5-x))][k==0];return r
VS={s:cv(3.*s) for s in(-1,1)};LAT={s:None for s in(-1,1)};BL=11.
for i,x in enumerate(x5):
    if abs(x)>=BL: continue
    s=1 if x>0 else -1;V=cv(x) if abs(x)<=3 else VS[s];Kx=K[:,:,i]
    if abs(x)<=3.2: q=np.where(V>0,V,Kx)
    else:
        w=np.clip((abs(x)-3)/(BL-3),0,1);w=w*w*(3-2*w);j=np.argmin(abs(x5-(s*max(abs(x),5.))));KL=K[:,:,j];f=np.full(Kx.shape,-1e9,np.float32);q=Kx.copy()
        for c in range(1,11):
            a_=(1-w)*np.clip(sd2(V==c),-6,6)+w*np.clip(sd2(KL==c),-6,6);t=a_>f;q[t]=c;f[t]=a_[t]
    t=(Kx>0)&(Kx!=10)&(q!=10)&(q>0) # nodulul ramane cum este
    if abs(x)<4.5: # amigdala si uvula: ce este deja lobul IX in fata raman IX
        t&=~((Kx==9)&(yy>-64))
    t&=~((Kx<=2)&(q<=2))
    N[:,:,i]=np.where(t,q,Kx)
print('schimbat la mijloc, mm3',(N!=K).sum()/8,round(time.time()-t0))
# fara aschii: netezire de majoritate la 1 mm
G=np.zeros(K.shape,np.uint8);best=np.zeros(K.shape,np.float32)
for c in range(1,11): f=gf((N==c).astype(np.float32),1.8 if c<10 else .8);t=f>best;G[t]=c;best[t]=f[t]
G[(N==10)]=10;N=np.where(K>0,G,0).astype(np.uint8)
# scoarta luata drept substanta alba, spre spatele emisferelor, unde semnalul scade (cbl_lumina.py): numele vine de la suprafata cea mai apropiata
z_=np.load(W+'out/cbl_lumina.npz');rL=z_['r'].astype(np.float32)/160;from scipy.spatial import cKDTree
from scipy.ndimage import binary_opening,binary_dilation
AL=ID.index('corpus-medullare-cerebelli-arbor-vitae');r=[np.clip(np.round((c-o5[i])/.5).astype(int),0,n5[2-i]-1) for i,c in enumerate((X,Y,Z))];I_=np.ix_(r[2],r[1],r[0])
import pickle;from common import ap,Ti
CB=pickle.load(open(W+'out/rep_zzz_cerebel.pkl','rb'));P_,C_=[],[]
for (la,sd),q in CB.items():
    if 'obul' in la:
        i=re.sub('[^a-z]+','-',la.lower()).strip('-');k=next(k for k,s in enumerate(S) if s['la'].replace(')','')==la and s['s']=={'l':'s','r':'d','v':'v'}[sd])+1;P_.append(ap(Ti,np.asarray(q['v'],float)));C_.append(np.full(len(q['v']),NRC[k]))
P_=np.concatenate(P_);C_=np.concatenate(C_);T_=cKDTree(P_)
dz=np.full(K.shape,99.,np.float32);w=np.argwhere(A5==AL);dz[tuple(w.T)]=T_.query(w[:,::-1]*.5+o5)[0];al=(A5==AL)[I_];wm=np.load(W+'ex/cb_wm3.npy');q=(np.load(W+'ex/A200.npy')[:3,3]+.2*(np.load(W+'ex/cb_org.npy')+np.load(W+'ex/cb3_b.npy')[:,0])[::-1]-o)/.2;q=np.round(q).astype(int)[::-1];nn_=al.shape;s0=[max(0,v) for v in q];q0=[max(0,-v) for v in q];e=[min(nn_[i]-s0[i],wm.shape[i]-q0[i]) for i in range(3)];bun=np.zeros(nn_,bool);bun[tuple(slice(v,v+k) for v,k in zip(s0,e))]=wm[tuple(slice(v,v+k) for v,k in zip(q0,e))];del wm # lamelele albe ale arborelui vietii (ex_cbl3.py)
E_=lambda m:edt_.edt(np.ascontiguousarray(m),parallel=4)*.2;ex=dz[I_];co=al&~bun&(ex<float(os.environ.get('ADANC','10')))&((Y<-58)[None,:,None]|(abs(X)>30)[None,None]);l,c=label(co,np.ones((3,3,3)));s_=np.bincount(l.ravel())*.008;s_[0]=0;print('scoarta sub eticheta alba, mm3',round(s_.sum()),np.sort(s_)[::-1][:12].round());ok_=np.bincount(l.ravel(),weights=(ex<1.2).ravel(),minlength=len(s_))>0;ok_[0]=False;co=((s_>6)&ok_)[l];del l
# insulele albe ramase intre foite: tin de lobul
l,c=label(al&~co,np.ones((3,3,3)));s_=np.bincount(l.ravel())*.008;s_[0]=0;print('alb ramas',np.sort(s_)[::-1][:6].round());co|=al&(s_[l]<12);del l
c5=np.zeros(K.shape,np.uint8);w=np.argwhere(co);w5=np.unique(np.stack([r[2][w[:,0]],r[1][w[:,1]],r[0][w[:,2]]],1),axis=0);p=w5[:,::-1]*.5+o5;dm,jm=T_.query(p)
dl,jl=DT(N==0,return_indices=True);dl=dl[tuple(w5.T)]*.5;vl=N[tuple(q[tuple(w5.T)] for q in jl)];c5[tuple(w5.T)]=np.where(dm<dl+1.,C_[jm],vl);del jl
N=np.where(N>0,N,c5);G=np.zeros(K.shape,np.uint8);best=np.zeros(K.shape,np.float32);zn=binary_dilation(c5>0,iterations=4)&(N>0)
for c in range(1,10): f=gf((N==c).astype(np.float32),2.2);t=(f>best)&zn;G[t]=c;best[t]=f[t]
N[zn&(N!=10)]=G[zn&(N!=10)];print('scoarta regasita',round(time.time()-t0))
# 2. la 0,2 mm: banda din jurul hotarului se inunda de la maluri
r=[np.clip(np.round((c-o5[i])/.5).astype(int),0,n5[2-i]-1) for i,c in enumerate((X,Y,Z))];E=np.asarray(U[a[2]:b[2],a[1]:b[1],a[0]:b[0]])
j=DT(N==0,return_distances=False,return_indices=True);Nf=N[tuple(j)];H=np.zeros(N.shape,bool)
for ax in range(3):
    d=np.diff(Nf.astype(int),axis=ax)!=0;s1=[slice(None)]*3;s2=[slice(None)]*3;s1[ax]=slice(1,None);s2[ax]=slice(None,-1);H[tuple(s1)]|=d;H[tuple(s2)]|=d
D=edt_.edt(~H,parallel=4)*.5;BAND=float(os.environ.get('BANDA','2.4'));I_=np.ix_(r[2],r[1],r[0]);N2=Nf[I_];D2=D[I_].astype(np.float32);GM=(K>0)[I_]|co;print('banda',round(time.time()-t0))
J=gf(E.astype(np.float32),1.);cl=grey_closing(J,size=(7,7,7));el=np.clip(cl-J,0,60);del cl;el+=np.clip(.72-rL,0,.4)*90;el+=10*np.clip(1-D2/BAND,0,1);del J;print('relief',round(time.time()-t0))
mj=np.flatnonzero(abs(X)<=3.3) # la mijloc raman fisurile citite, la pasul scanarii
from multiprocessing import Pool
def fin(j): y,z=np.meshgrid(Y,Z);return vermis.puncte(np.c_[np.full(y.size,np.clip(X[j],-3,3)),y.ravel(),z.ravel()]).reshape(y.shape).astype(np.uint8)
with Pool(4) as p: Vm=np.stack(p.map(fin,mj),2)
b2=N2[:,:,mj];t=(Vm>0)&(b2!=10)&~((b2==9)&(Y[None,:,None]>-64)&(Vm<7))&~((b2==1)&(Vm==1)&False);N2[:,:,mj]=np.where(t,Vm+2,b2);liber=np.ones(N2.shape,bool);liber[:,:,mj]=~t
mk=np.where(GM&((D2>BAND)|~liber),N2,0).astype(np.int32)
for c in range(1,10): # fasiile inguste: miezul lor, chiar daca banda le-ar acoperi
    q=GM&(N2==c);far=E_(~((mk==c)&q))>BAND+.8;mk[q&far&(D2>.9)]=c
R_=watershed(np.clip(el*3,0,255).astype(np.uint8),mk,mask=GM);R_=R_.astype(np.uint8);R_[N2==10]=10;z=GM&(R_==10)&(N2!=10);R_[z]=N2[z];z=GM&(R_==0);R_[z]=N2[z];print('inundat',round(time.time()-t0),'mutat fata de harta de pornire, mm3',((R_!=N2)&GM).sum()*.008)
np.savez_compressed(W+'out/cbl_lob.npz',C=np.where(GM,R_,N2),conv=np.packbits((E_(~co)<=.5)&~bun),forma=np.array(co.shape),o=o,start=N,o5=o5,clase=np.array(CL));print(round(time.time()-t0))
