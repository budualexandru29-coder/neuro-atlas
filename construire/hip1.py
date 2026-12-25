# Hipotalamusul, refacut pe scanarea ex vivo la 0,2 mm. Peretele ventriculului III, tuberul, corpii mamilari, coloana fornixului si tractul mamilotalamic se vad pe scanare si sunt decupate din ea;
# nucleii (atlasul Neudorfer 2020) nu se vad, deci impart intre ei tesutul ramas: fiecare tine locul pe care il are in atlas, iar golurile dintre ei revin celui mai apropiat. Ruleaza dupa ad3 -> out/hip_{s,d}.pkl
import sys;sd=sys.argv[1];sys.argv=['x','n']
from ad3 import *
import ad3
from ad1 import umple
from scipy.ndimage import gaussian_filter as gf,label,binary_fill_holes,distance_transform_edt
OX=np.array([-98.05,-134.05,-72.05]);h=.2;sg=-1 if sd=='s' else 1 # stanga = x MNI negativ
lo=np.array([-1.,-17.,-27.]) if sg>0 else np.array([-13.,-17.,-27.]);n=np.array([70,140,190]);i0=np.round((lo-OX)/h).astype(int);o=OX+h*i0
U=np.asarray(np.load(X+'u200.npy',mmap_mode='r')[i0[2]:i0[2]+n[2],i0[1]:i0[1]+n[1],i0[0]:i0[0]+n[0]]).astype(np.float32);V=gf(U,.7)
zz,yy,xx=[a.astype(np.float32) for a in np.meshgrid(*[o[k]+h*np.arange(n[k]) for k in(2,1,0)],indexing='ij')];lat=xx*sg
pk=pickle.load(open(W+f'out/ad_{sd}.pkl','rb'));vox=lambda P,F:umple(np.asarray(P,float),F,o,n,h)
at=lambda i:vox(*(lambda q:(ap(Ti,q[0]),q[1]))(ia(next(s for s in S if s['id']==i))[:2]))
hy=vox(pk['hypothalamus-'+sd]['v'],pk['hypothalamus-'+sd]['f'])|at('hypothalamus-'+sd)
gri=float(np.median(V[hy&(V>np.percentile(V[hy],40))]));Tis=V>.55*gri;say('gri',round(gri),'tesut',round(float(Tis.mean()),2))
z=np.load(W+'neu/crop.npz');LN,AN=z['L'],z['A'];r=0 if sd=='d' else 1
def neu(k): c=np.stack([(a-AN[j,3])/.25 for j,a in enumerate((xx,yy,zz))]);return mc((LN==k).astype(np.float32),c,order=1)>.5
# --- corpul mamilar: raze din centru pana la capsula
c0=np.array([2.6*sg,-8.6,-14.4]);m=neu(9+r)&Tis;say('mamilar atlas',np.round([xx[m].mean(),yy[m].mean(),zz[m].mean()],1))
ph=np.pi*(3-5**.5);k_=np.arange(900);cz=1-2*(k_+.5)/900;dr=np.stack([np.sqrt(1-cz**2)*np.cos(ph*k_),np.sqrt(1-cz**2)*np.sin(ph*k_),cz],1);R_=np.arange(1.4,4.,.1)
for it in range(3):
    P=c0+dr[:,None]*R_[None,:,None];q=np.moveaxis((P-o)/h,-1,0)[::-1];pr=mc(gf(U,.9),q,order=1);lt=P[...,0]*sg
    sus=(pr>.93*gri);jos=(pr<.6*gri)|(lt<.05);bo=sus|jos;rr=np.where(bo.any(1),R_[bo.argmax(1)],np.nan);w=np.exp(18*(dr@dr.T-1));ok=np.isfinite(rr);med=np.array([np.median(rr[ok&(w[j]>.15)]) if (ok&(w[j]>.15)).any() else 2.6 for j in range(900)]);med=(w@med)/w.sum(1);c0=c0+(dr*med[:,None]).mean(0)*1.5
v3=np.stack([xx-c0[0],yy-c0[1],zz-c0[2]],-1);dist=np.linalg.norm(v3,axis=-1);MM=np.zeros(Tis.shape,bool);b=dist<4.4;from scipy.spatial import cKDTree;_,j=cKDTree(dr).query(v3[b]/np.maximum(dist[b],1e-3)[:,None]);MM[b]=dist[b]<med[j];MM&=(lat>.05);say('mamilar centru',c0.round(1),'raza',med.min().round(1),med.max().round(1),'mm3',round(MM.sum()*h**3))
# --- coloana fornixului si tractul mamilotalamic: cel mai intunecat drum prin repere citite pe felii, cu grosimea masurata in jurul lui
from skimage.graph import route_through_array
from scipy.ndimage import gaussian_filter1d as g1
V1=gf(U,1.3);cost=np.clip((V1/gri-.62)/.3,.03,3)**2+.02;mg=E(Tis,h);cost+=np.clip(1.5-mg,0,1.5)*1.5;cost[~Tis]=60;fin=lambda p:np.round((np.array(p)-o)/h).astype(int)[::-1]
def tub(rep,rm):
    N=[]
    for p in rep:
        c=np.clip(fin([p[0]*sg,p[1],p[2]]),8,np.array(V.shape)-9);w=V1[tuple(slice(k-7,k+8) for k in c)]/gri+sum((g_/7.)**2 for g_ in np.mgrid[-7:8,-7:8,-7:8])*.06;w=np.where(mg[tuple(slice(k-7,k+8) for k in c)]<.9,9,w);N.append(tuple(np.array(np.unravel_index(w.argmin(),w.shape))+c-7))
    P=[N[0]]
    for a_,b_ in zip(N,N[1:]): P+=route_through_array(cost,a_,b_,fully_connected=True,geometric=True)[0][1:]
    P=g1(np.array(P,float),13,axis=0,mode='nearest');I=np.round(P).astype(int);w=np.ones(V.shape,bool);w[tuple(I.T)]=False;d,j=distance_transform_edt(w,return_indices=True);d*=h
    # raza: volumul intunecat din jurul fiecarei bucati de drum
    il=np.full(V.shape,-1);il[tuple(I.T)]=np.arange(len(I));pr=il[tuple(j)];b=(d<2.)&(V1<.9*gri)&Tis;ar=np.bincount(pr[b],minlength=len(I))*h**3/(np.linalg.norm(np.gradient(P,axis=0),axis=1)*h+1e-3);rz=g1(np.clip(np.sqrt(g1(ar,6)/np.pi),*rm),18)
    say('tub raza',rz.min().round(2),rz.mean().round(2),rz.max().round(2),'intunecare',np.round(np.median(V1[tuple(I.T)])/gri,2),'repere',[tuple((o+h*np.array(q)[::-1]).round(1)) for q in N]);return (rz[pr]-d).astype(np.float32)
FXf=tub([(1.6,3.6,2.4),(1.9,2.4,0),(2.7,1.1,-2.5),(3.4,.8,-5.8),(4.6,-.2,-8.6),(5.2,-2.1,-10.8),(5,-4.6,-12.5),(4,-7.7,-14.)],(.8,1.2));MTf=tub([(2.7,-8.5,-12),(3.1,-9.6,-10.4),(3.3,-10.6,-8.2),(3.6,-10.,-4.5),(3.4,-9,-1.5),(3,-8.5,2.)],(.55,.85))
FX=FXf>0;MT=MTf>0
# --- domeniul: tesutul din conturul vechi, plus podeaua (tuber cinereum) urmarita pana la infundibul
HP=pickle.load(open(W+'out/hip_hipofiza.pkl','rb'));OT=np.logical_or.reduce([vox(HP[i]['v'],HP[i]['f']) for i in('tractus-opticus-'+sd,'chiasma-opticum','neurohypophysis','adenohypophysis')]);pod=Tis&(lat<4.5)&(lat>=0)&(zz<-13.5)&(zz>-23)&(yy>-7.5)&(yy<2.4)&~MM&(zz<-15.6-.62*(yy+6.5)+2.6);H=(E(E(~hy,h)<=1.4,h)>1.4)|hy;H=(H|pod)&Tis&(lat>=0)&~(E(~OT,h)<.25)
H&=~MM&~FX&~MT;H=E(E(H,h)<=.35,h)>0 if 0 else H;H=gf(H.astype(np.float32),1.5)>.5;H&=~MM&~FX&~MT;l,_=label(H);c=np.bincount(l.ravel());c[0]=0;H=l==c.argmax();say('domeniu mm3',round(H.sum()*h**3),'din care podea',round((pod&H&~hy).sum()*h**3))
# --- nucleii isi impart domeniul
hN={'nucleus-preopticus-medialis':9,'nucleus-suprachiasmaticus':.45,'nucleus-supraopticus':.8,'nucleus-paraventricularis-hypothalami':1.1,'area-hypothalamica-anterior':9,'nucleus-periventricularis-hypothalami':.35,'nucleus-periventricularis-dorsalis-hypothalami':.7,'nucleus-arcuatus-hypothalami':3.,'nucleus-ventromedialis-hypothalami':1.6,'nucleus-dorsomedialis-hypothalami':1.6,'area-hypothalamica-lateralis':9,'nucleus-tuberomammillaris':1.,'nucleus-posterior-hypothalami':9} # cat are voie sa creasca fiecare, in mm
NU=list(hN);D=[]
for i in NU: m=vox(pk[i+'-'+sd]['v'],pk[i+'-'+sd]['f']);d=(E(~m,h)-E(m,h)).astype(np.float32);d[d>hN[i]]+=50;D.append(gf(np.minimum(d,60),0) if 0 else d)
D=np.stack(D);LB=np.where(H,D.argmin(0),-1).astype(np.int16)
for k in range(len(NU)): # fiecare nucleu ramane dintr-o bucata; resturile trec la vecin
    l,q=label(LB==k)
    if q>1: c=np.bincount(l.ravel());c[0]=0;LB[(l>0)&(l!=c.argmax())]=-2
j=distance_transform_edt(LB<0,return_distances=False,return_indices=True);LX=LB[tuple(j)]
G=np.stack([gf((LX==k).astype(np.float32),.42/h) for k in range(len(NU))]);s2=np.sort(G,0)[-2:];OUT={}
F0=gf(H.astype(np.float32),1.3)-.5;F0=np.minimum(F0,np.minimum(-(np.clip(FXf,-1,1)),-(np.clip(MTf,-1,1)))+.02);oz=o
for k,i in enumerate(NU):
    f=np.minimum((G[k]-np.where(G[k]>=s2[1],s2[0],s2[1]))*2,F0*1.);v0=(f>0).sum()*h**3;say(i,'mm3',round(v0,1));OUT[i+'-'+sd]=dict(supraf(f,oz,.09,tau=5),vol=v0)
MMf=gf(MM.astype(np.float32),1.6)-.5;OUT['corpus-mammillare-'+sd]=dict(supraf(MMf,oz,.08,tau=4),vol=MM.sum()*h**3)
W_=gf((H|MM|FX|MT&(zz<-6)).astype(np.float32),1.3)-.5;W_=np.minimum(W_,gf((hy|H|MM).astype(np.float32),2.)-.4);OUT['hypothalamus-'+sd]=supraf(W_,oz,.12,tau=5)
OUT['tractus-mammillothalamicus-'+sd]=supraf(np.clip(MTf,-1,1),oz,.09,tau=5);OUT['columna-fornicis-'+sd]=supraf(np.clip(FXf,-1,1),oz,.09,tau=5)
pickle.dump(OUT,open(W+f'out/hip_{sd}.pkl','wb'));LB[LB==-2]=LX[LB==-2]
np.savez_compressed(X+f'hip_{sd}.npz',V=V.astype(np.float16),o=o,hy=hy,FX=FX,MT=MT,MM=MM,Tis=Tis,OT=OT,LB=LB)
