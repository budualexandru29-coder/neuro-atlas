# SA/SC, scheletul santurilor si masca piala pe emisfere, la 0,4 mm
import numpy as np,time
from scipy.ndimage import gaussian_filter,label,distance_transform_edt as edt,binary_dilation as dil,binary_erosion as ero,binary_opening as opn,binary_closing as clo,generate_binary_structure as gbs
X='/home/user/w/ex/';t0=time.time();say=lambda *a:print(round(time.time()-t0),*a,flush=True)
C=tuple(slice(*c) for c in np.load(X+'crop.npy'))
m=np.load(X+'m400.npy')[C].astype(np.float32);mn=np.load(X+'mn400.npy')[C];L=np.load(X+'aseg400.npy')[C];W=np.load(X+'W400.npy')[C].astype(np.float32);G=np.load(X+'G400.npy')[C].astype(np.float32)
FL=46.;n=np.load(X+'n400.npy').astype(np.float32);tis=m>np.minimum(FL+.45*(W-FL),62);T=np.load(X+'T.npy')
xmid=int(round((0+97.95)/.4))-58
wm=tis&(n<.5)&(T!=3)&(T!=4);fil=np.isin(L,(4,5,10,11,12,13,26,28,43,44,49,50,51,52,58,60,14,251,252,253,254,255,17,18,53,54,31,63));fil_in=np.isin(L,(4,5,10,11,12,13,26,28,43,44,49,50,51,52,58,60,14,251,252,253,254,255,31,63))
core=opn(wm&~dil(~tis,iterations=2),gbs(3,1))|fil_in;lab,k=label(core);b=np.bincount(lab.ravel());b[0]=0;core=lab==b.argmax();del lab;say('miez SA',core.sum()*.064/1000)
wm=(dil(core,gbs(3,1),iterations=2)&wm&~dil(~tis,iterations=1))|core;wm|=clo(wm,iterations=1)&(n<.8)
np.save(X+'wm.npy',wm)
D,ix=edt(~wm,return_indices=True);D=D.astype(np.float32)*.4;ix=ix.astype(np.int16);say('edt')
gm=tis&~wm&(D<5.2)&(T!=3)&(T!=4)
# hipocamp si amigdala: tesut interior, umplut
gm|=np.isin(L,(17,18,53,54))&tis&~wm
hemi=T.copy();x=np.arange(L.shape[2])
h=np.where(np.isin(T,(1,2)),T,np.where(x[None,None]<xmid,1,2)).astype(np.uint8);hx=h[ix[0],ix[1],ix[2]];h=np.where(gm&(D<5.2),hx,h);del hx
sk=np.zeros(gm.shape,bool)
for a in range(3): # voxeli vecini care apartin unor maluri diferite
    s1=[slice(None)]*3;s2=[slice(None)]*3;s1[a]=slice(1,None);s2[a]=slice(None,-1);s1=tuple(s1);s2=tuple(s2)
    d=sum((ix[c][s1].astype(np.float32)-ix[c][s2])**2 for c in range(3));q=(d>(2.6/.4)**2)&(D[s1]>1.3)&(D[s2]>1.3)&gm[s1]&gm[s2];q|=(h[s1]!=h[s2])&gm[s1]&gm[s2]
    k1=m[s1]<=m[s2];sk[s1]|=q&k1;sk[s2]|=q&~k1
del ix;say('schelet',int(sk.sum()))
dark=mn<FL+.62*(W-FL)
br=(wm|(gm&~sk&~dark));br=opn(br,gbs(3,1))|wm
np.save(X+'gm.npy',gm);np.save(X+'sk.npy',sk);np.save(X+'h.npy',h);np.save(X+'D.npy',D.astype(np.float16))
o=np.zeros(br.shape,np.uint8)
for q in(1,2):
    lab,k=label(br&(h==q));b=np.bincount(lab.ravel());b[0]=0;o[lab==b.argmax()]=q;say('emisfera',q,b.max()*.064/1000,'cm3')
np.save(X+'br.npy',o)
from PIL import Image
P=[]
def pic(ax,i):
    a=np.clip(np.take(n,i,ax)*90+90,0,255).astype(np.uint8);r=np.stack([a]*3,-1);w=np.take(wm,i,ax);v=np.take(o,i,ax)
    e=lambda q:(q^ero(q));r[e(w)]=[80,140,255];r[e(v==1)]=[255,80,60];r[e(v==2)]=[80,230,90];return r[::-1]
A=[pic(0,215),pic(1,250),pic(2,xmid-70),pic(1,120)]
H=np.zeros((900,1120,3),np.uint8)
for a,(y,x_) in zip(A,((0,0),(0,385),(450,385),(540,0))): a=a[:900-y,:1120-x_];H[y:y+a.shape[0],x_:x_+a.shape[1]]=a
Image.fromarray(H).save(X+'seg.png')
