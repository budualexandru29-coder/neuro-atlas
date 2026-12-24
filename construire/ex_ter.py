# Teritorii la 0,4 mm: emisfere, cerebel, trunchi. Limita urmeaza substanta alba si linia intunecata, nu eticheta de 1 mm
import numpy as np,time
from scipy.ndimage import distance_transform_edt as edt
from skimage.segmentation import watershed
X='/home/user/w/ex/';t0=time.time();say=lambda *a:print(round(time.time()-t0),*a,flush=True)
C=(slice(5,430),slice(25,560),slice(58,436));np.save(X+'crop.npy',np.array([[c.start,c.stop] for c in C]))
m=np.load(X+'m400.npy')[C].astype(np.float32);mn=np.load(X+'mn400.npy')[C];L=np.load(X+'aseg400.npy')[C];W=np.load(X+'W400.npy')[C].astype(np.float32);G=np.load(X+'G400.npy')[C].astype(np.float32)
FL=46.;n=(m-W)/np.maximum(G-W,4);tis=m>np.minimum(FL+.45*(W-FL),62);np.save(X+'n400.npy',n.astype(np.float16))
LH=(2,3,4,5,10,11,12,13,17,18,26,28,30,31);RH=(41,42,43,44,49,50,51,52,53,54,58,60,62,63);CB=(7,8,46,47,15)
T=np.zeros(L.shape,np.uint8);T[np.isin(L,LH)]=1;T[np.isin(L,RH)]=2;T[np.isin(L,CB)]=3;T[L==16]=4;T[np.isin(L,(14,24,85,251,252,253,254,255,77))]=5
j=edt(T==0,return_distances=False,return_indices=True);T=T[tuple(j)];del j;say('aseg')
g=np.where(T==3,2,np.where(T==4,3,1)).astype(np.uint8);dk=mn<FL+.62*(W-FL)
lev=np.where(dk,2,np.where(n<.45,0,1)).astype(np.uint8)
mk=np.zeros(T.shape,np.int16)
for q,mm in((1,5.),(2,4.),(3,2.)):
    a=g==q;zs=[np.where(a.any(x))[0] for x in((1,2),(0,2),(0,1))];b=tuple(slice(max(z[0]-2,0),z[-1]+3) for z in zs);mk[b][(edt(a[b])*.4>mm)&(lev[b]==(0 if q!=3 else lev[b]))&tis[b]]=q
from scipy.ndimage import label
lb,k=label((g==2)&(lev==0)&tis&(edt(g==2)>3));bc=np.bincount(lb.ravel());bc[0]=0;big=bc.argmax() # maduva indoita sub cerebel: componente separate de arborele vietii
zc=(np.arange(T.shape[0])+C[0].start)*.4-71.95
for i in np.where(bc>400)[0]:
    if i==big: continue
    q=lb==i;zz=zc[np.where(q.any((1,2)))[0]].mean();print('comp',i,bc[i]*.064/1000,'cm3 z',zz)
    if zz<-52: mk[q]=3
del lb
ws=watershed(lev,mk,mask=tis);say('watershed')
zc=(np.arange(T.shape[0])+C[0].start)*.4-71.95;xc=(np.arange(T.shape[2])+C[2].start)*.4-97.95
f=tis&(ws>0)&(ws!=g);a=f&(ws==2)&(g==1);b=f&(ws==1)&(g==2);c=f&(ws==3)&(g==2)&(zc[:,None,None]<-46)
hs=np.where(np.broadcast_to(xc[None,None],T.shape)<0,1,2);T[a]=3;T[b]=hs[b];T[c]=4;say('mutate',a.sum(),b.sum(),c.sum())
from scipy.ndimage import gaussian_filter,binary_dilation as dil
c=(T==3)&tis;k=((T==1)|(T==2))&tis;bd=dil(c,iterations=5)&dil(k,iterations=5)&(c|k);p=gaussian_filter(c.astype(np.float32),3.5);r=gaussian_filter((c|k).astype(np.float32),3.5);q=p>.5*r
T[bd&q]=3;f=bd&~q&c;T[f]=hs[f];np.save(X+'T.npy',T)
from PIL import Image
P=[]
for ax,i in((1,int((-62+133.95)/.4)-25),(1,int((-75+133.95)/.4)-25),(2,int((25+97.95)/.4)-58),(2,int((-3+97.95)/.4)-58)):
    a=np.clip(np.take(n,i,ax)*90+90,0,255);t=np.take(T,i,ax)*np.take(tis,i,ax);c=np.array([[0,0,0],[255,90,80],[90,220,90],[90,140,255],[255,220,80],[200,90,220]])[t];P.append((a[...,None]*.7+c*.25).astype(np.uint8)[::-1][:,:])
I=np.zeros((850,1070,3),np.uint8)
for k,p in enumerate(P): I[(k//2)*425:(k//2)*425+p.shape[0],(k%2)*535:(k%2)*535+p.shape[1]]=p
Image.fromarray(I).save(X+'ter.png')
