# Cerebelul ex vivo la 0,2 mm: arborele vietii, foliile si suprafata lor
import numpy as np,time,sys
from scipy.ndimage import gaussian_filter,label,distance_transform_edt as edt,binary_dilation as dil,binary_erosion as ero,binary_opening as opn,generate_binary_structure as gbs,zoom
X='/home/user/w/ex/';t0=time.time();say=lambda *a:print(round(time.time()-t0),*a,flush=True)
u=np.load(X+'u200.npy',mmap_mode='r');C=np.load(X+'crop.npy');T=np.load(X+'T.npy',mmap_mode='r');A200=np.load(X+'A200.npy')
c=np.asarray(T==3);r=[np.where(c.any(a))[0] for a in((1,2),(0,2),(0,1))];lo=[max(int(q[0])-4,0) for q in r];hi=[int(q[-1])+5 for q in r]
c=c[lo[0]:hi[0],lo[1]:hi[1],lo[2]:hi[2]];up=lambda a:a.repeat(2,0).repeat(2,1).repeat(2,2)
s=[2*(lo[i]+C[i,0]) for i in range(3)];m=np.asarray(u[s[0]:s[0]+2*c.shape[0],s[1]:s[1]+2*c.shape[1],s[2]:s[2]+2*c.shape[2]]).astype(np.float32)
c=up(c)[:m.shape[0],:m.shape[1],:m.shape[2]];c=gaussian_filter(c.astype(np.float32),4)>.5;say(m.shape)
np.save(X+'cb_org.npy',np.array(s))
FL=46.;tis=(m>FL+26)&c
n=np.load(X+'cb_n.npy').astype(np.float32) if len(sys.argv)>1 else None
if n is None:
    # normalizare locala: cuantile pe blocuri pentru SC (molecular+granular, luminos) si SA
    def q(w,sg):
        f=4;a=(m*w)[2::f,2::f,2::f];b=w[2::f,2::f,2::f].astype(np.float32);k=sg/.2/f;n=gaussian_filter(b,k);a=gaussian_filter(a,k)/np.maximum(n,1e-4)
        j=edt(n<2e-3,return_distances=False,return_indices=True);a=a[tuple(j)];return zoom(a,[m.shape[i]/a.shape[i] for i in range(3)],order=1)
    M=q(tis,5);W=q(tis&(m<M),5);G=q(tis&(m>M),5)
    for _ in range(3): mid=.5*(W+G);W=q(tis&(m<mid)&ero(c,iterations=6),5);G=q(tis&(m>mid),5)
    say('norm',np.median(W[tis]),np.median(G[tis]))
    n=(m-W)/np.maximum(G-W,6);
    np.save(X+'cb_n.npy',n.astype(np.float16))

# maduva spinarii este indoita sub cerebel in piesa anatomica: o scot
zz=A200[2,3]+.2*(s[0]+np.arange(m.shape[0]));low=int((zz<-54).sum());q=(n[:low]<.55)&tis[:low];co=edt(q)*.2>1.7;lb,k=label(co);z=np.bincount(lb.ravel());z[0]=0;print('maduva: componente',[(int(i),int(z[i])) for i in np.argsort(-z)[:5]],[np.round(np.argwhere(lb==i).mean(0)*.2+[zz[0],A200[1,3]+.2*s[1],A200[0,3]+.2*s[2]],1).tolist() for i in np.argsort(-z)[:5] if z[i]>0])
co=np.isin(lb,[i for i in range(1,k+1) if z[i]>300 and abs(np.argwhere(lb==i)[:,2].mean()*.2+A200[0,3]+.2*s[2])<16]);d=edt(~co)*.2;rm=(d<3.4)&((n[:low]<.72)|(d<2.2));tis[:low]&=~rm;say('scos cm3',rm.sum()*.008/1000)
wm=tis&(n<.5)&~dil(~(m>FL+26),iterations=2)
lab,k=label(wm,gbs(3,2));b=np.bincount(lab.ravel());b[0]=0;wm=lab==b.argmax();say('SA cm3',b.max()*.008/1000);del lab
np.save(X+'cb_wm.npy',wm);
D,ix=edt(~wm,return_indices=True);D=D.astype(np.float32)*.2;ix=ix.astype(np.int16)
gm=tis&~wm&(D<3.2);sk=np.zeros(gm.shape,bool)
for a in range(3):
    s1=[slice(None)]*3;s2=[slice(None)]*3;s1[a]=slice(1,None);s2[a]=slice(None,-1);s1=tuple(s1);s2=tuple(s2)
    d=sum((ix[i][s1].astype(np.float32)-ix[i][s2])**2 for i in range(3));e=(d>(1.5/.2)**2)&(D[s1]>.55)&(D[s2]>.55)&gm[s1]&gm[s2];k1=m[s1]<=m[s2];sk[s1]|=e&k1;sk[s2]|=e&~k1
del ix;o=(gm&~sk&(n>-.4))|wm;o=opn(o,gbs(3,1))|wm;lab,k=label(o);b=np.bincount(lab.ravel());b[0]=0;o=lab==b.argmax();say('cerebel cm3',b.max()*.008/1000)
np.save(X+'cb.npy',o)
sys.path.insert(0,'/home/user/w/scripts');from ex_view import view;from PIL import Image
f=gaussian_filter(o.astype(np.float32),.8);P=[view(f,1,-1),view(f,1,1)[:,::-1],view(f,0,1),view(f,0,-1)[:,::-1]]
a=np.clip(n*90+90,0,255).astype(np.uint8);k=a.shape[1]//2;z=np.stack([a[:,k]]*3,-1);z[(o[:,k]^ero(o[:,k]))]=[255,70,60];z[wm[:,k]^ero(wm[:,k])]=[80,140,255]
w=max(p.shape[1] for p in P);h1,h2=P[0].shape[0],P[2].shape[0];I=np.zeros((h1*2+h2,2*w,3),np.uint8)
for p,(y,x) in zip(P,((0,0),(0,w),(h1,0),(h1,w))): I[y:y+p.shape[0],x:x+p.shape[1]]=p[...,None]
I[h1+h2:h1*2+h2,:z.shape[1]]=z[::-1];Image.fromarray(I).save(X+'cb.png')
