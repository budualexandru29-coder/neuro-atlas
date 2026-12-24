# felii marite: imagine cruda 0,2 mm + contur masca (br) si SA (wm). arg: out axa:pozitie_mni:centru1:centru2:semilatime ...
import numpy as np,sys
from scipy.ndimage import map_coordinates
from PIL import Image
X='/home/user/w/ex/';u=np.load(X+'u200.npy',mmap_mode='r');A=np.load(X+'A200.npy');B=np.load(X+'A400.npy');C=np.load(X+'crop.npy');O=B[:3,3]+.4*C[::-1,0]
MK=[(np.load(X+f,mmap_mode='r'),c) for f,c in ((sys.argv[2],(255,70,60)),(sys.argv[3],(90,160,255)))]
out=[]
for a in sys.argv[4:]:
    ax,p,c1,c2,h=a.split(':');p,c1,c2,h=map(float,(p,c1,c2,h));N=520;t=np.linspace(-h,h,N);U,V=np.meshgrid(t+c1,-t+c2)
    P={'x':(np.full(U.shape,p),U,V),'y':(U,np.full(U.shape,p),V),'z':(U,V,np.full(U.shape,p))}[ax];P=np.stack(P,-1)
    def sm(vol,O,s,order):
        f=(P-O)/s;f=f[...,::-1];lo=np.maximum(np.floor(f.reshape(-1,3).min(0)).astype(int)-2,0);hi=np.ceil(f.reshape(-1,3).max(0)).astype(int)+3
        return map_coordinates(np.asarray(vol[tuple(slice(q,w) for q,w in zip(lo,hi))]).astype(np.float32),[f[...,k]-lo[k] for k in range(3)],order=order,mode='constant')
    g=sm(u,A[:3,3],A[0,0],1);g=np.clip((g-40)*1.35,0,255).astype(np.uint8);r=np.stack([g]*3,-1);o=r.copy()
    for m,c in MK:
        l=sm((lambda q:q)(m),O,.4,0)>.5;e=(l!=np.roll(l,1,0))|(l!=np.roll(l,1,1));o[e]=c
    out.append(np.concatenate([r,o],1))
k=int(np.ceil(len(out)/2));rows=[np.concatenate(out[i*2:i*2+2] if len(out[i*2:i*2+2])==2 else out[i*2:i*2+2]+[np.zeros_like(out[0])],1) for i in range(k)]
Image.fromarray(np.concatenate(rows,0)).save(sys.argv[1],quality=88)
