import sys;sys.path.insert(0,'/home/user/w/scripts')
import numpy as np;from scipy.ndimage import map_coordinates
from PIL import Image
D=(float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3])) if len(sys.argv)>3 else (0,0,0)
E=np.load('/home/user/w/neu/crop.npz');L=E['L'];A=E['A'];u=np.load('/home/user/w/ex/m400.npy',mmap_mode='r');B=np.load('/home/user/w/ex/A400.npy')
rng=np.random.default_rng(3);pal=rng.integers(70,255,(64,3));w=.1;ims=[]
def slab(ax,p):
    if ax=='y': X,Z=np.meshgrid(np.arange(-20,20,w),np.arange(4,-22,-w));P=np.stack([X,np.full(X.shape,p),Z],-1)
    if ax=='x': Y,Z=np.meshgrid(np.arange(-24,14,w),np.arange(4,-22,-w));P=np.stack([np.full(Y.shape,p),Y,Z],-1)
    f=(P-B[:3,3])/.4;z0=[max(int(f[...,k].min())-2,0) for k in(2,1,0)];z1=[int(f[...,k].max())+4 for k in(2,1,0)];s=np.asarray(u[z0[0]:z1[0],z0[1]:z1[1],z0[2]:z1[2]]).astype(np.float32)
    g=map_coordinates(s,[f[...,2]-z0[0],f[...,1]-z0[1],f[...,0]-z0[2]],order=1);g=np.clip((g-60)*1.7,0,255)
    q=(P-np.array(D)-A[:3,3])/.25;l=map_coordinates(L,[q[...,k] for k in range(3)],order=0,mode='constant');rgb=np.repeat(g[...,None],3,2).astype(np.uint8);e=(l!=np.roll(l,1,0))|(l!=np.roll(l,1,1));o=rgb.copy();o[e]=pal[np.maximum(l,np.roll(l,1,0))[e]];return np.concatenate([rgb,o],1)
r=[slab('y',p) for p in(3,0,-3,-6,-9,-13)];h=min(x.shape[0] for x in r);r+=[slab('x',p)[:, :800] for p in(3,)]
r=[np.asarray(Image.fromarray(x).resize((800,260*1))) for x in r]+[np.asarray(Image.fromarray(slab('x',-3)).resize((800,260)))]
Image.fromarray(np.concatenate([np.concatenate(r[:4],0),np.concatenate(r[4:],0)],1)).resize((1800,1170)).save('/home/user/w/out/neu.png')
