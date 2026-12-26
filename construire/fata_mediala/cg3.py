import sys;sys.argv=['x','proba'];sys.path.insert(0,'/home/user/w/scripts')
from common import *
from scipy.ndimage import gaussian_filter as gf,map_coordinates as mc,label,distance_transform_edt as edt,binary_dilation as dil,binary_opening as opn
from skimage.segmentation import watershed
X=W+'ex/';z=np.load('/home/user/w/ex/fm/cg_old.npz');o=z['o'];H=float(z['H']);iL,iR=z['L'],z['R'];S=iL.shape
U=np.load(X+'u200.npy',mmap_mode='r');OU=np.array([-98.05,-134.05,-72.05]);a=np.floor((o-OU)/.2).astype(int)-2;b=np.ceil((o+(np.array(S[::-1])-1)*H-OU)/.2).astype(int)+3
u=np.asarray(U[a[2]:b[2],a[1]:b[1],a[0]:b[0]]).astype(np.float32);u=gf(u,.9);kk,jj,ii=np.indices(S);P=np.stack([ii,jj,kk],-1)*H+o;q=((P-OU)/.2-a);G=mc(u,[q[...,2],q[...,1],q[...,0]],order=1).astype(np.float32);del u,q
xx,yy,zz=P[...,0],P[...,1],P[...,2]
w=watershed(-gf(G,1.),np.where((xx<=-6)&(G>30),1,np.where((xx>=6)&(G>30),2,0)))
B=np.load('/home/user/w/ex/fm/vol.npy');v=np.clip(np.round((P-np.array([-72,-107.5,-69]))*2).astype(int),0,np.array(B.shape[::-1])-1);A=B[v[...,2],v[...,1],v[...,0]]
np.savez_compressed('/home/user/w/ex/fm/cg_in.npz',G=G,w=w.astype(np.int8),A=A)
