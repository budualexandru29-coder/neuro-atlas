# Normalizarea intensitatii (camp de sensibilitate) pentru creierul ex vivo: nivel local SA (W) si SC (G)
import numpy as np,nibabel as nib,time
from scipy.ndimage import gaussian_filter,distance_transform_edt as edt,binary_dilation as dil,binary_erosion as ero,map_coordinates
X='/home/user/w/ex/';t0=time.time();say=lambda *a:print(round(time.time()-t0),*a,flush=True)
m=np.load(X+'m400.npy');mn=np.load(X+'mn400.npy');B=np.load(X+'A400.npy')
s=nib.load('/home/user/w/tf/tpl-MNI152NLin2009cAsym_seg-aseg_res-1_dseg.nii.gz');S=np.asarray(s.dataobj).astype(np.int16)
r=[np.clip(np.round((B[i,3]+.4*np.arange(m.shape[2-i])-s.affine[i,3])/s.affine[i,i]).astype(int),0,S.shape[i]-1) for i in range(3)];L=S[np.ix_(*r)].transpose(2,1,0);np.save(X+'aseg400.npy',L)
FL=46.;sl=(slice(1,None,3),)*3;a=m[sl].astype(np.float32);l=L[sl];mi=mn[sl]
tis=(a>58)&(mi>56) # esantioane in interiorul tesutului
near=dil(np.isin(l,(2,3,41,42)),iterations=3)&~dil(np.isin(l,(7,8,46,47,16,10,49,12,51,13,52,11,50,28,60)),iterations=1);cb=dil(np.isin(l,(7,8,46,47)),iterations=1)
def nsm(w,sg):
    k=sg/1.2;b=gaussian_filter(w.astype(np.float32),k);q=gaussian_filter(a*w,k)/np.maximum(b,1e-6);bad=b<4e-3
    j=edt(bad,return_distances=False,return_indices=True);return gaussian_filter(q[tuple(j)],1.5)
R=[]
for z,(w0,g0),sg in((near,((2,41),(3,42)),6.),(cb,((7,46),(8,47)),6.)):
    t=tis&z;W=nsm(t&np.isin(l,w0)&ero(np.isin(l,w0)),14);G=nsm(t&np.isin(l,g0)&(a>W*1.1),14)
    for it in range(7): mid=W+.5*(G-W);W=nsm(t&(a<mid),sg if it>1 else 9);G=np.maximum(nsm(t&(a>mid),sg if it>1 else 9),W*1.18)
    R.append((W,G));say('2 medii')
k=gaussian_filter(cb.astype(np.float32),1.5);W=R[0][0]*(1-k)+R[1][0]*k;G=R[0][1]*(1-k)+R[1][1]*k
c=[(np.arange(n)-1)/3 for n in m.shape];yy,xx=np.meshgrid(c[1],c[2],indexing='ij');o=[np.lib.format.open_memmap(X+f,'w+',np.float16,m.shape) for f in('W400.npy','G400.npy')]
for z in range(m.shape[0]):
    for q,p in zip((W,G),o): p[z]=map_coordinates(q,[np.full(yy.shape,c[0][z]),yy,xx],order=1,mode='nearest')
say('gata')
