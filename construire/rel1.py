# Relieful trunchiului, pasul 1: suprafata tesutului pe scanarea ex vivo la 0,2 mm -> ex/rel1.npz (camp f, 0,2 mm, spatiul MNI)
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
from taieturi import *
from scipy.ndimage import binary_opening,binary_closing,distance_transform_edt
H=.2;OX=np.array([-98.05,-134.05,-72.05])
lo=np.array([-24.05,-58.05,-71.05]);hi=np.array([24,-6,0.]);i0=np.round((lo-OX)/H).astype(int);n=np.ceil((hi-lo)/H).astype(int);o=OX+i0*H
u=np.load(X+'u200.npy',mmap_mode='r')[i0[2]:i0[2]+n[2],i0[1]:i0[1]+n[1],i0[0]:i0[0]+n[0]].astype(np.float32)
ids=[i for i,s in enumerate(S) if s['g']=='bs'];V,F,L,B=bucati(ids);U=umple(V,F,o,n,H);say('U',U.sum()*H**3)
sd=E(U,H)-E(~U,H)
g=gf(u,.22/H)
if __name__=='__main__':
    np.savez('/home/user/w/ex/rel_in.npz',u=u.astype(np.uint8),sd=sd.astype(np.float16),o=o)
