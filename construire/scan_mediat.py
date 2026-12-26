# Scanarea originala de 0,2 mm (nemascata) mediata pe grila etichetelor de 0,5 mm -> ex/u5.npy; g5.npy este mascata si ascunde tesut la baza cerebelului si la capatul bulbului
import numpy as np
from scipy.ndimage import uniform_filter as uf
U=np.load('/home/user/w/ex/u200.npy',mmap_mode='r');OU=np.array([-98.05,-134.05,-72.05]);O=np.array([-72,-107.5,-69]);sh=(305,369,289);k=[np.round((np.arange(n)*.5+O[c]-OU[c])/.2).astype(int) for n,c in zip(sh,(2,1,0))];R=np.zeros(sh,np.uint8)
for i in range(0,305,20):
    kz=k[0][i:i+20];a=kz[0]-2;b=kz[-1]+3;pad=max(0,-a);S=np.asarray(U[max(a,0):b]).astype(np.float32);S=uf(S,(3,3,3))
    R[i:i+20]=S[(kz-max(a,0)).clip(0,len(S)-1)][:,k[1].clip(0,U.shape[1]-1)][:,:,k[2].clip(0,U.shape[2]-1)].clip(0,255)
np.save('/home/user/w/ex/u5.npy',R)
