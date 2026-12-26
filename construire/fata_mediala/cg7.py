import sys;sys.path.insert(0,'/home/user/w/scripts/fata_mediala');import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from cg6 import *
from scipy.ndimage import grey_closing,grey_dilation,grey_erosion
XX='/home/user/w/ex/';U=np.load(XX+'u200.npy',mmap_mode='r');OU=np.array([-98.05,-134.05,-72.05]);a=np.floor((o-OU)/.2).astype(int)-2;b=np.ceil((o+(np.array(S[::-1])-1)*H-OU)/.2).astype(int)+3
from scipy.ndimage import map_coordinates as mc
u=gf(np.asarray(U[a[2]:b[2],a[1]:b[1],a[0]:b[0]]).astype(np.float32),.7)
gz,gy,gx=[(np.arange(S[i])*H+o[2-i]-OU[2-i])/.2-a[2-i] for i in range(3)]
F=mc(u,np.meshgrid(gz,gy,gx,indexing='ij'),order=1).astype(np.float32)
r=5;b_=np.stack(np.meshgrid(*[np.arange(-r,r+1)]*3,indexing='ij'));ball=(b_**2).sum(0)<=r*r
g2=np.where(deep,np.maximum(F,150),F);bt=grey_erosion(grey_dilation(g2,footprint=ball),footprint=ball)-g2
np.savez_compressed('/home/user/w/ex/fm/cg_v.npz',F=F.astype(np.uint8),bt=np.clip(bt,0,255).astype(np.uint8))
va=(bt>14)&~deep
vezi('/home/user/w/ex/fm/k9.png',[(va,(255,0,255),0),(iL,(255,0,0),1),(iR,(0,0,255),1)],[-44,-42,-40,-38,-36,-34,-32,-30,-28,-26,-24,-22,-20,-18,-14,-10,-5,0],zc,lambda y:zc(y)+30)
