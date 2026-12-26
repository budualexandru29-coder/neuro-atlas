# Maduva specimenului, pliata sub cerebel in scanare: masca la 0,4 mm, ca sa nu fie etichetata cerebel -> out/cordon.npz
import sys;sys.path.insert(0,'/home/user/w/scripts')
import numpy as np
from scipy.ndimage import distance_transform_edt as E,label,gaussian_filter as gf
W='/home/user/w/';U=np.load(W+'ex/u200.npy',mmap_mode='r');O=np.array([-98.05,-134.05,-72.05]);lo=np.array([-22,-106,-71.8]);hi=np.array([22,-40,-48]);i0=np.round((lo-O)/.2).astype(int);i1=np.round((hi-O)/.2).astype(int)
B=gf(np.asarray(U[i0[2]:i1[2],i0[1]:i1[1],i0[0]:i1[0]]).astype(np.float32),.8)[::2,::2,::2];o=O+i0*.2
z,y,x=np.meshgrid(*[np.arange(n)*.4+a for n,a in zip(B.shape,o[::-1])],indexing='ij',sparse=True)
m=(B>72)&(B<158)&(np.abs(x)<17);e=E(np.pad(m,1))[1:-1,1:-1,1:-1]*.4>1.25;l,k=label(e);s=tuple(np.round((np.array([-65.,-76.,1.5])-o[::-1])/.4).astype(int));print('samanta',B[s],l[s]);n=np.bincount(l.ravel());n[0]=0;print('piese',[(int(i),n[i],(np.argwhere(l==i).mean(0)*.4+o[::-1]).round(0)) for i in np.argsort(-n)[:6]])
c=l==(l[s] or n.argmax());c=(E(~c)*.4<1.75)&(B>60)&(B<200)&((y<-46)|(z<-62)) # inapoi pana la marginea luminoasa (substanta cenusie si radacinile)
q=np.argwhere(c)*.4+o[::-1];print(c.sum()*.064,q.min(0),q.max(0));np.savez_compressed(W+'out/cordon.npz',c=c,o=o)
import cv2;r=[]
for z_ in(-52,-55,-58,-60,-62,-64,-66): k_=int(round((z_-o[2])/.4));im=cv2.cvtColor(np.clip(B[k_],0,255).astype(np.uint8),cv2.COLOR_GRAY2BGR);im[c[k_]]=im[c[k_]]//2+np.array([0,0,120],np.uint8);r.append(cv2.resize(im[::-1],None,fx=3,fy=3))
for x_ in(-3,0,4): k_=int(round((x_-o[0])/.4));im=cv2.cvtColor(np.clip(B[:,:,k_],0,255).astype(np.uint8),cv2.COLOR_GRAY2BGR);im[c[:,:,k_]]=im[c[:,:,k_]]//2+np.array([0,0,120],np.uint8);r.append(cv2.resize(im[::-1],None,fx=3,fy=3))
a=np.concatenate(r[:7],1);b=np.concatenate(r[7:],1);W_=max(a.shape[1],b.shape[1]);cv2.imwrite('/tmp/cord.jpg',np.concatenate([np.pad(t,((0,0),(0,W_-t.shape[1]),(0,0))) for t in(a,b)]))
