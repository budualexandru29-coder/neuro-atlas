# Lumina scoartei cerebelului pe scanarea de 0,2 mm: spre spate si spre margini semnalul scade, iar scoarta pare substanta alba. Aici se masoara lumina scoartei din jurul fiecarui punct -> out/cbl_lumina.npz (raport r = semnal / scoarta, uint8 *160)
import sys,os,time;sys.path.insert(0,'/home/user/w/scripts');t0=time.time()
import numpy as np,edt as edt_
from scipy.ndimage import gaussian_filter as gf,percentile_filter,zoom,maximum_filter,label
W='/home/user/w/';U=np.load(W+'ex/u200.npy',mmap_mode='r');OU=np.array([-98.05,-134.05,-72.05]);z=np.load(W+'out/cbl_lob.npz');o=z['o'];n=z['C'].shape;a=np.round((o-OU)/.2).astype(int)
E=np.asarray(U[a[2]:a[2]+n[0],a[1]:a[1]+n[1],a[0]:a[0]+n[2]]).astype(np.float32);A=np.load('/tmp/tr/L3.npy');OA=np.array([-72,-107.5,-69]);ix=[np.clip(np.round((o[i]+.2*np.arange(n[2-i])-OA[i])/.5).astype(int),0,A.shape[2-i]-1) for i in range(3)]
L=A[np.ix_(ix[2],ix[1],ix[0])];m=(L>=168)&(L<=196);print('interior',m.sum()*.008,round(time.time()-t0))
J=gf(E,.8);k=4;cut=lambda v:v[:n[0]//k*k,:n[1]//k*k,:n[2]//k*k].reshape(n[0]//k,k,n[1]//k,k,n[2]//k,k)
mi=m&(edt_.edt(m,parallel=4)*.2>.5) # fara marginea cu lichid
P=np.where(mi,J,0);P[P>225]=0;hi=cut(P).max((1,3,5));w=(hi>0) # maximul pe cuburi de 0,8 mm
ad=edt_.edt(np.pad(m[::k,::k,::k],1),parallel=4)[1:-1,1:-1,1:-1]*.8;ad=np.pad(ad,[(0,1)]*3,'edge')[:hi.shape[0],:hi.shape[1],:hi.shape[2]];w&=(ad<9)|(hi>.87*maximum_filter(hi,23)) # miezul alb, departe de scoarta, nu intra in masuratoare
def camp(w_,v,s): return gf(v*w_,s)/np.maximum(gf(w_.astype(np.float32),s),1e-4)
s=camp(w,hi,3.);
for it in range(6): # numai cuburile cu scoarta: cele mai luminoase fata de vecini
    g=w&(hi>s*(.97 if it else 1.));s=camp(g,hi,2.6 if it>3 else 3.4);d=gf(g.astype(np.float32),2.6)
far=camp(g,hi,8.);t=np.clip(d/.05,0,1);s=t*s+(1-t)*far
S=zoom(s,k,order=1,grid_mode=True,mode='nearest');S=np.pad(S,[(0,n[i]-S.shape[i]) for i in range(3)],'edge');r=J/np.maximum(S,30);print('scoarta',np.percentile(S[m],[2,10,50,90]).round(),round(time.time()-t0));print('raport',np.percentile(r[m],[2,10,25,50,75,90]).round(2))
np.savez_compressed(W+'out/cbl_lumina.npz',r=np.clip(r*160,0,255).astype(np.uint8),o=o);np.save('/tmp/f/r.npy',np.clip(r*160,0,255).astype(np.uint8));print(round(time.time()-t0))
