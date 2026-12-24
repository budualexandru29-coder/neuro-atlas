# Camp de sensibilitate prin corectii repetate (prinde si caderile abrupte de semnal de la poli). -> nn400.npy, G4.npy, W4.npy
import numpy as np,time,edt as edt_
from scipy.ndimage import gaussian_filter as gf,zoom
X='/home/user/w/ex/';t0=time.time();say=lambda *a:print(round(time.time()-t0),*a,flush=True)
C=tuple(slice(*c) for c in np.load(X+'crop.npy'));m=np.load(X+'m400.npy')[C].astype(np.float32);T=np.load(X+'v2/T.npy')[::2,::2,::2];L=np.load(X+'aseg400.npy')[C][::2,::2,::2];W0=np.load(X+'W4.npy')
m2=gf(m,.6)[::2,::2,::2];W2=W0[::2,::2,::2];air=46.
deep=np.isin(L,(10,11,12,13,26,28,49,50,51,52,58,60,4,43,5,44,14,31,63,17,18,53,54));tis=m2>air+.42*(np.minimum(W2,110)-air);ins=edt_.edt(tis,parallel=4)*.8
use=np.isin(T,(1,2))&~deep&(ins>1.);lm=np.log(np.maximum(m2-air,3))
def nc(v,w,s): return gf((v*w).astype(np.float32),s)/np.maximum(gf(w.astype(np.float32),s),1e-4)
# pornire: clasele din normalizarea veche unde sunt sigure, iar la margini contrastul fata de media foarte locala dupa scoaterea caderii de semnal
G0=np.load(X+'G4.npy')[::2,::2,::2];B=np.log(G0-air);c=.478
for it in range(11):
    s=np.interp(it,[0,4,10],[3.2,3.2,4.])/.8
    if it<5: # clase fara camp: fata de media locala a tesutului, corectata si ea de doua ori pentru panta
        r=lm.copy();
        for _ in range(3): r-=nc(r,use,(4.5-it*.2)/.8)
        g=use&(r>0)
    else: g=use&(lm-B>-.5*c)
    r=lm-B+np.where(g,0,c);w=use&(np.abs(r)<.6);w=w*np.where(g,ins>1.2,ins>2.2);w=w.astype(np.float32)
    for _ in range(3): B+=nc(lm-B+np.where(g,0,c),w,s)*(gf(w,s)>.01)
    e=lm-B;c=float(np.clip(np.median(e[g&(w>0)])-np.median(e[use&~g&(w>0)]),.38,.6))
    if it%5==0 or it==10: say(it,'contrast',round(c,3),'SC cm3',round(float(g.sum()*.512e-3)))
w=gf(use.astype(np.float32),2)>.02;j=edt_.edt  # in afara tesutului: cea mai apropiata valoare
from scipy.ndimage import distance_transform_edt as dt
ix=dt(~w,return_distances=False,return_indices=True);B=gf(B[tuple(ix)],1.);Bu=zoom(B,[q/p for q,p in zip(m.shape,B.shape)],order=1)
n=(np.log(np.maximum(m-air,2))-Bu+c)/c;np.save(X+'nn400.npy',np.clip(n,-6,6).astype(np.float16));np.save(X+'G4.npy',(np.exp(Bu)+air).astype(np.float32));np.save(X+'W4.npy',(np.exp(Bu-c)+air).astype(np.float32));np.save(X+'t_w.npy',n<.5);say('gata')
