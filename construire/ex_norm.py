# Normalizare locala SA/SC: medii locale pe clase, cu contaminarea marginilor scoasa. -> nn400.npy (0 = SA, 1 = SC), W4.npy, G4.npy
import numpy as np,time
from scipy.ndimage import gaussian_filter as gf,zoom,distance_transform_edt as edt,binary_erosion as ero,binary_opening as opn,generate_binary_structure as gbs
X='/home/user/w/ex/';t0=time.time();say=lambda *a:print(round(time.time()-t0),*a,flush=True)
C=tuple(slice(*c) for c in np.load(X+'crop.npy'));m=np.load(X+'m400.npy')[C].astype(np.float32);T=np.load(X+'T.npy');L=np.load(X+'aseg400.npy')[C]
m2=gf(m,.8)[::2,::2,::2];T2=T[::2,::2,::2];L2=L[::2,::2,::2];del L
air=46.;ct=np.isin(T2,(1,2));deep=np.isin(L2,(10,11,12,13,26,28,49,50,51,52,58,60,4,43,5,44,14,31,63,17,18,53,54))
tis=(m2>70);ins=edt(tis)*.8
# estimare initiala: clar de media locala in interiorul tesutului
use=ct&~deep&(ins>1.0);lm=np.log(np.maximum(m2-air,4))
def nc(v,w,s): a=gf((v*w).astype(np.float32),s);b=gf(w.astype(np.float32),s);return a/np.maximum(b,1e-4),b
mu,_=nc(lm,use,5/.8);g=use&(lm>mu);w=use&(lm<=mu)
prior=nc(lm,use,14/.8)[0]
for it in range(14):
    s=max(9-it*.5,4.5)/.8
    # miezul claselor: mai departe de granita dintre ele si de margine
    gc=g&(ins>1.4);wc=w&(ins>2.4)
    Mg,bg=nc(lm,gc,s);Mw,bw=nc(lm,wc,s)
    # contrast local regularizat spre cel mediu
    d=Mg-Mw;ok=(bg>.02)&(bw>.02)&use;dm=np.median(d[ok]);wt=np.minimum(bg,bw)/(np.minimum(bg,bw)+.03);mid=(Mg*bg+Mw*bw)/np.maximum(bg+bw,1e-4)
    d2=wt*np.clip(d,.6*dm,1.5*dm)+(1-wt)*dm
    # ancora: unde lipseste o clasa, se deduce din cealalta
    G_=(Mg*bg+(Mw+d2)*bw)/np.maximum(bg+bw,1e-4);W_=G_-d2;th=G_-.5*d2
    g2=use&(lm>th);ch=(g2!=g).sum();g=g2;w=use&~g2
    if it%3==0 or it==13: say(it,'contrast',round(float(dm),3),'schimbate',int(ch),'SC',round(float(g.sum()*.512e-3)),'SA',round(float(w.sum()*.512e-3)))
# camp neted, dus peste tot
Gs,_=nc(G_,(bg+bw)*use,2.5);ds,_=nc(d2,(bg+bw)*use,3.5)
j=edt((gf(((bg+bw)*use).astype(np.float32),2.5)<1e-3),return_distances=False,return_indices=True);Gs=Gs[tuple(j)];ds=ds[tuple(j)]
up=lambda a:zoom(a,[q/p for q,p in zip(m.shape,a.shape)],order=1,grid_mode=False)
Gu=up(Gs);du=up(ds);n=(np.log(np.maximum(m-air,2))-(Gu-du))/du;np.save(X+'nn400.npy',np.clip(n,-6,6).astype(np.float16));np.save(X+'G4.npy',(np.exp(Gu)+air).astype(np.float32));np.save(X+'W4.npy',(np.exp(Gu-du)+air).astype(np.float32));say('gata')
