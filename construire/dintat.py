# Nucleul dintat ca lama cutata, segmentat direct pe scanarea la 0,2 mm: banda mai deschisa decat substanta alba din jur, in vecinatatea formei vechi -> out/dintat.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts')
import os;os.environ['ATLAS']='/home/user/w/ex/atlas3/'
from common import *
from citire import S,ia
from rep_n import umple,taubin,simp,marching_cubes
from scipy.ndimage import gaussian_filter as gf,label,map_coordinates,zoom
import edt as edt_
W='/home/user/w/';U=np.load(W+'ex/u200.npy',mmap_mode='r');OX=np.array([-98.05,-134.05,-72.05]);h=.2;un=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9);E=lambda m:edt_.edt(np.ascontiguousarray(m),parallel=4)*h
R={};Rz={}
for sd in 'sd':
    s=next(s for s in S if s['id']=='nucleus-dentatus-'+sd);P,f=ia(s)[:2];p=ap(Ti,np.asarray(P,float));lo=np.floor((p.min(0)-3.2-OX)/h).astype(int);hi=np.ceil((p.max(0)+3.2-OX)/h).astype(int);o=OX+lo*h;I=np.asarray(U[lo[2]:hi[2],lo[1]:hi[1],lo[0]:hi[0]],np.float32)
    V=umple(p,f,o,(hi-lo),h);hull=E(~(E(~V)<=2.2))>2.0;zona=E(~V)<1.7
    # scoarta cerebelului: voxeli foarte deschisi, legati intre ei
    al=np.median(I[V]);c=gf(I,1.)>np.percentile(I[~(E(~V)<2)],72);l,k=label(c&~(E(~V)<.4));n=np.bincount(l.ravel());n[0]=0;c=np.isin(l,np.flatnonzero(n>3000));csf=I<45
    ok=~(E(~c)<.9)&~(E(~csf)<.7);w=ok.astype(np.float32);bg=gf(I*w,1.7/h)/np.maximum(gf(w,1.7/h),1e-3);sg=gf(I,.9)-bg;z=zona&ok;v=sg[z];t=np.percentile(v,60);amp=np.percentile(v,95);t=.22*amp;m=z&(sg>t)
    # nucleii vecini (emboliform, globos, fastigial) raman ai lor
    dv=E(~V)
    if sd=='d': m[:,int(round((-47.2-o[1])/h)):]=False # peretele luminos al recesului lateral, lipit de capatul anterior
    for q in S:
        if q['id'] in('nuclei-interpositi-'+sd,'nucleus-fastigii-'+sd):
            P2,f2=ia(q)[:2];p2=ap(Ti,np.asarray(P2,float));V2=umple(p2,f2,o,(hi-lo),h);d2=E(~V2);m&=~((d2<.5)|((d2<1.6)&(dv>.35)));print(q['id'],V2.sum()*h**3)
    m&=~((sg>1.35*amp)&(dv>.25))                                   # vase
    # resturile subtiri din afara formei vechi: raman numai cele legate printr-un miez de cel putin 0,5 mm
    miez=E(m)>.29;l,k=label(miez|(m&V),np.ones((3,3,3)));n=np.bincount(l.ravel());n[0]=0;b=np.isin(l,np.flatnonzero(n>.03*n.max()));m=m&(E(~b)<.45)
    l,k=label(m);n=np.bincount(l.ravel());n[0]=0;b=np.flatnonzero(n>.03*n.max());print('bucati',n[b]*h**3);m=np.isin(l,b)
    l,k=label(~m);n=np.bincount(l.ravel());m|=np.isin(l,np.flatnonzero(n<400))&~(l==0)
    print(sd,'prag',round(float(t),1),'amplitudine',round(float(amp),1),'volum',(m.sum()*h**3).round(0),'vechi',(V.sum()*h**3).round(0))
    R[sd]=dict(m=m,o=o)
    # suprafata: granita la jumatatea amplitudinii, neteda sub 0,2 mm, doua fete pe fiecare lama
    m2=np.pad(m,3);g=gf(m2.astype(np.float32),.85);th=.5*float(np.percentile(g[m2],50))+.02;n_=int(m2.sum());th=float(np.partition(g.ravel(),-n_)[-n_]);th=min(max(th,.33),.5)
    vv,tt,_,_=marching_cubes(g,th);vv=taubin(vv,tt,4);import scipy.sparse as sp_
    c=sp_.csgraph.connected_components(sp_.coo_matrix((np.ones(len(tt)*2),(np.r_[tt[:,0],tt[:,1]],np.r_[tt[:,1],tt[:,2]])),(len(vv),)*2),directed=False)[1];q=np.bincount(c);tt=tt[q[c[tt[:,0]]]>.02*q.max()]
    q,tt=simp(vv,tt,30000);tt=np.asarray(tt,np.int64);gg=gf(g,.7);nn=un(-np.stack([map_coordinates(d,q.T,order=1) for d in np.gradient(gg)],1))[:,::-1]
    pm=(q[:,::-1]-3)*h+o;fn=np.cross(pm[tt[:,1]]-pm[tt[:,0]],pm[tt[:,2]]-pm[tt[:,0]])
    if (fn*nn[tt[:,0]]).sum()<0: tt=tt[:,::-1]
    v=ap(T,pm);e=.1;nb=un(ap(T,pm+nn*e)-v)
    if np.linalg.det(T[:3,:3])<0: tt=tt[:,::-1]
    # umbra din fundul cutelor: cat din vecinatatea de 1,2 mm este plina
    oc=map_coordinates(gf(m2.astype(np.float32),1.1/h/2),(q+nn[:,::-1]*2.5).T,order=1);ao=1-np.clip(oc*1.15,0,.55);Rz[('Nucleus dentatus',{'s':'l','d':'r'}[sd])]=dict(v=v.astype(np.float32),f=tt,n=nb.astype(np.float32),ao=ao.astype(np.float32),src='E',fid='S',vol=float(m.sum()*h**3))
pickle.dump(R,open(W+'out/dintat0.pkl','wb'));pickle.dump(Rz,open(W+'out/dintat.pkl','wb'));print({k:(len(r['v']),len(r['f'])) for k,r in Rz.items()})
