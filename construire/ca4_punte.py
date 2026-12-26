# CA4 (hilul girusului dintat) din dreapta era rupt in doua la nivelul corpului hipocampic: cele doua bucati se leaga printr-un cordon de grosimea lor, prin cavitatea girusului dintat -> out/tras_hp.pkl
import sys,pickle;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
import numpy as np,edt as edt_
from rep_n import umple
from scipy.ndimage import gaussian_filter as gf,label
from scipy.spatial import cKDTree as KD
from skimage.measure import marching_cubes
W='/home/user/w/';h=.2;P=W+'out/tras_hp.pkl';R=pickle.load(open(P,'rb'));K='cornu-ammonis-regio-iv-d';r=R[K];v,f=(np.asarray(a) for a in r['inch']);o=v.min(0)-3;n=np.ceil((v.max(0)+3-o)/h).astype(int);M=umple(v.astype(float),f,o,n,h)
gd=[np.asarray(a) for a in R['gyrus-dentatus-d']['inch']];D=umple(gd[0].astype(float),gd[1],o,n,h);E=lambda m:edt_.edt(np.ascontiguousarray(m))*h
l,k=label(M);c=np.bincount(l.ravel());c[0]=0;a,b=np.argsort(-c)[:2];print('bucati',k,(c[[a,b]]*h**3).round(1));A,B=np.argwhere(l==a),np.argwhere(l==b);xyz=lambda i:i[::-1]*h+o
ca,cb=[np.argwhere((l==q)&(E(M)>.55)) for q in(a,b)];d,j=KD(ca).query(cb);i=d.argmin();p0,p1=ca[j[i]],cb[i];print('de la',xyz(p0).round(1),'la',xyz(p1).round(1),'distanta',round(d.min()*h,1),'mm; girus dintat pe drum',[bool(D[tuple(np.round(p0+(p1-p0)*t).astype(int))]) for t in np.linspace(0,1,9)])
t=np.linspace(0,1,60)[:,None];L=p0+(p1-p0)*t;z=np.ones(M.shape,bool);z[tuple(np.round(L).astype(int).T)]=False;F=np.where(M,E(M)-h/2,-(E(~M)-h/2));T=.95-E(z);u=np.maximum(F,T);k_=.35;w=np.clip(1-np.abs(F-T)/2,0,1);u=np.where(w>0,k_*np.logaddexp(np.clip(F,-6,6)/k_,np.clip(T,-6,6)/k_)-k_*np.log(2)*w,F);z0=E(z)<4;s=gf(u,.35/h);u=np.where(z0,s,gf(u,.2/h))
vv,ff,_,_=marching_cubes(u,0.);vv=vv[:,::-1]*h+o;q=vv[ff];c_=np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0])
if np.einsum('ij,ij->i',q[:,0]-vv.mean(0),c_).sum()<0: ff=ff[:,::-1];c_=-c_
nn=np.zeros_like(vv);[np.add.at(nn,ff[:,k],c_) for k in range(3)];nn/=np.maximum(np.linalg.norm(nn,axis=1,keepdims=True),1e-9);print('bucati acum',label(u>0)[1],'mm3',round((M).sum()*h**3),'->',round((u>0).sum()*h**3),len(ff))
import fast_simplification as fs;a_,b_=fs.simplify(vv.astype(np.float32),ff.astype(np.int32),target_count=6500,agg=4);q=a_[b_];c_=np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]);nn=np.zeros_like(a_);[np.add.at(nn,b_[:,k],c_) for k in range(3)];nn/=np.maximum(np.linalg.norm(nn,axis=1,keepdims=True),1e-9)
r.update(v=a_.astype(float),f=b_.astype(np.int64),n=nn.astype(float),d=np.full(len(a_),9.),vol=float((u>0).sum()*h**3),inch=(vv,ff));pickle.dump(R,open(P,'wb'))
