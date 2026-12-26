# Ventriculul IV si apeductul, din lichidul vazut pe scanarea de 0,2 mm: un singur spatiu continuu, cu recesurile laterale pana la orificiile Luschka, taiat la intrarea in apeduct -> out/rep_zzz_v4.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts')
import os;os.environ['ATLAS']='/home/user/w/ex/atlas3/'
from common import *
from citire import S,ia
from rep_n import umple,taubin,simp,marching_cubes
from scipy.ndimage import gaussian_filter as gf,label,map_coordinates
import scipy.sparse as sp
import edt as edt_
U=np.load(W+'ex/u200.npy',mmap_mode='r');OX=np.array([-98.05,-134.05,-72.05]);h=.2;un=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9);E=lambda m:edt_.edt(np.ascontiguousarray(m),parallel=4)*h
lo=np.floor((np.array([-16,-58,-58])-OX)/h).astype(int);hi=np.ceil((np.array([16,-20,2])-OX)/h).astype(int);o=OX+lo*h;I=np.asarray(U[lo[2]:hi[2],lo[1]:hi[1],lo[0]:hi[0]],np.float32);n=hi-lo
inch=lambda m,r:E(E(~m)<=r)>r
def forma(i): s=next(s for s in S if s['id']==i);P,f=ia(s)[:2];return umple(ap(Ti,np.asarray(P,float)),f,o,n,h)
V=forma('ventriculus-quartus');A=forma('aqueductus-mesencephali');k,j,i=np.indices(I.shape,sparse=True);x=o[0]+i*h;y=o[1]+j*h;z=o[2]+k*h
g=gf(I,1.2);L=g<72 # lichid
cist=((z>-13.2)&(y<-37.2))|((z>-24)&(abs(x)>3.2)&(y<-38.8)) # cisterna de deasupra
M=inch(L&(E(~V)<.9)&~cist,.45);M&=E(~(E(M)>.28))<=.36
# recesurile laterale: spatiul dintre bulb si cerebel, pana la 11,5 mm de linia mediana, cu plexul coroid cuprins in el
rec=(abs(x)<11.6)&(z>-44.6)&(z<-37.)&(y<-42.4)&(y>-47.6)&~((abs(x)<5)&(y<-45.8));d0=(gf(I,.5)<84)&rec;r=inch(d0|M,.7)&rec&(E(~d0)<.5)
r&=E(~(E(r|M)>.28))<=.45;l,c=label(E(~(r|M))<.25);r&=l==l[M][0];M|=r;print('recesuri',r.sum()*h**3)
# apeductul: lumen de 0,6-1 mm, prag mai larg, numai in jurul formei vechi
g1=gf(I,.8);t=z>-14.5;ax_=(E(~A)<1.4)&~cist&(g1<np.minimum(105,.62*np.percentile(I[(E(~A)<2.5)&(E(~A)>1.8)],60)));l,c=label(ax_|(M&t));q=np.bincount(l[A&ax_]);q[0]=0;ax_=l==q.argmax();M|=inch(ax_,.4)&(E(~A)<1.4);print('apeduct',ax_.sum()*h**3)
print('etape',M.sum()*h**3);l,c=label(M);q=np.bincount(l.ravel());q[0]=0;M=l==q.argmax();print('una',M.sum()*h**3);l,c=label(~M);q=np.bincount(l.ravel());M|=(q<4000)[l]&(l>0)
print('mm3',M.sum()*h**3,'V vechi',V.sum()*h**3,'A vechi',A.sum()*h**3);np.savez_compressed(W+'ex/v4.npz',M=M,o=o)
R={}
def plasa(m,sg,tri,tau=6):
    m=np.pad(m,3);g=gf(m.astype(np.float32),sg);v,t,_,_=marching_cubes(g,.42);c=sp.csgraph.connected_components(sp.coo_matrix((np.ones(len(t)*2),(np.r_[t[:,0],t[:,1]],np.r_[t[:,1],t[:,2]])),(len(v),)*2),directed=False)[1];q=np.bincount(c);t=t[q[c[t[:,0]]]>.05*q.max()]
    v=taubin(v,t,tau);q,t=simp(v,t,tri);t=np.asarray(t,np.int64);gg=gf(g,1.);nn=un(-np.stack([map_coordinates(d,q.T,order=1) for d in np.gradient(gg)],1))[:,::-1];p=(q[:,::-1]-3)*h+o
    if (np.cross(p[t[:,1]]-p[t[:,0]],p[t[:,2]]-p[t[:,0]])*nn[t[:,0]]).sum()<0: t=t[:,::-1]
    v=ap(T,p);nb=un(ap(T,p+nn*.1)-v)
    if np.linalg.det(T[:3,:3])<0: t=t[:,::-1]
    u,i=np.unique(t,return_inverse=True);return dict(v=v[u].astype(np.float32),f=i.reshape(-1,3),n=nb[u].astype(np.float32),src='E',fid='S',vol=float(m.sum()*h**3))
# hotarul ventricul/apeduct: plan perpendicular pe apeduct, la marginea inferioara a coliculilor inferiori
cut=(z+14.2)*.86-(y+34.5)*.5
b=M&np.broadcast_to(cut<.1,M.shape);R[('Ventriculus quartus','m')]=plasa(b,1.2,16000);b=M&np.broadcast_to(cut>-.1,M.shape);R[('Aqueductus mesencephali','m')]=plasa(b,.9,3500)
print({k:(len(r['v']),r['vol'],ap(Ti,r['v']).min(0).round(1),ap(Ti,r['v']).max(0).round(1)) for k,r in R.items()})
pickle.dump(R,open(W+'out/rep_zzz_v4.pkl','wb'))
