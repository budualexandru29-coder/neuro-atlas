# Nucleii profunzi redecupati din scanarea ex vivo, pasul 1: fiecare voxel de 0,4 mm trece la structura cu care seamana ca intensitate (medii locale) si de care este aproape; forma veche e doar punct de plecare -> ex/ad1_{s,d}.npz
import sys;sys.path.insert(0,'/home/user/w/scripts');AR=sys.argv[1:];sys.argv=['x','nimic']
from common import *
from citire import S,ia
from rep_n import umple
from scipy.ndimage import gaussian_filter as gf,zoom,label
import edt as edt_,time,warnings;warnings.filterwarnings('ignore')
X=W+'ex/';H=.4;OX=np.array([-98.05,-134.05,-72.05]);T0_=time.time()
say=lambda *a:print(round(time.time()-T0_),*a,flush=True)
E=lambda m,h=H:edt_.edt(m,parallel=2,black_border=False)*h
LO=np.array([-46.,-50,-36]);HI=np.array([2.,34,36])
def cadru(sd): lo,hi=(LO,HI) if sd=='s' else (np.array([-HI[0],LO[1],LO[2]]),np.array([-LO[0],HI[1],HI[2]]));i0=np.round((lo-OX)/.2).astype(int);n=(np.round((hi-lo)/.2).astype(int)//8)*8;return i0,n,OX+i0*.2
def scan(sd): i0,n,o=cadru(sd);u=np.load(X+'u200.npy',mmap_mode='r');return np.asarray(u[i0[2]:i0[2]+n[2],i0[1]:i0[1]+n[1],i0[0]:i0[0]+n[0]]),o
def corp(ids,o,n,h): 
    U=np.zeros(n[::-1],bool)
    for s in S:
        if s['id'] in ids: P,F=ia(s)[:2];U|=umple(ap(Ti,P),F,o,n,h)
    return U
NM=['csf','alba','scoarta','caudat','putamen','palid_l','palid_m','talamus','hipocamp','amigdala','subtalamic','neagra','rosu','hipotalamus']
VE=dict(caudat=['nucleus-caudatus-%s'],putamen=['putamen-%s','nucleus-accumbens-%s'],palid_l=['globus-pallidus-lateralis-%s'],palid_m=['globus-pallidus-medialis-%s'],talamus=['thalamus-%s'],hipocamp=['hippocampus-%s'],amigdala=['corpus-amygdaloideum-%s'],subtalamic=['nucleus-subthalamicus-%s'],neagra=['substantia-nigra-%s'],rosu=['nucleus-ruber-%s'],hipotalamus=['hypothalamus-%s'])
TOL=dict(caudat=(1.2,1.6),putamen=(1.2,1.6),palid_l=(1.,1.5),palid_m=(1.,1.3),talamus=(1.8,2.),hipocamp=(1.,1.4),amigdala=(.6,1.1),subtalamic=(.4,.8),neagra=(.5,1.),rosu=(.6,.8),hipotalamus=(.5,.8),scoarta=(.8,1.))
if __name__=='__main__':
    sd=AR[0];u,o=scan(sd);u=u.astype(np.float32);I=u.reshape(u.shape[0]//2,2,u.shape[1]//2,2,u.shape[2]//2,2).mean((1,3,5));I=gf(I,.7);oo=o+.1;n=np.array(I.shape)[::-1];say(I.shape)
    ids={s['id'] for s in S};K={}
    for k,l in VE.items():
        q=[a%sd for a in l];mi=[a for a in q if a not in ids]
        if mi: say('LIPSA',mi,[a for a in ids if a.startswith(mi[0][:12])]);
        K[k]=corp(set(q),oo,n,H)
    # scoarta si substanta alba din segmentarea veche, la 0,4 mm
    C=np.load(X+'crop.npy');A4=np.load(X+'A400.npy');P4=A4[:3,3]+.4*C[:,0][::-1];g=np.load(X+'gm.npy',mmap_mode='r');ix=[np.clip(np.round((oo[a]+H*np.arange(n[a])-P4[a])/.4).astype(int),0,g.shape[2-a]-1) for a in range(3)];sc=np.asarray(g[np.ix_(ix[2],ix[1],ix[0])]);adanc=np.logical_or.reduce(list(K.values()));sc&=~adanc
    csf=I<np.clip(.42*gf(I,12),30,60);say('scoarta',sc.sum(),'csf',csf.sum())
    f4=lambda a:a.reshape(a.shape[0]//4,4,a.shape[1]//4,4,a.shape[2]//4,4).mean((1,3,5));f4b=lambda a:gf(a,2)+.02*gf(a,6)+2e-4*gf(a,16);mare=lambda a:zoom(np.pad(a,1,mode='edge'),4,order=1,grid_mode=True,mode='nearest')[4:-4,4:-4,4:-4]
    def medii(m): m=m.astype(np.float32);w=f4b(f4(m))+1e-9;a=f4b(f4(m*I))/w;b=f4b(f4(m*I*I))/w;return mare(a),mare(np.sqrt(np.clip(b-a*a,16,400))) # medii si abateri locale
    L=np.ones(I.shape,np.int8);L[sc]=2
    for k in VE: L[K[k]]=NM.index(k)
    L[csf]=0;D=np.stack([np.zeros_like(I)]*2+[ (lambda m:E(~m)-E(m))(sc if a=='scoarta' else K[a]).astype(np.float32) for a in NM[2:]])
    MU,SI={},{}
    for it in range(8):
        En=np.full((len(NM),)+I.shape,1e6,np.float32);t2=time.time()
        for k,a in enumerate(NM):
            if a=='csf': continue
            m=(L==k);
            if it<3 and k>2: m&=E(m)>.7 # la inceput numai miezul
            mu,s_=medii(m) if it<4 or it%2 else (MU[k],SI[k]);MU[k],SI[k]=mu,s_
            e=.5*((I-mu)/s_)**2+np.log(s_)
            if k>1: t,ta=TOL[a];e+=.5*(np.maximum(D[k]-t,0)/ta)**2-.25*np.clip(-D[k]-1.,0,3)
            En[k]=e-1.8*gf(m if it>2 else (L==k).astype(np.float32),1.1,truncate=2.)
        En[0]=np.where(csf,-5,1e6);En[1:][:,csf]+=8;Ln=En.argmin(0).astype(np.int8)
        for k in range(3,len(NM)): # cate o singura bucata mare
            l,q=label(Ln==k)
            if q>1: c=np.bincount(l.ravel());c[0]=0;Ln[(l>0)&(c[l]<.04*c.max())]=1
        if it>2: np.savez_compressed(X+f'ad1_{sd}.npz',L=Ln,o=oo)
        ch=(Ln!=L).mean();L=Ln;say(it,'schimbat',round(ch*100,3),{a:int((L==k).sum()*H**3) for k,a in enumerate(NM) if k>2})
    np.savez_compressed(X+f'ad1_{sd}.npz',L=L,o=oo)
