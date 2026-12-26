# Sectiunile fine: pentru fiecare milimetru din x, y, z o imagine IRM de 0,1 mm (WebP) si o harta de etichete de 0,2 mm (gzip: latime, inaltime, nr. de structuri, lista lor, apoi un octet pe pixel, XOR cu randul de deasupra)
import sys;sys.path.insert(0,'/home/user/w/scripts')
from hd_im import *
import pickle,os,time,gzip
from PIL import Image
from multiprocessing import Pool
from scipy.ndimage import binary_opening
import cv2;cv2.setNumThreads(1)
Z='/home/user/w/site/data/sectiuni/'
g5=np.load(X+'g5.npy',mmap_mode='r');Lb=np.load(H+'Lb.npy',mmap_mode='r');L5=np.load(X+'L5.npy',mmap_mode='r');K=pickle.load(open(H+'cat.pkl','rb'));NUC=pickle.load(open(H+'nuc.pkl','rb'))
wm=np.load(X+'wm.npy',mmap_mode='r');gm=np.load(X+'gm.npy',mmap_mode='r');hh=np.load(X+'h.npy',mmap_mode='r');cw=np.load(X+'cb_wm.npy',mmap_mode='r');Oc=np.load(X+'A200.npy')[:3,3]+.2*np.load(X+'cb_org.npy')[::-1]
CX=np.array([i for i,g in K['g'].items() if g[:2]=='cx']);CB=np.array([i for i,g in K['g'].items() if g=='cbl']);WM=dict(zip(K['wside'],K['wm']));VE=[i for i,g in K['g'].items() if g=='ve']
G=lambda a,s:cv2.GaussianBlur(a.astype(np.float32),(0,0),s) if s>0 else a
up=lambda a,sh:cv2.resize(a.astype(np.float32),sh[::-1],interpolation=cv2.INTER_LINEAR)
NUMIT=None # volumul tesutului cu nume (imagini_pline.py)
def imagine(ax,v):
    ga,gb=cadru(ax);M=brut(ax,v,ga,gb);N=norm(M,ax,v,ga,gb);t=np.clip((M-50)/16,0,1);t=t*t*(3-2*t);g=t*np.maximum(74+N*92,26)+(1-t)*np.clip((M-44)*1.6,0,26)
    # stralucirea locala urmeaza volumul de 0,5 mm (normalizarea verificata), detaliul vine din 0,1 mm
    s=(len(gb),len(ga));o=plan(g5,O5,.5,ax,v,ga[::2],gb[::2]);q=cv2.resize(np.minimum(g,320),(o.shape[1],o.shape[0]),interpolation=cv2.INTER_AREA);tz=(o>30)&(q>30);w=G(tz,9)+1e-4;r=(G(o*tz,9)+.02*G(o,30)+1e-3)/(G(q*tz,9)+.02*G(o,30)+1e-3);r=np.where(w>.02,np.clip(r,.4,1.8),1);g=26+(g-26)*up(G(r,2),s)
    l=plan(L5,O5,.5,ax,v,ga[::5],gb[::5],0)>0;m=l.copy()
    a,b=AX[ax];Aa,Bb=np.meshgrid(ga[::5],gb[::5]);co={'xyz'.index(ax):np.full(Aa.shape,v),a:Aa,b:Bb};m|=(np.abs(co[0])<15)&(co[1]>-61)&(co[1]<-28)&(co[2]<-50)&(cv2.resize(M,(Aa.shape[1],Aa.shape[0]),interpolation=cv2.INTER_AREA)>62) # bulbul de sub volumul vechi
    d=edt(~m)*.5;p=np.pad(m,30);cl=edt(~p)*.5<=6;cl=edt(cl)*.5>6.5;cl=(cl[30:-30,30:-30]|(d<.6))
    f=np.clip(up(G(d<2.4,1.),s)*2-.5,0,1)
    if NUMIT is not None: k=plan(NUMIT,O5,.5,ax,v,ga[::5],gb[::5],0)>0;f=np.maximum(f,np.clip(up(G(edt(~k)*.5<.6,1.),s)*2-.5,0,1)) # tesutul cu nume nu se innegreste niciodata, chiar daca masca veche are goluri
    c=up(G(cl,1.),s)>.5;g=np.where(g>190,190+62*(1-np.exp(-(g-190)/75)),g);g=np.clip(g,0,252)*f;g=np.where(c,np.maximum(g,20),g);g[g<9]=0;return g.astype(np.uint8),M,N
def taietura(P,F,i,a,b,v,na,nb,oa,ob,p): # interiorul unei suprafete inchise in planul x_i=v, paritate pe randuri
    s=P[:,i]-(v+1.7e-4);q=s[F]>0;c=q.any(1)&~q.all(1)
    if not c.any(): return None
    f=F[c];q=q[c];k=np.where(q.sum(1)==1,q.argmax(1),(~q).argmax(1));I=np.arange(len(f));A=f[I,k];S=[]
    for j in(1,2):
        B=f[I,(k+j)%3];C,B=np.minimum(A,B),np.maximum(A,B);t=(s[C]/(s[C]-s[B]))[:,None];S.append(P[C][:,[a,b]]*(1-t)+P[B][:,[a,b]]*t) # muchia comuna a doua triunghiuri da exact acelasi punct
    p0,p1=[(e-[oa,ob])/p for e in S];lo,hi=np.minimum(p0[:,1],p1[:,1]),np.maximum(p0[:,1],p1[:,1]);r0=np.ceil(lo-1e-4).astype(int);n=np.maximum(np.ceil(hi-1e-4).astype(int)-r0,0);j=np.repeat(np.arange(len(n)),n);r=r0[j]+np.arange(len(j))-np.repeat(np.cumsum(n)-n,n)
    y=p1[j,1]-p0[j,1];x=p0[j,0]+(r-p0[j,1])/np.where(np.abs(y)<1e-9,1e-9,y)*(p1[j,0]-p0[j,0]);x=np.clip(np.ceil(x),0,na).astype(int);ok=(r>=0)&(r<nb);d=np.zeros((nb,na+1),np.int32);np.add.at(d,(r[ok],x[ok]),1);return (np.cumsum(d,1)[:,:na]%2)==1
def harta(ax,v,M,N):
    ga,gb=cadru(ax,.2);s=(len(gb),len(ga));i='xyz'.index(ax);a,b=AX[ax];Ms=G(M,1.)[::2,::2];Ns=G(np.clip(N,-1,2),1.6)[::2,::2]
    # 1. etichetele de 0,5 mm, netezite: castiga clasa cu cea mai mare pondere locala
    ls=[plan(Lb,O5,.5,ax,v+e,ga[::2],gb[::2],0) for e in(-.5,0,.5)];u=np.unique(np.stack(ls));best=np.full(s,-1.,np.float32);L=np.zeros(s,np.uint16)
    for k in u:
        m=sum(w*(l==k) for w,l in zip((.25,.5,.25),ls)).astype(np.float32);f=up(G(m,1.3),s);c=f>best;L[c]=k;best[c]=f[c]
    pl=lambda V,O,p,o=1:plan(V,O,p,ax,v,ga,gb,o)
    # 2. scoarta si SA: pragul dintre ele se citeste din imaginea fina, langa limita din segmentare
    pw,pg=G(pl(wm,O4,.4),1.6),G(pl(gm,O4,.4),1.6);cx=np.isin(L,CX);wl=np.isin(L,K['wm']);tes=Ms>63;t4=pl(T4,O4,.4,0);emi=(t4!=3)&(t4!=4)
    if cx.any():
        ap=(edt(~cx)*.2<1.1)&emi&(cx|wl|(L==0));ev=pw/(pw+pg+.05)+(.5-np.clip(Ns,0,1))*.55
        gros=binary_opening(tes,np.hypot(*np.mgrid[-2:3,-2:3])<=2.3)|(cx&tes) # vasele si pia raman neetichetate
        sc=ap&(ev<=.5)&gros&(pg+pw>.12);al=ap&(ev>.5)&tes;L[ap]=0;L[sc]=CXL(ls,u,s,sc)
        q=np.where(pl(hh,O4,.4,0)==2,WM['r'],WM['l']);L[al]=q[al]
    # 3. cerebelul: foliile din imaginea fina, SA din masca de 0,2 mm
    cb=np.isin(L,CB)|(L==K['wid'])
    if cb.any():
        d=edt(~cb)*.2;ap=(cb|((d<.8)&(L==0)))&(t4==3);w=G(pl(cw,Oc,.2),.9);tc=G(M,.7)[::2,::2]>66
        L[ap]=0;m=ap&tc;w=m&(w>.5);L[m]=CXL(ls,u,s,m,CB);L[w]=K['wid']
    L[np.isin(L,[k for k in u if K['g'].get(int(k))=='bs'])&(Ms<58)]=0
    # 4. nucleii si ventriculii: conturul exact al suprafetelor 3D
    for k,g,la,P,F in NUC:
        if v<P[:,i].min() or v>P[:,i].max(): continue
        m=taietura(P,F,i,a,b,v,s[1],s[0],ga[0],gb[0],.2)
        if m is None: continue
        if g in('hp','am','th'): m&=Ms>58
        L[m]=k
    return L
def CXL(ls,u,s,m,C=None): # cea mai apropiata eticheta de scoarta, cu limite netede
    C=CX if C is None else C;best=np.full(s,-1.,np.float32);L=np.zeros(s,np.uint16)
    for k in u:
        if k not in C: continue
        q=sum(w*(l==k) for w,l in zip((.25,.5,.25),ls)).astype(np.float32);f=up(G(q,1.5)+.02*G(q,5)+1e-4*G(q,14),s);c=f>best;L[c]=k;best[c]=f[c]
    return L[m]
def scrie(t):
    ax,v=t;g,M,N=imagine(ax,v);L=harta(ax,v,M,N)
    if '--proba' in sys.argv: np.savez_compressed(f'/tmp/hd_{ax}{v}.npz',g=g,L=L)
    n=f'{Z}{ax}{v}';q=int(os.environ.get('Q','60'));Image.fromarray(g[::-1]).convert('RGB').save(n+'.webp',quality=q,method=4);l=L[::-1];u,x=np.unique(l,return_inverse=True);x=x.reshape(l.shape).astype(np.uint8);x[1:]^=x[:-1].copy();open(n+'.bin','wb').write(gzip.compress(np.array([l.shape[1],l.shape[0],len(u)],'<u2').tobytes()+u.astype('<u2').tobytes()+x.tobytes(),9,mtime=0));return os.path.getsize(n+'.webp'),os.path.getsize(n+'.bin')
if __name__=='__main__':
    os.makedirs(Z,exist_ok=True);t0=time.time();P=[a for a in sys.argv[1:] if a[0]!='-'];J=[(a[0],int(a[1:])) for a in P if len(a)>1] or [(x,v) for x,(lo,hi) in dict(x=(-71,71),y=(-107,76),z=(-70,82)).items() if not P or x in P for v in range(lo,hi+1)]
    with Pool(4) as p: S=p.map(scrie,J,chunksize=1)
    print(len(S),'sectiuni, MB',np.sum(S,0)/1e6,'maxim kB',np.max(S,0)//1000,round(time.time()-t0),'s')
