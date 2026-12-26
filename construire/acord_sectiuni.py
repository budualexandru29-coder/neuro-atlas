# Ultimul pas dupa ultim_tal.py: numele din sectiunile fine (0,2 mm) se compara cu volumul de 0,5 mm deja corectat. O bucata al carei nume nu exista in volum la mai putin de 1,5 mm
# este un nume ramas dintr-o harta mai veche: primeste numele din volum. Lichidul ramane fara nume, iar tesutul din interior ramas fara nume il primeste pe cel din volum.
# Substanta alba dintre foliile cerebelului, plexurile si tracturile subtiri sunt mai fine decat volumul, deci raman cum sunt.      python3 acord_sectiuni.py [proba]
import sys,os,re,json,gzip;sys.path.insert(0,'/home/user/w/scripts');import numpy as np
from PIL import Image
from multiprocessing import Pool
from scipy.ndimage import distance_transform_edt as edt,label,gaussian_filter as gf,binary_dilation as dil
D='/home/user/w/site/data/';q_=json.load(open(D+'irm.json'));X,Y,Z=q_['dim'];O=np.array(q_['org'],float);AX={'x':(1,2),'y':(0,2),'z':(0,1)};CUT=[[-72.,72.],[-108.,77.],[-70.,83.]]
ID=['']+[s['id'] for s in json.load(open(D+'atlas.json'))['structuri']];FIN=np.array([bool(re.match(r'corpus-medullare|plexus|stria-|fornix|fimbria|lamina|pontes|ventric|aqued|tractus|nervus|arteri|vena|dura|canalis|septum|habenula|commissura|sulcus-medianus|substantia-grisea',i)) or not i for i in ID])
SCO=np.array([bool(re.match(r'gyr|sulc|lobulus-par|cuneus|precun|polus|planum|area-subc|incis|operc|isthmus|limen',i)) for i in ID]);LOB=np.array([i.startswith(('substantia-alba-lobi','substantia-alba-insulae')) for i in ID]);ADC=np.array(['massa-alba' in i or i.startswith(('substantia-alba','pons','mesenc','medulla-ob','pedunc','corpus-med','basis-ped','nucleus-ruber','substantia-nigra')) for i in ID])
off=sorted(((a,b,c) for a in range(-3,4) for b in range(-3,4) for c in range(-3,4) if a*a+b*b+c*c<=9.5),key=lambda t:sum(q*q for q in t))
def una(t):
    ax,v=t;a,b=AX[ax];i='xyz'.index(ax);n=f'{D}sectiuni/{ax}{v}.bin';B=np.frombuffer(gzip.decompress(open(n,'rb').read()),np.uint8);w,h,k=(int(q) for q in B[:6].view('<u2'));pal=B[6:6+2*k].view('<u2');l=pal[np.bitwise_xor.accumulate(B[6+2*k:].reshape(h,w),0)].astype(np.uint16)[::-1].copy()
    s=int(round((v-O[i])/.5));N=[Z,Y,X][2-i]
    if not 3<=s<N-3: return ax,v,0,0,[]
    L=np.load('/tmp/acord_vol.npy',mmap_mode='r');LM=np.load('/tmp/acord_lama.npy',mmap_mode='r');P=np.pad(np.moveaxis(np.asarray(L[s-3:s+4] if i==2 else L[:,s-3:s+4] if i==1 else L[:,:,s-3:s+4]),2-i,0),((0,0),(3,3),(3,3)));im=np.asarray(Image.open(n[:-3]+'webp').convert('L').resize((w,h),Image.BOX))[::-1].astype(np.float32);ims=gf(im,1.2)
    X0,Y0=CUT[a][0],CUT[b][1]-.2*(h-1);px=np.clip(np.round((X0+.2*np.arange(w)-O[a])/.5).astype(int),-1,P.shape[2]-6)+3;qy=np.clip(np.round((Y0+.2*np.arange(h)-O[b])/.5).astype(int),-1,P.shape[1]-6)+3
    V=P[3][np.ix_(qy,px)];y,x=np.nonzero((l>0)&(l!=V)&~FIN[l]);t_=l[y,x]
    for da,db,dc in off:
        r=P[3+da,qy[y]+db,px[x]+dc]!=t_;y,x,t_=y[r],x[r],t_[r]
        if not len(y): break
    rau=np.zeros(l.shape,bool);rau[y,x]=True;l0=l.copy()
    La=np.pad(np.moveaxis(np.asarray(LM[s] if i==2 else LM[:,s] if i==1 else LM[:,:,s]),0,0),3)[np.ix_(qy,px)];rau|=(La>0)&LOB[l]&~LOB[V]&((V==0)|(ims>=88)|(La==2));rau|=(La==3)&(l!=V)&(V>0)&(l>0)&(SCO[l]|(LOB[l]&(ims>=90))) # locurile schimbate de etichete_fin.py: lamele dintre malurile santurilor, pliurile stranse, numele pieselor 3D
    gol=(l==0)&((ims>=62)|(ims>=36)&ADC[V])&(V>0);y,x=np.nonzero(gol);ok=np.ones(len(y),bool)
    for da,db,dc in off[:27]: ok&=P[3+da,qy[y]+db,px[x]+dc]>0
    gol[:]=False;gol[y[ok],x[ok]]=True;c,_=label(gol);ar=np.bincount(c.ravel());gol&=ar[c]>12
    if rau.any():
        l[rau]=V[rau];z=rau&(V==0)&(ims>=62) # tesut la margine, unde volumul se opreste: numele vecinului din plan
        if z.any(): d,ix=edt((l==0)|rau,return_indices=True);l[z]=np.where(d[z]<=12,l[tuple(ix)][z],0)
    l[gol]=V[gol];m=rau|gol
    if m.any(): # firimituri
        y,x=np.nonzero(m);sl=np.s_[max(0,y.min()-3):y.max()+4,max(0,x.min()-3):x.max()+4];c=l[sl];mic=np.zeros(c.shape,bool)
        for n_ in np.unique(c[m[sl]]):
            if n_==0: continue
            q,_=label(c==n_);ar=np.bincount(q.ravel());mic|=(q>0)&(ar[q]<9)&m[sl]
        if mic.any(): ix=edt(mic,return_distances=False,return_indices=True);l[sl]=np.where(mic,c[tuple(ix)],c)
    if rau.any(): # hotarele luate din volumul de 0,5 mm au trepte: se netezesc in planul sectiunii, doar intre structuri groase
        r_=dil(rau,iterations=3)&(l>0)&~FIN[l];y,x=np.nonzero(r_);sl=np.s_[max(0,y.min()-10):y.max()+11,max(0,x.min()-10):x.max()+11] if len(y) else np.s_[:1,:1];c=l[sl];z=r_[sl];best=np.zeros(c.shape,np.float32);al_=c.copy()
        for n_ in np.unique(c[dil(z,iterations=4)]):
            if FIN[n_]: continue
            q=c==n_;yy_,xx_=np.nonzero(q);k_=np.s_[max(0,yy_.min()-9):yy_.max()+10,max(0,xx_.min()-9):xx_.max()+10];g=gf(q[k_].astype(np.float32),2.);u_=(g>best[k_])&z[k_];al_[k_][u_]=n_;best[k_][u_]=g[u_]
        l[sl]=np.where(z,al_,c)
    if 'proba' not in sys.argv and (l!=l0).any():
        l=l[::-1];u,x=np.unique(l,return_inverse=True);assert len(u)<257;x=x.reshape(l.shape).astype(np.uint8);x[1:]^=x[:-1].copy();open(n,'wb').write(gzip.compress(np.array([w,h,len(u)],'<u2').tobytes()+u.astype('<u2').tobytes()+x.tobytes(),9,mtime=0))
    u,c=np.unique(np.c_[l0[rau],(l if 'proba' in sys.argv else l[::-1])[rau]],axis=0,return_counts=True) if rau.any() else ([],[]);return ax,v,int(rau.sum()),int(gol.sum()),[(int(p[0]),int(p[1]),int(k_)) for p,k_ in zip(u,c)]
if __name__=='__main__':
    import collections
    b=np.frombuffer(gzip.decompress(open(D+'etichete.bin','rb').read()),np.uint8);N=X*Y*Z;np.save('/tmp/acord_vol.npy',(b[:N].astype(np.uint16)|b[N:].astype(np.uint16)<<8).reshape(Z,Y,X));del b;from scipy.ndimage import grey_dilation as gd;np.save('/tmp/acord_lama.npy',gd(np.load('/home/user/w/out/lama.npz')['m'].astype(np.uint8),size=(3,3,3))) # lama.npz: etichete_fin.py
    J=[(k,v) for k in 'xyz' for v in range(-108,84) if os.path.exists(f'{D}sectiuni/{k}{v}.bin')]
    with Pool(3) as p: r=p.map(una,J,chunksize=8)
    print('sectiuni',len(r),'nume straine mm2',round(sum(q[2] for q in r)*.04),'tesut fara nume mm2',round(sum(q[3] for q in r)*.04));c=collections.Counter()
    for q in r:
        for a,b,k in q[4]: c[ID[a],ID[b]]+=k
    [print('  ',round(k*.04,1),a,'->',b or 'fara nume') for (a,b),k in c.most_common(40)]
