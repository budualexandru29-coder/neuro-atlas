# Dupa etichete_fin.py: corectari locale vazute la a sasea verificare, fiecare intr-un loc dat; restul volumului ramane neatins. Citeste out/corectii_fin.npz si out/lama_fin.npz, scrie
# out/corectii.npz, out/lama.npz (folosite de ultim_tal.py si acord_sectiuni.py) si out/retus_alb.npz (ce este substanta alba, pentru masa_retus.py).      python3 retusuri.py [proba volum.npy iesire.npy]
import sys,json,re,gzip,os;AR=sys.argv[1:];sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *
from scipy.ndimage import label,find_objects,distance_transform_edt as edt,gaussian_filter as gf,binary_dilation as dil,binary_fill_holes as fill
from scipy.spatial import cKDTree as KD
from skimage.segmentation import watershed
D=W+'site/data/';os.environ['ATLAS']=D;from citire import ia
S=json.load(open(D+'atlas.json'))['structuri'];ID=['']+[s['id'] for s in S];NR={k:i for i,k in enumerate(ID)};O=np.array([-72,-107.5,-69]);Z,Y,X=305,369,289
if AR[:1]==['proba']: L=np.load(AR[1]);A=L.copy();nou=np.zeros(L.shape,np.uint16);vechi=nou.copy();LAMA=np.zeros(L.shape,np.uint8)
else:
    N=X*Y*Z;b=np.frombuffer(gzip.decompress(open(os.environ.get('FC','/tmp/etichete_fc.bin'),'rb').read()),np.uint8);L=(b[:N].astype(np.uint16)|b[N:].astype(np.uint16)<<8).reshape(Z,Y,X);C=np.load(W+'out/corectii_fin.npz');nou,vechi=C['nou'].copy(),C['vechi'].copy();LAMA=np.load(W+'out/lama_fin.npz')['m'].copy();A=np.where((nou>0)&(vechi==L),np.where(nou==65535,0,nou),L).astype(np.uint16)
G=np.load(W+'ex/g5.npy').astype(np.float32);R=np.load(W+'out/pliuri_rk.npz')['R'].astype(np.float32)/50;xx=(O[0]+.5*np.arange(X))[None,None];yy=(O[1]+.5*np.arange(Y))[None,:,None];zz=(O[2]+.5*np.arange(Z))[:,None,None]
et=lambda r:np.array([i for i,k in enumerate(ID) if re.search(r,k)]);cut=lambda a,b,c,d,e,f:(xx>=a)&(xx<=b)&(yy>=c)&(yy<=d)&(zz>=e)&(zz<=f);SCO=et(r'^(gyr(?!us-dent)|sulc|lobulus-par|cuneus|precun|polus|planum|area-subc|isthmus)');LOB=et('^substantia-alba-(lobi|insulae)');ALBA=np.zeros(L.shape,np.uint16)
def pune(m,n,nume,cls=3):
    n=np.broadcast_to(n,L.shape);m=m&(n!=A)&(n!=65535);A[m]=n[m];nou[m]=np.where(n[m]==0,65535,n[m]);vechi[m]=L[m];LAMA[m]=cls;print(f'{nume:52s}',m.sum()/8,'mm3',[(ID[a],k/8) for a,k in zip(*np.unique(n[m],return_counts=True))][:6])
def aproape(m,C_,dmax=6.): s=np.isin(A,C_)&~m;d,ix=edt(~s,return_indices=True,sampling=.5);return np.where(d<=dmax,A[tuple(ix)],65535)
def lipite(m,B,mic=4): l,n=label(m);c=np.bincount(l.ravel());at=np.bincount(l[dil(B)&m],minlength=n+1);ok=(at>0)&(c>=mic);ok[0]=False;return ok[l] # bucatile lui m care ating B
# 1. linia mediana: partea se hotaraste dupa santul dintre emisfere, vazut ca un sir intunecat; intre cele doua fete, scoarta luminoasa se umple din ambele parti pana la el
k0,k1=np.flatnonzero(xx.ravel()>=-6)[0],np.flatnonzero(xx.ravel()<=6)[-1]+1;sl=np.s_[:,:,k0:k1];xs=xx[:,:,k0:k1];g=gf(G[sl],.45);w=np.zeros(L.shape,np.int8);w[sl]=watershed(-g,np.where((xs<=-5)&(g>30),1,np.where((xs>=5)&(g>30),2,0)))
st=np.setdiff1d(SCO,et('-d$'));dr=np.setdiff1d(SCO,et('-s$'));m=np.isin(A,st)&(w==2)&(cut(-1,4,-6,26,21,47)|cut(-1,4,-20,-13,22,44)|cut(-1,4,26,40,2,24)|cut(0,4,43,57,24,44)|cut(-.5,4,9,22,-12,4));pune(m,aproape(m,dr),'fata mediala dreapta cu nume de stanga')
# 2. polul frontal stang: numele piesei 3D celei mai apropiate, cu hotar neted
z_=cut(-30,-15,62.5,69,10,30);N3=[NR[k+'-s'] for k in('gyrus-frontalis-medius','sulcus-frontalis-medius','gyrus-frontalis-superior')];m=z_&np.isin(A,N3[:2]);PT=[ap(Ti,np.asarray(ia(S[n-1])[0],float)) for n in N3];p=np.argwhere(m);dd=np.stack([KD(q).query(p[:,::-1]*.5+O)[0] for q in PT]);B=A.copy();B[tuple(p.T)]=np.array(N3)[dd.argmin(0)]
c_=tuple(slice(a.min()-8,a.max()+9) for a in np.nonzero(m));V=np.stack([gf((B[c_]==n).astype(np.float32),1.8) for n in N3]);F=B.copy();F[c_]=np.where(m[c_],np.array(N3)[V.argmax(0)],B[c_]);pune(m,F,'polul frontal stang')
# 3. sub coada hipocampului: tesutul cenusiu numit substanta alba
m=np.isin(A,LOB)&(R>.52)&(cut(-27,-13,-46,-36.5,-6,5)|cut(11,21,-44,-37,-2,6));CEN=np.r_[SCO,et('^(cornu-ammonis|subiculum|presubiculum|gyrus-dentatus|hippocampus)')];m=lipite(m,np.isin(A,CEN),16);pune(m,aproape(m,CEN,4.),'sub coada hipocampului')
# 4. fundul pliului temporal drept: bucatile desprinse iau numele girului pe care stau
GT=NR['gyrus-temporalis-medius-d'];z_=cut(51,63,-64,-52,-9,1)
for n in (NR['gyrus-temporalis-inferior-d'],NR['sulcus-occipitalis-anterior-d'],NR['sulcus-temporalis-inferior-d']): l,k=label(A==n);c=np.bincount(l.ravel());c[0]=10**9;mic=(c[l]<130)&z_;pune(mic,GT,'pliul temporal drept, '+ID[n])
# 5-7. substanta alba taiata prea mult: hotarul trece pe la jumatatea dintre luminozitatea ei si a scoartei alaturate
gm=gf(G,.6)
def alba(z_,n,nume,prag=.5,din=SCO):
    B=np.isin(A,LOB);m=np.isin(A,din)&z_&(R<prag)&(gm>50)
    for _ in range(3): m&=gf((B|m).astype(np.float32),1.)>.4 # fara fire subtiri
    m=lipite(m,B);ALBA[m]=n;pune(m,n,nume,2)
TS,TD=NR['substantia-alba-lobi-temporalis-massa-alba-s'],NR['substantia-alba-lobi-temporalis-massa-alba-d']
alba(cut(-58,-41,-31,-12,1,14)&(edt(A>0,sampling=.5)>1.),TS,'girul temporal transvers stang',.45,et('^(gyri-temporales-transversi|sulcus-temporalis-transversus)-s'));alba(cut(-47.5,-36,-27,-9.5,-27,-12),TS,'sub cornul temporal stang');alba(cut(19.8,24,-6,6,-36,-22),TD,'cortexul entorinal drept')
# 8. cisterna pericaloasa: lichidul si vasele dintre corpul calos si girul cingulat nu poarta numele lor; ce este luminos ca scoarta ia numele scoartei
c0=np.s_[130:235,90:320,125:164];B=A[c0].copy();g_=G[c0];x0=np.abs(xx[:,:,125:164])<=7;t=np.isin(B,et('^corpus-callosum'));g=gf(g_,.5);b_=t&(g>40)&(g<135)
q=edt(np.pad(b_,2,mode='edge'),sampling=.5)[2:-2,2:-2,2:-2]>1.;l,n=label(q);c=np.bincount(l.ravel());c[0]=0;q=l==c.argmax();b_&=edt(~q,sampling=.5)<=1.3;b_=fill(np.pad(b_,1))[1:-1,1:-1,1:-1]&t # corpul calos propriu-zis
SC=et(r'^(gyr(?!us-dent)|sulc|area-subc|isthmus|precun)');ds,ix=edt(~np.isin(B,SC),return_indices=True,sampling=.5);dv=edt(~np.isin(B,et('^(ventric|fornix|sept|corpus-forn|crus-forn|commissura-hipp|columna|plexus)')),sampling=.5)
mari=lambda m,k=6:np.isin(l:=label(m,np.ones((3,3,3)))[0],np.flatnonzero(np.bincount(l.ravel())>=k)[1:])
d0=np.minimum(ds,edt(B!=0,sampling=.5));m=mari(t&~b_&x0&(d0<dv)&(d0<=2.));lc=(g<48)&np.isin(B,np.r_[SC,et('^(corpus-callosum|substantia-alba-lobi|cingulum)')])&x0&(dv>1.)&~q&(edt(np.pad(t,2,mode='edge'),sampling=.5)[2:-2,2:-2,2:-2]<=1.5)
l,n=label(lc|(B==0));m|=mari(lc&np.isin(l,np.unique(l[B==0]))&~m);n_=np.zeros(L.shape,np.uint16);n_[c0]=np.where((gf(g_,.6)>135)&(ds<=2.5),B[tuple(ix)],0);z_=np.zeros(L.shape,bool);z_[c0]=m
pune(z_&(n_==0),0,'cisterna pericaloasa: lichid si vase');pune(z_&(n_>0),n_,'cisterna pericaloasa: scoarta')
F_=W+'out/retus_alb.npz' # ce s-a gasit o data ramane si la rulari noi
if os.path.exists(F_): q=np.load(F_)['n'];ALBA=np.where(ALBA>0,ALBA,q)
np.savez_compressed(F_,n=ALBA)
if AR[:1]==['proba']: np.save(AR[2],A)
else: np.savez_compressed(W+'out/corectii.npz',nou=nou,vechi=vechi);np.savez_compressed(W+'out/lama.npz',m=LAMA)
