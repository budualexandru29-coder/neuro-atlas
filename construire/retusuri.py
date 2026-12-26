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
m=np.isin(A,LOB)&(R>.52)&(cut(-27,-13,-46,-36.5,-6,5)|cut(11,21,-44,-37,-2,6)|cut(20,28,-44,-37,-5,3));CEN=np.r_[SCO,et('^(cornu-ammonis|subiculum|presubiculum|gyrus-dentatus|cauda-hippocampi)')];m=lipite(m,np.isin(A,CEN),16);pune(m,aproape(m,CEN,4.),'sub coada hipocampului')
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
HE=cut(-58,-41,-31,-12,1,14)&(gm>=105) # pana luminoasa dintre cele doua brate este scoarta
alba(cut(-58,-41,-31,-12,1,14)&~HE&(edt(A>0,sampling=.5)>1.),TS,'girul temporal transvers stang',.45,et('^(gyri-temporales-transversi|sulcus-temporalis-transversus)-s'));alba(cut(-47.5,-36,-27,-9.5,-27,-12),TS,'sub cornul temporal stang');alba(cut(19.8,24,-6,6,-36,-22),TD,'cortexul entorinal drept')
# 8. cisterna pericaloasa: lichidul si vasele dintre corpul calos si girul cingulat nu poarta numele lor; ce este luminos ca scoarta ia numele scoartei
c0=np.s_[130:235,90:320,125:164];B=A[c0].copy();g_=G[c0];x0=np.abs(xx[:,:,125:164])<=7;t=np.isin(B,et('^corpus-callosum'));g=gf(g_,.5);b_=t&(g>40)&(g<135)
q=edt(np.pad(b_,2,mode='edge'),sampling=.5)[2:-2,2:-2,2:-2]>1.;l,n=label(q);c=np.bincount(l.ravel());c[0]=0;q=l==c.argmax();q2=edt(np.pad(b_,2,mode='edge'),sampling=.5)[2:-2,2:-2,2:-2]>1.9;b_&=np.where((yy[:,90:320]>-34)&(yy[:,90:320]<7)&(np.abs(xx[:,:,125:164])<=3),edt(~(q2&q),sampling=.5)<=2.1,edt(~q,sampling=.5)<=1.3);b_=fill(np.pad(b_,1))[1:-1,1:-1,1:-1]&t # corpul calos propriu-zis
SC=et(r'^(gyr(?!us-dent)|sulc|area-subc|isthmus|precun)');ds,ix=edt(~np.isin(B,SC),return_indices=True,sampling=.5);dv=edt(~np.isin(B,et('^(ventric|fornix|sept|corpus-forn|crus-forn|commissura-hipp|columna|plexus)')),sampling=.5)
mari=lambda m,k=6:np.isin(l:=label(m,np.ones((3,3,3)))[0],np.flatnonzero(np.bincount(l.ravel())>=k)[1:])
d0=np.minimum(ds,edt(B!=0,sampling=.5));m=mari(t&~b_&x0&(d0<dv)&(d0<=2.));lc=(g<48)&np.isin(B,np.r_[SC,et('^(corpus-callosum|substantia-alba-lobi|cingulum)')])&x0&(dv>1.)&~q&(edt(np.pad(t,2,mode='edge'),sampling=.5)[2:-2,2:-2,2:-2]<=1.5)
l,n=label(lc|(B==0));m|=mari(lc&np.isin(l,np.unique(l[B==0]))&~m);sp=cut(-9.5,9.5,-46,-26,-4,14)[c0]&(g>36)|cut(4,8,-30,-25,16,21)[c0];m&=~sp;l,n=label(m);at=np.zeros(n+1,bool);at[np.unique(l[dil((B==0)|np.isin(B,SC))])]=True;at[0]=False;m=at[l] # miezul intunecat al spleniului nu este lichid
n_=np.zeros(L.shape,np.uint16);n_[c0]=np.where((gf(g_,.6)>135)&(ds<=2.5),B[tuple(ix)],0);z_=np.zeros(L.shape,bool);z_[c0]=m
pune(z_&(n_==0),0,'cisterna pericaloasa: lichid si vase');pune(z_&(n_>0),n_,'cisterna pericaloasa: scoarta')
# 9. partea de jos a spleniului: tesutul intunecat continuu cu corpul calos nu este scoarta santului si nici substanta alba a lobilor
c0=np.s_[134:172,116:164,116:173];B=A[c0].copy();g=gf(G[c0],.5);CA=et('^corpus-callosum');ca=np.isin(B,CA);zo=cut(-13,13,-47,-27.5,0,12)[c0];LB=np.isin(B,LOB)
t=(g>36)&(g<92)&(ca|zo&(np.isin(B,et('^(sulcus-corporis-callosi|isthmus|gyrus-cinguli)'))|LB));q=edt(t,sampling=.5)>.75;l,n=label(q|ca);j=np.bincount(l[ca]).argmax();q=(l==j)&q;t&=edt(~(q|ca),sampling=.5)<=.8
lo=LB&~((gf((ca|t&~LB).astype(np.float32),3.)>gf((LB).astype(np.float32),3.))&cut(-10,10,-47,-27.5,0,12)[c0]);m=t&zo&~ca&~lo;m|=~ca&~lo&zo&(g>36)&(g<92)&(gf((ca|m).astype(np.float32),1.)>.6)
m|=~ca&~lo&cut(-10,10,-41,-36,4,13)[c0]&(B>0)&zo&(np.isin(B,et('^sulcus-corporis-callosi')))&(g<118)&(gf((ca|m).astype(np.float32),1.)>.45)
zu=cut(2,10.5,-36,-30.5,5.5,13)[c0]&(B==0)&(g>66)&(edt(~ca,sampling=.5)<=3.2);l,n=label(zu|ca);m|=zu&(l==np.bincount(l[ca]).argmax());m|=(B==0)&~m&(gf((ca|m).astype(np.float32),1.)>.55)&(g>50)&cut(2,10.5,-36,-30.5,5.5,13)[c0] # marginea stearsa a spleniului, in dreapta
ix=edt(~ca,return_indices=True,return_distances=False);z_=np.zeros(L.shape,bool);z_[c0]=m;n_=np.zeros(L.shape,np.uint16);n_[c0]=B[tuple(ix)];SM={s_:NR['corpus-callosum-massa-alba-'+s_] for s_ in 'sd'};ALBA[z_]=np.where(np.broadcast_to(xx,L.shape)[z_]<0,SM['s'],SM['d']);pune(z_,n_,'partea de jos a spleniului',2)
# 10. intre santul corpului calos si ventricul (sau cisterna) este numai corp calos: substanta alba a lobilor nu intra acolo
c0=np.s_[134:212,116:185,86:204];B=A[c0].copy();ca=np.isin(B,CA);LB=np.isin(B,LOB);wa=ca|LB;nz=len(B)
sc_=np.isin(B,et('^(sulcus-corporis-callosi|gyrus-cinguli)'))|(B==0);jo_=np.isin(B,et('^(ventric|fornix|crus-f|corpus-forn|commissura-h|plexus|sulcus-corporis-callosi|cauda|gyrus-dent|subic|cornu|hippoc)'))|(B==0)
def drum(tinta,ord_): # se ajunge la tinta pe verticala, numai prin substanta alba
    r=np.zeros(B.shape,bool);s=np.zeros(B.shape[1:],bool)
    for i in ord_: s=np.where(tinta[i],True,s&wa[i]);r[i]=s
    return r
u_=drum(sc_,range(nz-1,-1,-1))&drum(jo_,range(nz))&wa&cut(-14,14,-47,-15,-2,32)[c0]
st_=np.zeros(B.shape[1:],bool);ss_=np.zeros(B.shape,bool);sj_=np.isin(B,et('^sulcus-corporis-callosi'))&(np.broadcast_to(zz,L.shape)[c0]>16) # ce sta deasupra santului nu este corp calos
for i in range(nz): st_=np.where(sj_[i],True,st_&~ca[i]);ss_[i]=st_
F_10=gf((ca|LB&u_).astype(np.float32),1.6)/np.maximum(gf(wa.astype(np.float32),1.6),1e-3);m=LB&cut(-14,14,-47,-15,-2,32)[c0]&(F_10>.5)&~ss_
l,n=label(LB&~m);c=np.bincount(l.ravel());c[0]=0;m|=LB&~ss_&(c[l]<64)&(c[l]>0)&cut(-13,13,-46,-15,-2,32)[c0]&(edt(~ca,sampling=.5)<2.)
ix=edt(~ca,return_indices=True,return_distances=False);z_=np.zeros(L.shape,bool);z_[c0]=m;n_=np.zeros(L.shape,np.uint16);n_[c0]=B[tuple(ix)];ALBA[z_]=np.where(np.broadcast_to(xx,L.shape)[z_]<0,SM['s'],SM['d']);pune(z_,n_,'corpul calos sub santul lui',2)
# 11. goluri mici fara nume in corpul calos, cu tesut in ele
c0=np.s_[120:216,110:290,100:190];B=A[c0].copy();ca=np.isin(B,CA);l,n=label(B==0);c=np.bincount(l.ravel());c[0]=10**9;mic=(c[l]<=64)&(G[c0]>50);l,n=label(np.isin(B,et('^sulcus-corporis-callosi')));c=np.bincount(l.ravel());c[0]=10**9;mic|=(c[l]<=64)&(G[c0]>50)&cut(-13,13,-47,-20,0,30)[c0];l,n=label(mic);nv_=np.zeros(n+1);nc_=np.zeros(n+1)
for a_ in range(3):
    for s_ in(1,-1): w_=np.roll(B,s_,a_);h_=mic&(np.roll(l,s_,a_)!=l);nv_+=np.bincount(l[h_],minlength=n+1);nc_+=np.bincount(l[h_&np.isin(w_,CA)],minlength=n+1)
m=mic&(nc_>=.6*np.maximum(nv_,1))[l]&(l>0);ix=edt(~ca,return_indices=True,return_distances=False);z_=np.zeros(L.shape,bool);z_[c0]=m;n_=np.zeros(L.shape,np.uint16);n_[c0]=B[tuple(ix)];ALBA[z_]=np.where(np.broadcast_to(xx,L.shape)[z_]<0,SM['s'],SM['d']);pune(z_,n_,'goluri in corpul calos',2)
c0=np.s_[134:172,140:164,130:173];B=A[c0].copy();ca=np.isin(B,CA);zo=cut(-6,11,-33.5,-28,3,14.2)[c0];t=ca&((gf(G[c0],.5)>55)|~zo);l,n=label(edt(t,sampling=.5)>.75);q=l==np.bincount(l[l>0]).argmax();m=ca&zo&(edt(~q,sampling=.5)>.8) # firele din cisterna de sub splenium nu sunt corp calos
z_=np.zeros(L.shape,bool);z_[c0]=m;pune(z_,0,'fire sub splenium');FI=z_
F_=W+'out/retus_alb.npz' # ce s-a gasit o data ramane si la rulari noi
if os.path.exists(F_): q=np.load(F_)['n'];q[HE]=0;ALBA=np.where(ALBA>0,ALBA,q)
ALBA[FI]=0
np.savez_compressed(F_,n=ALBA)
if AR[:1]==['proba']: np.save(AR[2],A)
else: np.savez_compressed(W+'out/corectii.npz',nou=nou,vechi=vechi);np.savez_compressed(W+'out/lama.npz',m=LAMA)
