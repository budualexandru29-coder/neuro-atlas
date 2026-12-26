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
# 12. sub spleniu: petele de scoarta de pe corpul calos, de pe pulvinar si din meninge, tesutul spleniului ramas fara nume si lichidul dintre spleniu si fornix numit corp calos
c0=np.s_[124:168,118:160,115:174];B=A[c0].copy();g=gf(G[c0],.5);ca=np.isin(B,CA);S_C=np.isin(B,et('^sulcus-corporis-callosi'));cxo=np.isin(B,np.r_[SCO,et('^(cornu-ammonis|subiculum|presubiculum|gyrus-dentatus|cauda-hippocampi)')])
l,n=label(edt(cxo&(g>112),sampling=.5)>.8);c=np.bincount(l.ravel());c[0]=0;KC=c[l]>=60;t=(g>40)&(g<128)&(ca|(B==0)|S_C);l,n=label(edt(t,sampling=.5)>1.1);T_=edt(l!=np.bincount(l[l>0]).argmax(),sampling=.5)<=1.05;T_=t&T_
z12=cut(-12.5,12.5,-47,-29.5,-5,12)[c0];pe_=S_C&(edt(~KC,sampling=.5)>1.6)&z12
TH=et('^(nucle.*(pulvinar|thalam)|thalamus|pulvinar)');d_t=edt(~np.isin(B,TH),sampling=.5);d_c,ix=edt(~ca,return_indices=True,sampling=.5);n12=np.zeros(B.shape,np.uint16);q=pe_&(d_t<d_c)&(d_t<=1.6)&(g>92);ixt=edt(~np.isin(B,TH),return_indices=True,return_distances=False);n12[q]=B[tuple(ixt)][q]
pe_&=(g<112)|(n12>0)|(d_c>1.);q=pe_&(n12==0)&(T_|(d_c<1.)&(g>50)&(np.broadcast_to(yy,L.shape)[c0]>-43.2));n12[q]=B[tuple(ix)][q];m12=pe_ # petele luminoase lipite de corpul calos raman ale santului
y12=np.broadcast_to(yy,L.shape)[c0];u=(B==0)&T_&z12&(d_c<=4.)&(y12>=-36);n12[u]=B[tuple(ix)][u];m12=m12|u
f=ca&~T_&((g<42)&cut(2.5,10,-36,-29.5,5,14)[c0]|cut(-5,5,-47,-43.7,-2,12)[c0]|cut(-6,6,-32.6,-29.5,1,11)[c0]);n12[f]=0;m12=m12|f
z_=np.zeros(L.shape,bool);z_[c0]=m12;n_=np.zeros(L.shape,np.uint16);n_[c0]=n12
c_=z_&np.isin(n_,CA);ALBA[c_]=np.where(np.broadcast_to(xx,L.shape)[c_]<0,SM['s'],SM['d']);pune(z_&np.isin(n_,CA),n_,'spleniul, fata de jos',2);pune(z_&(n_>0)&~np.isin(n_,CA),n_,'pete de pe pulvinar');pune(z_&(n_==0),0,'sub spleniu: lichid si meninge');FI|=z_&(n_==0)
# 13. marginea mediala a nucleului accumbens: intre el si aria subcalosa este o fasie de substanta alba, vazuta ca o vale intunecata; ce este medial de ea este scoarta
for s_,x0,x1,y0,y1 in(('d',2.5,12,4.7,13.3),('s',-14,-3.5,3.7,12.3)):
    c0=np.s_[96:140,214:246,112:172] if s_=='d' else np.s_[96:140,214:246,112:144];AC,AS,WF=NR['nucleus-accumbens-'+s_],NR['area-subcallosa-'+s_],NR['substantia-alba-lobi-frontalis-massa-alba-'+s_];B=A[c0].copy();g=gf(G[c0],.8);ac=B==AC;asc=B==AS;z13=cut(x0,x1,y0,y1,-17.5,-4.5)[c0]
    dm_=edt(~asc,sampling=.5);k_=np.where(asc&(g>158)&(edt(asc,sampling=.5)>.9),1,np.where(ac&(dm_>4.2)&(edt(ac,sampling=.5)>.8),2,0));w_=watershed(-g,k_,mask=(ac|asc|(B==WF))&(gf(G[c0],.5)>40))
    hot=np.zeros(B.shape,bool)
    for a_ in range(3):
        for d_ in(1,-1): hot|=(w_==2)&(np.roll(w_,d_,a_)==1)|(w_==1)&(np.roll(w_,d_,a_)==2)
    dh=edt(~hot,sampling=.5);fa=ac&z13&(dh<1.9)&(gf(G[c0],.6)<150);l,n=label(fa|hot&ac&z13);c=np.bincount(l.ravel());c[0]=0;fa=l==c.argmax();fa=(gf(fa.astype(np.float32),.8)>.45)&ac&z13
    me=ac&z13&(w_==1)&~fa;l,n=label(asc|me);me&=l==np.bincount(l[asc]).argmax()
    n_=np.zeros(L.shape,np.uint16);n_[c0]=np.where(fa,WF,np.where(me,AS,0));ALBA[n_==WF]=WF;pune(n_==WF,n_,'fasia alba mediala de accumbens, '+s_,2);pune(n_==AS,n_,'aria subcalosa, partea numita accumbens, '+s_)
# 14. lichid cu nume de tesut: in spatele glandei pineale, sub fornix si langa bulb; ramane tesutul legat de miezul structurii, restul ia numele lichidului de alaturi
g4_=gf(G,.4);LI=et('^(ventric|aqued|canalis)')
def lichid(z_,nume,din,prag,net=1.,miez=0,plin=0): # plin: tesutul gros mai luminos de atat ramane al structurii
    t=np.isin(A,din);lb=(A==0)|np.isin(A,LI);l,n=label((g4_<prag)&(t|lb));at=np.unique(l[lb]);m=t&(l>0)&np.isin(l,at[at>0]);r=t&~m # lichidul legat de lichidul din afara
    l,n=label(r);c=np.bincount(l.ravel());c[0]=0;m|=r&(l!=c.argmax())&(gf((m|lb).astype(np.float32),1.)>.35)
    if miez: k=~lb&(g4_>prag);l,n=label(~k);c=np.bincount(l.ravel());c[0]=10**9;k|=c[l]<25;l,n=label(edt(k,sampling=.5)>miez);c=np.bincount(l.ravel());c[0]=0;m|=t&~(k&(edt(l!=c.argmax(),sampling=.5)<=miez+.3)) # si tesutul subtire care nu tine de miez (vase, pie)
    m=t&z_&(gf((m|lb).astype(np.float32),net)>.5*gf((t|lb).astype(np.float32),net))&dil(m,iterations=2)
    l,n=label(t&~m);c=np.bincount(l.ravel());c[0]=10**9;m|=(c[l]<40)&dil(m) # bucatile ramase in lichid
    l,n=label(m|lb);at=np.unique(l[lb]);m&=np.isin(l,at[at>0]) # golurile din interiorul structurii raman ale ei
    if plin: b=m&(g4_>plin);b&=edt(~(edt(b|(t&~m),sampling=.5)>.8),sampling=.5)<=.9;l,n=label(b);c=np.bincount(l.ravel());c[0]=0;m&=~(c[l]>=16)
    ix=edt(~lb,return_indices=True,return_distances=False);n_=A[tuple(ix)];pune(m,n_,nume);return m
FI|=lichid(cut(-4,4,-41.5,-29.5,-6.5,2.5),'in spatele glandei pineale',et('^mesencephalon'),70)
FI|=lichid(cut(-22,22,-40,2,5,22),'sub fornix',et('^(fornix|crus-forn|corpus-forn|columna-forn|commissura-forn|fibrae-forn)'),50,.5,0,120)
FI|=lichid(cut(-20,20,-50,-24,-60,-38),'langa bulb',et('^medulla-oblongata'),45,1.,1.2)
FI|=lichid(cut(-20,20,-42,-10,-24,2),'langa mezencefal',et('^mesencephalon'),42,1.,1.2,110)
# 15. amigdala: in fata se opreste la linia alba dintre ea si scoarta (suprafata din amigdala_fata.py), jos unde incepe substanta alba intunecata; insulele cenusii dintre fibre raman ale ei
from scipy.ndimage import grey_closing as gcl,map_coordinates
from scipy.interpolate import RegularGridInterpolator as RGI
AF=np.load(W+'out/amigdala_fata.npz')
for s_,WT in(('d',TD),('s',TS)):
    c0=np.s_[70:116,190:234,62:112] if s_=='s' else np.s_[70:116,190:234,172:222];B=A[c0].copy();sh=B.shape;x_,y_,z_=[np.broadcast_to(v,L.shape)[c0] for v in(xx,yy,zz)];XF,ZF=AF['x'+s_],AF['z'+s_]
    yf=RGI((ZF,XF),AF['y'+s_])(np.stack([z_[:,0].clip(ZF[0],ZF[-1]),x_[:,0].clip(XF[0],XF[-1])],-1))[:,None]
    AAn=NR['area-amygdaloidea-anterior-'+s_];aa=B==AAn # aria amigdaliana anterioara sta in fata nucleilor: lipita de linie, pe fiecare coloana
    q=np.where(aa,y_-yf,99.).min(1);w=q<90;t=gf(w.astype(float),2.);sp_=gf(np.where(w,(q-.25).clip(0),0.),2.)/np.maximum(t,1e-3);G3=np.meshgrid(*map(np.arange,sh),indexing='ij');aan=map_coordinates(aa.astype(np.float32),[G3[0],G3[1]+2*sp_[:,None],G3[2]],order=1)>.5
    am=aa|np.isin(B,et('^(nucleus-amygdalae-(lateralis|basalis-lateralis)|corpus-amygdaloideum)-'+s_));LW=np.isin(B,LOB);h=gf(gcl(gf(G[c0],.4),(3,3,5)),.6)
    f=am&(aa|(y_>yf+.25)&(z_<=-9));w=f&(h<128);l,n=label(w|LW);w&=l==np.bincount(l[LW]).argmax();w=f&(gf((w|LW).astype(np.float32),1.)>.5);l,n=label(w|LW);w&=l==np.bincount(l[LW]).argmax() # in fata liniei: substanta alba, apoi scoarta
    CXA=et('^(sulcus-circularis-insulae|planum-polare|gyrus-parahippocampalis|gyri-temp|polus-temp)');cx=np.isin(B,CXA);ix=edt(~cx,return_indices=True,return_distances=False);V=np.stack([gf((np.where(f,B[tuple(ix)],B)==k).astype(np.float32),1.6) for k in CXA]);n0=np.where(w,WT,np.where(f,CXA[V.argmax(0)],0)).astype(np.uint16)
    n_=np.zeros(L.shape,np.uint16);n_[c0]=n0;ALBA[n_==WT]=WT;pune(n_>0,n_,'in fata amigdalei, '+s_)
    B=A[c0];ta=np.isin(B,et('^(nucleus-amygdalae|corpus-amygdaloideum|area-amygdaloidea|area-transitionis).*-'+s_));sb=ta&~aan&(edt(edt(ta,sampling=.5)<=.9,sampling=.5)>1.2)&(y_>yf-2.5)&(np.abs(x_)>26)&(z_>-22);ix=edt(ta|(B==0),return_indices=True,return_distances=False);n_[:]=0;n_[c0]=np.where(sb,B[tuple(ix)],0);pune(n_>0,n_,'cornul subtire al amigdalei, '+s_)
    B=A[c0];aa=aan&(y_>yf)&(G[c0]>60)&((B>0)&~np.isin(B,et('^(ventric|tractus|chiasma|putamen|globus|claustrum)')));n_[:]=0;n_[c0]=np.where(aa,AAn,0);pune(n_>0,n_,'aria amigdaliana anterioara, '+s_)
    B=A[c0];am=np.isin(B,et('^nucleus-amygdalae-(lateralis|basalis-lateralis)-'+s_));m=am&(z_<=-21.5)&(y_>-6.5)&(h<122);l,n=label(m|LW);m&=l==np.bincount(l[LW]).argmax();m=am&(z_<=-21.5)&(y_>-6.5)&(gf((m|LW).astype(np.float32),1.)>.5)&(h<135);l,n=label(m|LW);m&=l==np.bincount(l[LW]).argmax()
    r=am&~m;l,n=label(r);c=np.bincount(l.ravel());c[0]=0;m|=r&(c[l]<200)&(z_<=-21.5);n_[:]=0;n_[c0]=np.where(m,WT,0);ALBA[n_==WT]=WT;pune(n_>0,n_,'sub amigdala, '+s_,2)
# 16. ventriculii laterali: numele lor se opreste la lumenul de pe scanare (ventri_lumen.py); peretele ia numele tesutului de alaturi, iar lichidul din colturi pe al ventriculului
VL=np.load(W+'out/ventri_lumen.npz');FL=np.setdiff1d(np.arange(1,len(ID)),et('^(ventric|plexus|aqued|canalis|arteri|vena|sinus|sulcus|gyr|septum)'))
for s_ in 'sd':
    n=NR['ventriculus-lateralis-'+s_];M=np.unpackbits(VL[s_])[:np.prod(VL['n'+s_])].reshape(VL['n'+s_]).astype(np.float32);o_=VL['o'+s_]
    I_=np.meshgrid((zz.ravel()-o_[2])/.25,(yy.ravel()-o_[1])/.25,(xx.ravel()-o_[0])/.25,indexing='ij');V=map_coordinates(gf(M,.8),I_,order=1)>.5;del I_
    m=(A==n)&~V&(G>40);l,k=label(m);r=edt(~np.isin(A,np.setdiff1d(FL,et('-'+'ds'['sd'.index(s_)]+'$'))),return_indices=True,sampling=.5);n_=np.where(r[0]<=3.,A[tuple(r[1])],65535);alb=m&np.isin(n_,np.r_[LOB,et('massa-alba|^corpus-callosum|^corona|^forceps|^cingulum|^tapetum')])
    q=np.where(np.isin(n_,CA),SM[s_],n_);ALBA[alb&(n_<65535)]=q[alb&(n_<65535)];pune(m&~alb,n_,'peretele ventriculului lateral, '+s_);pune(alb,n_,'peretele ventriculului lateral, substanta alba, '+s_,2)
    m=V&(A!=n)&~np.isin(A,et('^plexus'))&(G<45);pune(m&(edt(A!=n,sampling=.5)<=2.5),n,'lichid in colturile ventriculului, '+s_)
# 16b. comisura anterioara si fimbria: in sectiuni poarta numele lor pe tot traseul formei 3D trase pe scanare (comisura avea lateral numele nucleului striei terminale si al globului palid, fimbria pe al capsulei interne)
from rep_n import umple
U5=np.load(W+'ex/u5.npy')
def in_forma(m): # voxelii de 0,5 mm aflati mai mult de jumatate in forma
    P=ap(Ti,np.asarray(m['v'],float));a=np.maximum(np.floor((P.min(0)-O)*2).astype(int)-2,0);b=np.ceil((P.max(0)-O)*2).astype(int)+3;q=umple(P,m['f'],O+a*.5-.125,(b-a)*2,.25).astype(np.float32);z,y,x=q.shape;q=q.reshape(z//2,2,y//2,2,x//2,2).mean((1,3,5));r=np.zeros(L.shape,bool);r[a[2]:b[2],a[1]:b[1],a[0]:b[0]]=q>.5;return r
_c=pickle.load(open(W+'out/rep_zw_nuclei.pkl','rb'))[('Commissura anterior','m')];_f=pickle.load(open(W+'out/rep_zzzzzz_z_fimbria.pkl','rb'))
CO=NR['commissura-anterior'];m=in_forma(_c)&~np.isin(A,et('^(ventric|columna|area-subc|gyr|sulc)'))&(U5>60);v_=(A==CO)&~m;pune(m,CO,'comisura anterioara');pune(v_,aproape(v_,np.setdiff1d(np.arange(1,len(ID)),np.r_[CO,et('^(ventric|plexus)')]),3.),'langa comisura anterioara')
HI_=et('^(cornu-ammonis|subiculum|presubiculum|parasubiculum|gyrus-dentatus|hippocampus|cauda-hippocampi)')
for s_,sd in(('s','l'),('d','r')):
    n=NR['fimbria-hippocampi-'+s_];m=in_forma(_f[('Fimbria hippocampi',sd)])&(U5>70)&~np.isin(A,et('^(ventric|fornix)'))&~(np.isin(A,HI_)&(U5>(185 if s_=='d' else 160)));v_=(A==n)&~m;pune(m,n,'fimbria, '+s_);pune(v_,aproape(v_,np.setdiff1d(np.arange(1,len(ID)),np.r_[n,et('^(ventric|plexus)')]),3.),'langa fimbrie, '+s_)
    z_=cut(-38,-16,-37,-18,-14,8) if s_=='s' else cut(16,38,-37,-18,-14,8);k=np.isin(A,et('^capsula-interna.*-'+s_+'$'));l,nn=label(k&(edt(~z_,sampling=.5)<8));c=np.bincount(l.ravel());c[0]=0;m=k&z_&(l>0)&(l!=c.argmax())&(c[l]<1200);pune(m,aproape(m,np.r_[n,HI_],3.),'bucati de capsula sub fisura coroidiana, '+s_)
# capatul din spate al fimbriei stangi (y -39…-35): fasia de pe hipocamp este fimbria si piciorul fornixului, fasia dintre cele doua linii de lichid este baza plexului
b_=np.array([[-32,-11],[-39.2,-35],[-4,13]]);a_=np.round((b_-O[:,None])/.5).astype(int);sl=np.s_[a_[2,0]:a_[2,1],a_[1,0]:a_[1,1],a_[0,0]:a_[0,1]];a0=A[sl];u0=U5[sl];z1,y1,x1=np.indices(a0.shape);x1=x1*.5+O[0]+a_[0,0]*.5;z1=z1*.5+O[2]+a_[2,0]*.5
FN=NR['fornix'];FM=NR['fimbria-hippocampi-s'];k0=np.isin(a0,et('^(capsula-interna-pars-retro|substantia-alba-lobi-(pariet|tempor)|corona-radiata-post).*-s$'))&(np.abs(z1-6.3-(x1+22.5))<3.2)|(a0==NR['stria-terminalis-s'])&(np.abs(z1-6.3-(x1+22.5))<1.8)|(a0==NR['substantia-alba-lobi-parietalis-massa-alba-s'])&(edt(a0!=FN,sampling=.5)<1.6)
dh=edt(~np.isin(a0,HI_),sampling=(.5,50,.5));nn_=np.where(u0<80,NR['ventriculus-lateralis-s'],np.where(dh<=1.6,np.where(x1<-19.5,FM,FN),np.where((a0==NR['substantia-alba-lobi-parietalis-massa-alba-s'])&(edt(a0!=FN,sampling=.5)<1.1)&(u0>105),FN,np.where(x1>-19.5,65535,NR['plexus-choroideus-ventriculi-lateralis-s']))))
m=np.zeros(A.shape,bool);m[sl]=k0;w_=np.full(A.shape,65535,A.dtype);w_[sl]=np.where(k0,nn_,65535);pune(m,w_,'capatul posterior al fimbriei stangi')
MC=et('^(nucleus-(raphes|nervi|accessorius|ambiguus|dorsalis-nervi|motorius|tractus-solit)|nuclei-sensorii|locus-coer)') # nucleii mici raman deasupra substantei cenusii centrale si a formatiei reticulate
# 16d. nucleul olivar inferior retrasat (oliva.py) si formatia reticulata din spatele lui
_o=pickle.load(open(W+'out/rep_zzzzzz_z_oliva.pkl','rb'));BM=NR['medulla-oblongata']
for s_,sd in(('s','l'),('d','r')):
    n=NR['nucleus-olivaris-inferior-'+s_];n2=NR['formatio-reticularis-medullae-oblongatae-'+s_];m=in_forma(_o[('Nucleus olivaris inferior',sd)]);m2=in_forma(_o[('Formatio reticularis medullae oblongatae',sd)]);v_=(np.isin(A,[n,n2]))&~m&~m2;pune(v_,BM,'locul vechi al nucleului olivar si al formatiei reticulate, '+s_);pune(m&(A>0),n,'nucleul olivar inferior, '+s_);pune(m2&(A>0)&~m&~np.isin(A,MC),n2,'formatia reticulata a bulbului, '+s_)
# 16e. tectul: coliculii, substanta cenusie centrala si comisura posterioara retrase (tectum.py, tectum_fata.py)
_t=pickle.load(open(W+'out/rep_zzzzzz_z_tectum.pkl','rb'));_t.update({k:r for k,r in pickle.load(open(W+'out/rep_zzzzzz_z_tectfata.pkl','rb')).items() if k[0]=='Colliculus superior'});ME=NR['mesencephalon'];VN=et('^(ventric|aqued)');_m={}
for (la,sd),r in _t.items(): _m[NR[{'Substantia grisea centralis':'substantia-grisea-centralis','Commissura posterior':'commissura-posterior'}.get(la) or la.lower().replace(' ','-')+{'l':'-s','r':'-d'}[sd]]]=in_forma(r)
vv=np.isin(A,list(_m));tot=np.zeros(A.shape,bool)
for m in _m.values(): tot|=m
VE=np.setdiff1d(et('^(mesencephalon|pons|thalamus|nucleus-|corpus-genic|area-pret|formatio|ventriculus-tertius|aqued)'),MC);v_=vv&~tot;pune(v_,np.where(U5<62,0,aproape(v_,VE,4.)),'locul vechi al coliculilor, al substantei cenusii centrale si al comisurii posterioare')
for n,m in _m.items(): pune(m&~np.isin(A,VN)&(U5>62)&~np.isin(A,MC)&~np.isin(A,et('^(glandula|habenula|thalamus|nucleus-(pulv|mediod|centrom|parafas))')),n,'tectul: '+ID[n])
# 16c. vase si lichid cu nume de tesut: fasia din spatele glandei pineale si o vena de langa ea, arterele vertebrale si smocurile de vase din fata bulbului
GP=NR['glandula-pinealis'];t_=(A==GP)&(U5>75);l,nn=label(t_);c=np.bincount(l.ravel());c[0]=0;c_=fill(l==c.argmax());m=(A==GP)&~dil(c_,iterations=1)|(A==GP)&cut(-5,5,-37,-32,-3,-.5)&(U5<60)|(A==GP)&cut(-7,-3.6,-34,-29.8,-1,2.6);pune(m,0,'fluid si vena langa glanda pineala')
b_=np.array([[-8,8.5],[-33,-24.6],[-2.6,3.5]]);a_=np.round((b_-O[:,None])/.5).astype(int);sl=np.s_[a_[2,0]:a_[2,1],a_[1,0]:a_[1,1],a_[0,0]:a_[0,1]];a0=A[sl];u0=U5[sl];z1,_y,x1=np.indices(a0.shape)*.5+(O+a_[:,0]*.5)[::-1][:,None,None,None]
AL=np.isin(a0,et('^(mesencephalon|area-pretect|habenula|nucleus-(paraf|mediod|centrom|pulv)|commissura-post)'))|(a0==0);t_=(u0>165)&(z1>-1.8)&(np.abs(x1-.5)<6)&(AL|(a0==GP));l,nn=label(t_&~dil(np.isin(a0,et('^(thalamus|colliculus)')),iterations=1));c=np.bincount(l[a0==GP],minlength=nn+1);c[0]=0;g_=l==c.argmax();g_=g_|(a0==GP);g_=~dil(~dil(g_,iterations=2),iterations=2)|g_ # glanda este mai luminoasa decat tectul si despartita de el prin lichid
m=np.zeros(A.shape,bool);m[sl]=g_&AL&(u0>120)&(z1>-1.8);m|=(A==NR['mesencephalon'])&cut(-2.6,3,-29.8,-26.4,-2.2,-1.8);pune(m,GP,'baza glandei pineale');m[:]=False;m[sl]=np.isin(A[sl],et('^(mesencephalon|area-pretect|habenula)'))&(u0<115);pune(m,0,'lichid intre glanda pineala si tect')
CO_=NR['commissura-posterior'];m=dil(A==CO_,iterations=2)&cut(-2.7,3,-26.4,-23.4,-4.1,-.4)&(U5>112)&np.isin(A,[0,NR['ventriculus-tertius'],NR['mesencephalon'],NR['habenula-d'],NR['habenula-s'],NR['aqueductus-mesencephali']]);pune(m,CO_,'marginea comisurii posterioare') # cuta intreaga dintre recesul pineal si apeduct
_h=pickle.load(open(W+'out/rep_zzzzzz_z_habenula.pkl','rb'));_m={NR[('habenula-' if la=='Habenula' else 'stria-medullaris-thalami-')+{'l':'s','r':'d'}[sd]]:in_forma(r) for (la,sd),r in _h.items()};tot=np.zeros(A.shape,bool)
for m in _m.values(): tot|=m
v_=np.isin(A,list(_m))&~tot;pune(v_,np.where(U5<95,0,aproape(v_,et('^(nucleus-(mediod|parafas|centrom|pulv|anterov|centralis)|area-pret|thalamus|commissura-post|mesenc|ventriculus-tert)'),4.)),'locul vechi al habenulei si al striei medulare')
for n,m in _m.items(): pune(m&(U5>95)&~np.isin(A,[GP,CO_]),n,'retrasat: '+ID[n])
# 16h. coloanele fornixului, tractul mamilotalamic, fornixul si septul pelucid (columne.py)
_h=pickle.load(open(W+'out/rep_zzzzzz_z_columne.pkl','rb'));_m={NR[la.lower().replace(' ','-')+{'l':'-s','r':'-d','m':''}[sd]]:in_forma(_h[la,sd]) for la,sd in sorted(_h,key=lambda k:('Septum','Fornix','Columna','Tractus').index(k[0].split()[0]))};tot=np.zeros(A.shape,bool)
for m in _m.values(): tot|=m
v_=np.isin(A,list(_m))&~tot&~((A==NR['fornix'])&cut(-40,40,-60,-20,-20,40));q_=np.setdiff1d(np.arange(1,len(ID)),np.r_[list(_m),VN,et('^(gyr|sulc|area-subc|plexus)')]);pune(v_,np.where(U5<90,aproape(v_,np.r_[0,VN],5.),aproape(v_,q_,5.)),'locul vechi al coloanelor, al fornixului si al septului')
for n,m in _m.items(): pune(m&(U5>85)&~np.isin(A,et('^(commissura|chiasma|fimbria)')),n,'retrasat: '+ID[n])
# 16i. stria terminala si nucleul patului ei (terminala.py)
_h=pickle.load(open(W+'out/rep_zzzzzz_z_terminala.pkl','rb'));_m={NR[la.lower().replace(' ','-')+{'l':'-s','r':'-d'}[sd]]:in_forma(_h[la,sd]) for la,sd in sorted(_h,key=lambda k:k[0])};tot=np.zeros(A.shape,bool)
for m in _m.values(): tot|=m
v_=np.isin(A,list(_m))&~tot;q_=np.setdiff1d(np.arange(1,len(ID)),np.r_[list(_m),VN,et('^(gyr|sulc|plexus|vena|arter|rami)')]);pune(v_,np.where(U5<90,aproape(v_,np.r_[0,VN],5.),aproape(v_,q_,6.)),'locul vechi al striei terminale si al nucleului ei')
for n,m in _m.items(): pune(m&(U5>85)&~np.isin(A,et('^(commissura|chiasma|fimbria|columna-forn'+('' if ID[n].startswith('stria') else '|nucleus-caud')+')')),n,'retrasat: '+ID[n])
GR=[s['g'] for s in S];DV=[i for i,n in enumerate(ID) if i and (GR[i-1]=='th' or re.match('(habenula|stria-med|area-pret|corpus-genic|pons|medulla-ob|mesencephalon|colliculus-(inf|sup)|thalamus|fornix|columna-forn)',n))];AFR=np.r_[0,VN];d_=(np.isin(A,DV)|np.isin(A,AFR))&(U5<80);l,nn=label(d_);c=np.bincount(l[np.isin(A,AFR)&d_],minlength=nn+1);c[0]=0;m=np.isin(A,DV)&(c[l]>40);pune(m,aproape(m,AFR,3.),'lichid la marginea talamusului si a trunchiului') # numele nucleilor treceau cu un voxel-doi in lichidul dintre talamus si fornix
BU_=et('^(medulla-obl|nucleus-(oliv|ambig|hypogl|nervi-hypo|tractus-sol|dorsalis-nervi-v|sensorius|grac|cune)|formatio-ret|tractus-pyr|pyramis|pons|nuclei-pontis)');b_=np.array([[-16,16],[-42,-16],[-66,-44]]);a_=np.round((b_-O[:,None])/.5).astype(int);sl=np.s_[a_[2,0]:a_[2,1],a_[1,0]:a_[1,1],a_[0,0]:a_[0,1]]
t_=np.isin(A[sl],et('^(medulla-obl|nucleus-|formatio-ret|pons|tractus-|fascic|lemnis)'))&(U5[sl]>80);t_=np.pad(t_,8,mode='edge');o_=edt(edt(t_)<=5)>5;o_=edt(~(edt(t_)>5))<=5;o_=(o_|dil(o_,iterations=1)&t_)[8:-8,8:-8,8:-8];m=np.zeros(A.shape,bool);m[sl]=(A[sl]==NR['medulla-oblongata'])&~o_;m|=(A==NR['medulla-oblongata'])&cut(0,10,-27.8,-18,-52,-48.7)|(A==NR['medulla-oblongata'])&cut(1.5,10,-29.2,-18,-51.4,-48.7);pune(m,0,'vase in jurul bulbului')
# 17. tesut ramas fara nume, gasit in jurul structurilor: ia numele structurii de care este lipit. Se citeste pe scanarea nemascata (scan_mediat.py), fiindca g5 este taiata la baza cerebelului
def fara_nume(z_,C_,nume,a_=150,b_=256,dmax=4.,gros=.6):
    lo=tuple(slice(max(q.min()-12,0),q.max()+13) for q in np.nonzero(z_));B=A[lo];u=U5[lo];z_=z_[lo];c=np.isin(B,C_);t=(B==0)&(u>a_)&(u<b_);t=(B==0)&z_&(edt(~(edt(t|c,sampling=.5)>gros),sampling=.5)<=gros+.1)&(t|(gf((t|c).astype(np.float32),1.)>.6)&(u>90));l,n=label(t|c);at=np.zeros(n+1,bool);at[np.unique(l[c])]=True;at[0]=False;t&=at[l]
    l,n=label(t);k=np.bincount(l.ravel());k[0]=0;t&=k[l]>=16;d,ix=edt(~c,return_indices=True,sampling=.5);t&=d<=dmax;n_=np.zeros(L.shape,np.uint16);m=np.zeros(L.shape,bool);m[lo]=t;n_[lo]=B[tuple(ix)];pune(m,n_,nume)
fara_nume(cut(-8,8,-41,-36,-17,-9),[NR['mesencephalon']],'coliculii inferiori',120);BU=np.r_[NR['medulla-oblongata'],et('^nucle(us|i)-(gracilis|cuneatus|dorsalis-nervi-vagi|nervi-hypoglossi|tractus-solitarii|ambiguus)')];m=cut(-9,9,-49.5,-44.5,-60,-51.5)&(gf(U5.astype(np.float32),.8)<172);B_=A.copy();fara_nume(m,BU,'bulbul sub ventriculul IV',88,175,4.5);q=(B_==0)&(A>0);A[q]=NR['medulla-oblongata'];nou[q]=A[q]
fara_nume(cut(8.5,12,-14,-8,-23,-16),SCO,'marginea mediala a uncusului drept',140);fara_nume(cut(-32,32,-70,-38,-67,-51.5),et('^lobul.*cerebelli'),'baza cerebelului: folii ale lobulilor VIII si IX',150,256,4.5)
# 17b. hotarul dintre bulb si lobulul IX: scoarta cerebeloasa este luminoasa (peste 160), fata bulbului intunecata (sub 145); numele bulbului intra 1-1,5 mm in scoarta
c0=np.s_[24:62,108:134,114:176];B=A[c0];u=gf(U5[c0].astype(np.float32),.35);CB_=np.isin(B,et('^lobul.*cerebelli'));BL=B==NR['medulla-oblongata'];z17=cut(-14,14,-52,-43.5,-56,-39.5)[c0]&~cut(-2.6,2.6,-49,-42,-60,-49.5)[c0]
q=z17&BL&(u>156);q=lipite(q,CB_,8);q=z17&BL&(gf((q|CB_).astype(np.float32),.8)>.5)&(u>140);ix=edt(~CB_,return_indices=True,return_distances=False);n_=np.zeros(L.shape,np.uint16);n_[c0]=np.where(q,B[tuple(ix)],0);pune(n_>0,n_,'scoarta lobulului IX numita bulb')
# 19. locuri gasite la a zecea verificare
# 19a. santul dintre pedunculul cerebelos superior si foliile mediale ale lobulilor I-IV (sant_ponto.py): scoarta luminoasa de dincolo de sant este cerebel, nu punte
def pe_grila(M,o,H,s=0.): # parte din masca fina, citita in mijlocul voxelilor de 0,5 mm
    I_=np.meshgrid((zz.ravel()-o[2])/H,(yy.ravel()-o[1])/H,(xx.ravel()-o[0])/H,indexing='ij');return map_coordinates(gf(M.astype(np.float32),.25/H) if s==0 else gf(M.astype(np.float32),s),I_,order=1,cval=0.)
_s=np.load(W+'ex/sant_ponto.npz');CS=pe_grila(_s['C'],_s['o'],float(_s['H']));BS_=pe_grila(_s['B'],_s['o'],float(_s['H']));u=gf(U5.astype(np.float32),.6);PO=np.isin(A,et('^(pons|nucle(us|i)-(tegmentalis-ped|parabrach|sensorii-nervi-trig)|locus-coer|mesenceph)'))
_z=cut(-14,14,-48.5,-32.5,-32.5,-14.5);LI={s_:NR['lobuli-i-iv-cerebelli-'+s_] for s_ in 'sd'};q=_z&(CS>.5)&(CS>BS_)&PO&(u>132);q|=_z&(CS>.5)&PO&(edt(~q,sampling=.5)<=1.)&(u>118);q=lipite(q,np.isin(A,et('^(lobuli-i-iv|lobulus-v-)')),8)
q|=_z&(CS>.5)&PO&(gf(q.astype(np.float32),1.2)>.5);n_=np.where(xx<0,LI['s'],LI['d'])*np.ones(L.shape,np.uint16);pune(q,n_,'foliile lobulilor I-IV numite punte')
q=_z&PO&(CS>.5);l,n=label(np.isin(A,et('^(pons|nucle|locus|format|mesenc|medulla-ob|colliculus|substantia-gr|lamina)')));c=np.bincount(l.ravel());c[0]=0;q&=(l!=c.argmax());pune(q,aproape(q,et('^(lobuli-i-iv|corpus-medullare)'),3.),'resturi de punte intre folii')
q=_z&np.isin(A,[LI['s'],LI['d']])&(BS_>.6)&(np.abs(xx)>3.2)&(np.abs(xx)<10)&(u<150)&(zz<-20);q=lipite(q,A==NR['pons'],4);pune(q,NR['pons'],'pedunculul cerebelos superior numit lobul')
q=_z&(np.abs(xx)>4.5)&(np.abs(xx)<12)&(CS+BS_>.05)&(yy<-34)&PO&(U5<74);pune(q,0,'lichidul din sant')
q=_z&(BS_>.5)&(yy<-39)&(np.abs(xx)>2.6)&np.isin(A,[NR['pons'],NR['corpus-medullare-cerebelli-arbor-vitae']]);_f=[gf(((A==k)&q).astype(np.float32),1.8) for k in(NR['pons'],NR['corpus-medullare-cerebelli-arbor-vitae'])];pune(q,np.where(_f[0]>=_f[1],NR['pons'],NR['corpus-medullare-cerebelli-arbor-vitae']),'hotarul dintre punte si substanta alba a cerebelului, in peduncul')
fara_nume(cut(-14,14,-48,-33,-32,-14)&(CS>.5),[LI['s'],LI['d']],'marginea foliilor I-IV',130,250,2.)
# 19b. pedunculul cerebelos inferior: fibrele lui sunt intunecate si fusesera scoase odata cu vasele din jurul bulbului
BU=np.r_[NR['medulla-oblongata'],et('^nucle(us|i)-(sensorii-nervi-trig|cochlear|vestib|gracilis|cuneatus)')];_z=(cut(7,13.8,-44.5,-36.5,-51,-42.5)|cut(-13.8,-7,-44.5,-36.5,-51,-42.5));t=((A==0)&(U5>74)&(U5<175)&_z);k=t|np.isin(A,np.r_[BU,et('^(pons|corpus-medullare)')]);k=k[_:=np.s_[20:75,110:160,100:190]];r=edt(np.pad(k,6,mode='edge'))[6:-6,6:-6,6:-6]>2.6;r=edt(~np.pad(r,6))[6:-6,6:-6,6:-6]<=2.7;m=np.zeros(L.shape,bool);m[_]=r&t[_];pune(lipite(m,np.isin(A,BU),8),NR['medulla-oblongata'],'pedunculul cerebelos inferior')
# 19c. septul si marginile fornixului numite substanta alba bazala
SB=et('^substantia-alba-basalis');_z=cut(-7.5,9.5,-2.5,10.5,-1.,14);q=_z&np.isin(A,SB);ve=np.isin(A,et('^ventriculus-lat'));lic=q&(U5<88);pune(lic,aproape(lic,et('^ventriculus-lat'),2.5),'lichid numit substanta alba bazala');q&=~lic
VL=np.load(W+'out/ventri_lumen.npz');_V=np.zeros(L.shape,bool)
for s_ in 'sd': _V|=pe_grila(np.unpackbits(VL[s_])[:np.prod(VL['n'+s_])].reshape(VL['n'+s_]),VL['o'+s_],.25,.8)>.5
pune(q&_V,np.where(xx<0,NR['ventriculus-lateralis-s'],NR['ventriculus-lateralis-d']),'ventriculul de langa fornix numit substanta alba bazala');q&=~_V
pune((A==NR['nucleus-anteroventralis-thalami-s'])&cut(-4,-1,-.5,2.6,6,13),NR['fornix'],'fornix numit nucleu anteroventral')
q&=~((yy<3)&(np.abs(xx)>2)&(zz<1.5)&(edt(~np.isin(A,et('^(columna-forn|fornix)')),sampling=.5)>1.6));pune(q,aproape(q,et('^(nuclei-septales|septum-pell|columna-forn|fornix|nucleus-interst|stria-term|nucleus-caud|commissura-ant)'),4.),'septul si marginile fornixului')
# 19d. fasia dintre lichid si tapet: peretele ventriculului este tapet, nu substanta alba de lob
for s_ in 'sd':
    ve=A==NR['ventriculus-lateralis-'+s_];lb=np.isin(A,et('^substantia-alba-lobi-.*-'+s_+'$'));tp=np.isin(A,et('^(tapetum|corpus-callosum|forceps).*'+s_+'$|^corpus-callosum'));dv=edt(~ve,sampling=.5);dt=edt(~tp,sampling=.5);q=lb&(dv<=2.1)&(dt<=2.1);q&=(dv+dt)<=2.9;q=lipite(q,ve,3);pune(q,aproape(q,et('^(tapetum|corpus-callosum|forceps)'),2.6),'peretele ventriculului: tapet, '+s_,2)
# 19e. marginile unor forme trase pe scanare
_p=pickle.load(open(W+'out/rep_zzzzzz_z_pineala.pkl','rb'));GP=NR['glandula-pinealis'];m=in_forma(_p[next(k for k in _p if k[0]=='Glandula pinealis')]);q=(A==GP)&(edt(~m,sampling=.5)>.6);n_=aproape(q,et('^(nucleus|lamina-med|habenula|mesenc|area-pret|commissura-post|colliculus|thalamus)'),3.);pune(q&(U5>95),n_,'glanda pineala in talamus');pune((A==GP)&(edt(~m,sampling=.5)>.6),0,'lichid langa glanda pineala')
_t=pickle.load(open(W+'out/rep_zzzzzz_z_tectfata.pkl','rb'))
for s_,sd in(('s','l'),('d','r')):
    k=NR['colliculus-superior-'+s_];r=_t.get(('Colliculus superior',sd)) or pickle.load(open(W+'out/rep_zw_nuclei.pkl','rb'))[('Colliculus superior',sd)];m=in_forma(r);pune(m&np.isin(A,et('^(nucleus-pulv|lamina-med|area-pret)')),k,'coliculul superior, '+s_)
fara_nume(cut(-12,-8,-38,-34,0,4),[NR['nucleus-pulvinaris-medialis-s']],'marginea pulvinarului stang',105);fara_nume(cut(-2.6,2.1,-37.5,-34.5,-20.5,-16.5),[NR['pons'],NR['mesencephalon']],'valul medular superior',62,256,3.)
q=np.isin(A,et('^corpus-callosum'))&cut(-2,3.5,-4,2,17.5,21.5)&(U5<90);pune(q,aproape(q,et('^ventriculus-lat'),3.),'lichid sub corpul calos')
q=np.isin(A,et('^ventriculus-lat'))&cut(-2.5,2.5,2,18,2,16)&(U5>100);pune(q,aproape(q,[NR['septum-pellucidum']],1.6),'sept numit ventricul')
# 19f. sub fisura coroidiana, la capatul din fata al fimbriei: se inunda pe scanarea fina de la hipocamp si de la capsula pana la linia intunecata a fisurii
OU=np.array([-98.05,-134.05,-72.05]);U2=np.load(W+'ex/u200.npy',mmap_mode='r')
for s_,x0 in(('s',-37.),('d',15.)):
    i0=np.round((np.array([x0,-24.,-18.])-OU)/.2).astype(int);n=np.array([110,40,65]);o_=OU+i0*.2;J=gf(np.asarray(U2[tuple(slice(a,a+b) for a,b in zip(i0[::-1],n[::-1]))]).astype(np.float32),.7);g_=[np.clip(np.round((o_[a]+.2*np.arange(n[a])-O[a])/.5).astype(int),0,L.shape[2-a]-1) for a in range(3)];B=A[np.ix_(g_[2],g_[1],g_[0])];KP=np.isin(B,et('^capsula-interna-pars-retro.*-'+s_+'$'));HP=np.isin(B,np.r_[HI_,et('^fimbria')]);M=np.zeros(J.shape,np.int32);M[HP&(edt(HP)>2)&(J>95)]=1;zf=(o_[2]+.2*np.arange(n[2]))[:,None,None];M[KP&(zf>(-9.2 if s_=='s' else -8.6))&(J>95)]=2;M[np.isin(B,et('^(basis-ped|tractus-opt|zona-inc|nucleus-|corpus-gen)'))&(J>95)]=2;M[J<72]=3;w=watershed(np.maximum(150-J,0),M);r=pe_grila(w==1,o_,.2);q=np.isin(A,et('^capsula-interna-pars-retro.*-'+s_+'$'))&(r>.5)&(U5>85)&cut(-29.5,-17,-21.5,-18,-16,-8) if s_=='s' else np.isin(A,et('^capsula-interna-pars-retro.*-d$'))&(r>.5)&(U5>85)&cut(17,37,-22.5,-18,-16,-8);pune(lipite(q,np.isin(A,HI_)|(A==NR['fimbria-hippocampi-'+s_]),4),NR['fimbria-hippocampi-'+s_],'fimbria sub fisura coroidiana, '+s_)
# 19g. goluri mici, inchise din toate partile de tesut cu nume
t=(A==0)&(U5>85);l,n=label(t);c=np.bincount(l.ravel());VE=np.r_[0,et('^(ventric|aqued|plexus)')];SC_=et(r'^(gyr(?!us-dent)|sulc|lobul|cuneus|precun|polus|planum|area-subc|isthmus)');m=np.zeros(L.shape,bool)
for i,w in enumerate(find_objects(l)):
    if not 4<=c[i+1]<=120: continue
    w=tuple(slice(max(a.start-1,0),a.stop+1) for a in w);z=l[w]==i+1;v=A[w][dil(z)&~z]
    if np.isin(v,VE).mean()<=.06 and np.isin(v,SC_).mean()<.5: m[w]|=z
pune(m,aproape(m,np.setdiff1d(np.arange(1,len(ID)),VE),3.),'goluri inchise in tesut')
# 18. puncte de cel mult 4 voxeli, inconjurate de un singur nume: iau numele acela (structurile foarte mici raman)
SP_=np.bincount(A.ravel(),minlength=len(ID));mic=np.zeros(L.shape,bool);n_=np.zeros(L.shape,np.uint16)
for i,o_ in enumerate(find_objects(A.astype(np.int32))):
    if o_ is None or SP_[i+1]<400: continue
    l,n=label(A[o_]==i+1,np.ones((3,3,3)));c=np.bincount(l.ravel());c[0]=99
    for j,w in enumerate(find_objects(l)) if (c<=4).any() else ():
        if c[j+1]>4: continue
        w=tuple(slice(max(x.start+y.start-1,0),x.start+y.stop+1) for x,y in zip(o_,w));B=A[w];q=B==i+1;v=B[dil(q)&~q];u,k=np.unique(v,return_counts=True)
        if len(v) and k.max()>=.85*len(v) and u[k.argmax()]>0: mic[w]|=q;n_[w][q]=u[k.argmax()]
ALBA[mic&np.isin(n_,et('massa-alba'))]=n_[mic&np.isin(n_,et('massa-alba'))];pune(mic,n_,'puncte izolate')
m=(A==NR['fasciculus-uncinatus-massa-alba-s'])&cut(-31.5,-24,-.5,4.5,-20,-13.5)&(gm>135);l,n=label(m);c=np.bincount(l.ravel());c[0]=0;m=c[l]>40;CXA=et('^(sulcus-circularis-insulae-pars-(ant|inf)|planum-polare).*-s$');V=np.stack([gf((A==k).astype(np.float32),1.6) for k in CXA]);pune(m,CXA[V.argmax(0)],'scoarta de la limenul insulei, numita fascicul uncinat')
# 20. locuri mici gasite la a unsprezecea verificare (vezi nume_fine.py)
import nume_fine;nume_fine.pas(A,ID,U5,pune)
F_=W+'out/retus_alb.npz' # ce s-a gasit o data ramane si la rulari noi
if os.path.exists(F_): q=np.load(F_)['n'];q[HE]=0;ALBA=np.where(ALBA>0,ALBA,q)
ALBA[FI]=0
np.savez_compressed(F_,n=ALBA)
if AR[:1]==['proba']: np.save(AR[2],A)
else: np.savez_compressed(W+'out/corectii.npz',nou=nou,vechi=vechi);np.savez_compressed(W+'out/lama.npz',m=LAMA)
