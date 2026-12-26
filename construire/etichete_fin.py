# Dupa insule_etichete.py: adauga in out/corectii.npz etichetele care nu sunt substanta alba (masa_gri.npz) si corectarile locale vazute la a treia verificare.
# Foloseste volumul facut cu `ultim_tal.py vol fara_corectii`.
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x'];import os
from common import *
import json,gzip
from scipy.ndimage import binary_dilation as dil,label,distance_transform_edt as edt,gaussian_filter as gf
D=W+'site/data/';q=json.load(open(D+'irm.json'));X,Y,Z=q['dim'];O=np.array(q['org'],float);N=X*Y*Z;b=np.frombuffer(gzip.decompress(open(D+'etichete.bin','rb').read()),np.uint8);L=(b[:N].astype(np.uint16)|b[N:].astype(np.uint16)<<8).reshape(Z,Y,X)
S=json.load(open(D+'atlas.json'))['structuri'];ID=['']+[s['id'] for s in S];NR={k:i for i,k in enumerate(ID)};C=np.load(W+'out/corectii.npz');nou,vechi=C['nou'].copy(),C['vechi'].copy();g5=np.load(W+'ex/g5.npy').astype(np.float32);x26=np.ones((3,3,3))
ALB=np.array([('massa-alba' in i or i.startswith('substantia-alba')) for i in ID]);acum=lambda:np.where((nou>0)&(vechi==L),np.where(nou==65535,0,nou),L).astype(np.uint16);gata=[]
def cut(x0,x1,y0,y1,z0,z1): return tuple(slice(int(round((a-O[c])*2)),int(round((b_-O[c])*2))+1) for c,a,b_ in((2,z0,z1),(1,y0,y1),(0,x0,x1)))
def schimba(m,n,nume): # voxelii m primesc eticheta n (65535 = fara); marginea de un voxel cu aceeasi eticheta veche vine cu ei, pentru sectiunile fine
    n=np.broadcast_to(n,L.shape);nou[m]=n[m];vechi[m]=L[m];gata.append((nume,m.sum()/8))
G=np.load(W+'out/masa_gri.npz')['nou'];m=(G>0)&(ALB[L]|(L==0));schimba(m,G,'masa_gri')
def etich(r): return np.array([i for i,k in enumerate(ID) if re.search(r,k)])
import re
def cel_mai_aproape(m,C_,A,dmax=99): # eticheta vecinului celui mai apropiat dintre clasele C_
    s=np.isin(A,C_)&~m;d,ix=edt(~s,return_indices=True,sampling=.5);r=A[tuple(ix)];r=np.where(d<=dmax,r,65535);return r
CB=etich(r'^(lobulus-|lobuli-i-iv).*cerebelli|^corpus-medullare');BS=etich(r'^(pons|medulla-oblongata|mesencephalon|pedunculus-cerebell)');EX={c:NR['capsula-extrema-massa-alba-'+c] for c in 'sd'};xx=(O[0]+.5*np.arange(X))[None,None];yy=(O[1]+.5*np.arange(Y))[None,:,None];zz=(O[2]+.5*np.arange(Z))[:,None,None]
# lama subtire din santurile inchise, unde se ating fetele piale a doua circumvolutiuni vecine, nu este substanta alba: masca substantei albe citita pe scanare (ex/wm.npy) nu o contine.
# Tesutul primeste numele scoartei celei mai apropiate, lichidul dintre maluri ramane fara nume. Peretele ventriculului si bucatile inconjurate de substanta alba raman.
from scipy.ndimage import map_coordinates as mc
_C=np.load(W+'ex/crop.npy');_O4=np.load(W+'ex/A400.npy')[:3,3]+.4*_C[::-1,0];_wm=np.load(W+'ex/wm.npy').astype(np.float32);SCO=etich(r'^(gyr|sulc|lobulus-par|cuneus|precun|polus|planum|area-(?!teg|hypoth|preop)|incis|operc|isthmus|limen|subicul|presub|parasub)');LOB=etich('^substantia-alba-(lobi|insulae)');GM=gf(g5,.6);LAMA=np.zeros(L.shape,np.uint8);_pl=np.load(W+'out/pliuri.npz');PLI=_pl['m'];_m2=lambda a:np.repeat(np.repeat(np.repeat(a.astype(np.float32),2,0),2,1),2,2)[:Z,:Y,:X];LIM=np.clip((22+_m2(_pl['SCOL']))/2,45,88) # jumatatea dintre lichid si scoarta, citita local (pliuri.py)
from santuri import lama
def lame(nume):
    global LAMA
    A=acum();a=np.isin(A,LOB);p=np.argwhere(a);w=np.zeros(L.shape,np.float32);w[a]=mc(_wm,((p*.5+O[::-1]-_O4[::-1])/.4).T,order=1);alb=(ALB[A]&~a)|(a&(w>.4));sc=np.isin(A,SCO);f=gf(alb.astype(np.float32),1.4);fr=f/(f+gf(sc.astype(np.float32),1.4)+1e-3)
    cd=lama(a&(w<.25)&(fr<.6));m=cd&(GM>=LIM);r=cel_mai_aproape(m,SCO,np.where(cd,0,A),4.);m&=r!=65535;schimba(m,r,nume+': scoarta');LAMA[m]=1
    m=cd&(GM<LIM)&(fr<.5);schimba(m,65535,nume+': lichid');LAMA[m]=1
lame('lama din santuri')
# scoarta din pliurile stranse (pliuri.py): numele scoartei vecine; firul inchis la culoare ramas intre maluri este lichid sau scoarta, nu substanta alba
A=acum();m=PLI&np.isin(A,LOB);r=cel_mai_aproape(m,SCO,A,9.);m&=r!=65535;schimba(m,r,'pliuri stranse: scoarta');LAMA[m]=2
A=acum();q_=np.isin(A,LOB);l,nn=label(ALB[A]);c_=np.bincount(l.ravel());c_[0]=0;m=q_&(c_[l]<160)&(edt(~(PLI&~q_),sampling=.5)<1.5);r=cel_mai_aproape(m,SCO,np.where(q_,0,A),4.);m&=r!=65535;schimba(m,np.where(GM>=.62*_m2(_pl['ALBL']),r,65535),'pliuri stranse: firul dintre maluri');LAMA[m]=2
# marginea prea groasa a substantei albe si stratul mai inchis din cortexul entorinal (margini.py)
A=acum();m=np.load(W+'out/margini.npz')['m']&np.isin(A,LOB);r=cel_mai_aproape(m,SCO,A,6.);m&=r!=65535;schimba(m,r,'marginea substantei albe: scoarta');LAMA[m]=2
# substanta alba din girusul lung al insulei nu este capsula extrema: aceasta sta lipita de claustru
A=acum();cl=np.isin(A,etich('^claustrum'));dc=edt(~cl,sampling=.5)
for c in 'sd': m=(A==EX[c])&(dc>4.5);r=cel_mai_aproape(m,np.r_[etich('^(gyr|sulc|planum).*-'+c+'$')],A);schimba(m,np.where(g5<60,65535,np.where(g5>150,r,NR['substantia-alba-insulae-massa-alba-'+c])),'capsula extrema '+c)
# peretii ventriculului IV si ai apeductului: stratul fara eticheta dintre ventricul si trunchi
A=acum();v4=np.isin(A,etich('^(ventriculus-quartus|aqueductus)'));d4=edt(~v4,sampling=.5);m=(A==0)&(d4<2.2)&(zz<-8)&(zz>-52);gm=gf(g5,.6);t=m&(gm>=62);r=cel_mai_aproape(m,np.r_[BS,CB,etich('^nucle.*(vestib|fastig|dentat)')],A,3.);schimba(t,r,'peretele ventriculului IV: tesut');A2=acum();m2=(A2==0)&(d4<1.3)&(gm<62)&(zz>-45)&(yy>-56);schimba(m2,NR['ventriculus-quartus'],'peretele ventriculului IV: lichid')
# tesut fara eticheta inconjurat de cerebel
_c=np.load(W+'out/cordon.npz');CO=_c['o'];k=[np.round((O[a]+.5*np.arange(n)-CO[a])/.4).astype(int) for a,n in((2,Z),(1,Y),(0,X))];ok=[(q_>=0)&(q_<s_) for q_,s_ in zip(k,_c['c'].shape)];cord=np.zeros(L.shape,bool);cord[np.ix_(*ok)]=_c['c'][np.ix_(*[q_[o_] for q_,o_ in zip(k,ok)])]
A=acum();cb=np.isin(A,CB);inch=edt(edt(~cb,sampling=.5)<=1.6,sampling=.5)>1.6;m=(A==0)&inch&(gm>78)&~cord&(edt(~np.isin(A,BS),sampling=.5)>1.2);r=cel_mai_aproape(m,CB,A);schimba(m,r,'cerebel fara eticheta')
# septul pelucid: tesutul dintre cei doi ventriculi, dupa scanare
A=acum();SP=NR['septum-pellucidum'];LV=[NR['ventriculus-lateralis-s'],NR['ventriculus-lateralis-d']];ds=edt(A!=SP,sampling=.5);m=np.isin(A,[SP]+LV)&(ds<1.1)&(abs(xx-.2)<2.2)&(yy>-4)&(yy<27)&(zz>-2)&(zz<30);t=m&(g5>=105)&(A!=SP);schimba(t,SP,'sept: tesut');t=m&(g5<95)&(A==SP);schimba(t,np.where(xx<.2,LV[0],LV[1]),'sept: lichid')
# banda dintre corpul calos si fornix nu este substanta alba bazala
A=acum();BZ=etich('^substantia-alba-basalis');m=np.isin(A,BZ)&(zz>11)&(yy<3);r=cel_mai_aproape(m,np.setdiff1d(np.arange(1,len(ID)),np.r_[BZ,etich('^ventric|^plexus|^sulcus|^gyrus')]),A,3.);schimba(m,np.where(gm<62,65535,r),'sub corpul calos')
# fata laterala a mezencefalului si corpul geniculat medial nu sunt capsula interna; lichidul si vasele din fisura coroidiana raman fara eticheta
for c in 'sd':
    A=acum();RL=NR['capsula-interna-pars-retrolentiformis-massa-alba-'+c];m=(A==RL)&(abs(xx)<21.6)&(zz<-7.5);r=cel_mai_aproape(m,etich('^(corpus-geniculatum-mediale|basis-pedunculi|mesencephalon|colliculus|brachium).*'),A,6.);schimba(m,r,'retrolentiforma pe mezencefal '+c);A=acum();m=(A==RL)&(gm<66)&(zz<-6);schimba(m,65535,'retrolentiforma in fisura coroidiana '+c)
np.savez_compressed(W+'out/corectii.npz',nou=nou,vechi=vechi);[print(f'{a:46s} {b_:8.1f} mm3') for a,b_ in gata];np.save('/tmp/f/L1.npy',acum());np.savez_compressed(W+'out/lama.npz',m=LAMA)
# a doua cautare de bucati ratacite, peste volumul corectat
import subprocess;np.save('/tmp/vol_corectat.npy',acum());subprocess.run([sys.executable,'/home/user/w/scripts/insule_etichete.py','70'],env=dict(os.environ,VOLUM='/tmp/vol_corectat.npy',IESIRE='/tmp/corectii2.npz'),check=True);C2=np.load('/tmp/corectii2.npz');A=acum();m=(C2['nou']>0)&(C2['vechi']==A);n2=C2['nou'].copy();z_=m&(abs(xx)<4)&(zz>22)&(yy>5)&np.isin(A,etich('^corpus-callosum'));n2[z_]=np.where(gm[z_]<100,65535,A[z_]);schimba(m,n2,'a doua trecere')

# Piciorul peduncular se vede pana unde intra in punte (z -24): partea laterala si ventrala a substantei negre. Atlasul-sursa il numea „mezencefal” sub z -14.
MS=NR['mesencephalon'];FATA={}
for c in 'sd':
    A=acum();sg=-1 if c=='s' else 1;SN,BP=NR['substantia-nigra-'+c],NR['basis-pedunculi-'+c];P=[]
    for z in np.arange(-10,-18.5,-.5): # marginea laterala a substantei negre, rand cu rand
        k=int(round((z-O[2])*2));w=np.argwhere(A[k]==SN)*.5
        for y in np.unique(w[:,0]): x=(w[w[:,0]==y,1]+O[0])*sg;P.append((x.max(),y+O[1],z))
    P=np.array(P);M=np.c_[np.ones(len(P)),P[:,1],P[:,2]];k=np.linalg.lstsq(M,P[:,0],rcond=None)[0]
    for _ in range(3): r=P[:,0]-M@k;q_=abs(r)<1.6;k=np.linalg.lstsq(M[q_],P[q_,0],rcond=None)[0]
    ax=xx*sg;lat=k[0]+k[1]*yy+k[2]*np.maximum(zz,-19.)-.9*np.maximum(yy+14-np.minimum(zz+15,0),0);print('marginea laterala a nigrei',c,k.round(2),'abatere',np.abs(P[:,0]-M@k).mean().round(2))
    m=(A==MS)&(zz<=-11.5)&(zz>-26)&(ax>3.5)&((ax>lat)&(yy>-25+.25*(ax-11))|(zz<=-20)&(yy>-25))&(yy<-4)&(ax<21);schimba(m,BP,'piciorul peduncular '+c)
    A=acum();BZc=NR['substantia-alba-basalis-massa-alba-'+c];m=(A==BZc)&(zz<=-11)&(yy<-3)&(yy>-13)&(ax>5.5)&(ax<14)&((zz>=-17.5)|(zz>=-20.5)&(yy<-8))&(gm<100)&(gm>=24);schimba(m,BP,'capatul din fata al piciorului '+c);FATA[c]=m
# ce ramane din picior in afara corpului lui (foite peste uncus, cisterna, langa tractul optic)
from scipy.ndimage import binary_opening
bila=lambda r:(lambda g_:(g_**2).sum(0)<=r*r+.01)(np.mgrid[-r:r+1,-r:r+1,-r:r+1])
for c in 'sd':
    A=acum();BP=NR['basis-pedunculi-'+c];m=A==BP;l,_=label(binary_opening(m&(gm<125),bila(3)));c_=np.bincount(l.ravel());c_[0]=0;corp=edt(l!=c_.argmax(),sampling=.5)<=.8;ax=xx*(-1 if c=='s' else 1);m&=~corp&~FATA[c]&((yy>-9.5)|(ax>17.5)&(zz<-12)|(zz<-17)&(ax>14)&(gm>120));r1=cel_mai_aproape(m,np.setdiff1d(np.arange(1,len(ID)),np.r_[0,np.where(ALB)[0],MS,BP,etich('^(ventric|aqued|plexus|nervus|capsula|corona|substantia-nigra)')]),A,2.6);r2=cel_mai_aproape(m,np.setdiff1d(np.arange(1,len(ID)),np.r_[BP,etich('^(ventric|aqued|plexus|substantia-nigra)')]),A,2.6)
    schimba(m,np.where(gm<60,65535,np.where(gm>=125,r1,r2)),'foite rupte din picior '+c)
A=acum();m=np.isin(A,BZ)&(zz<-13)&(gm<60);schimba(m,65535,'substanta alba bazala peste cisterna')
# tesut cenusiu numit substanta alba bazala langa planseul ventriculului III si pe fata mediala a uncusului
A=acum();m=np.isin(A,BZ)&(zz<-12.5)&(gm>=np.where(abs(xx)<9,88,118));r=cel_mai_aproape(m,np.setdiff1d(np.arange(1,len(ID)),np.r_[0,np.where(ALB)[0],MS,etich('^(ventric|aqued|plexus|nervus|arteri|capsula|corona|substantia-nigra|basis-ped|dura)')]),A,3.);schimba(m,r,'cenusiu, nu alba bazala')
# hipotalamusul se opreste la planseul ventriculului III: nu trece peste lichid si nici peste chiasma
A=acum();HY=etich('^(hypothalamus-|area-hypothalamica|nucleus-(arcuatus|ventromedialis|tuberalis|dorsomedialis|periventricularis|preopticus|supraopticus).*)');m=np.isin(A,HY)&(zz<-15.5)&((gm<np.where(zz<-17.5,62,52))|(zz<-18.2)&(yy<.5)|(zz<-17.2)&(yy<-1.8));schimba(m,65535,'hipotalamus peste lichid')
A=acum();m=np.isin(A,HY)&(zz<-18.5)&(yy>2.5);schimba(m,NR['chiasma-opticum'],'hipotalamus peste chiasma')
# Bucati desprinse (6 vecini) din substanta alba profunda, mezencefal si picior: scoarta ramane scoarta, lichidul ramane fara eticheta
A=acum();PR=np.r_[etich('^(capsula-(interna|extrema|externa)|corona-radiata|substantia-alba-(insulae|basalis)|fasciculus-(uncinatus|longit|occip)|stratum-sag|tapetum|forceps|cingulum).*massa-alba'),MS,etich('^(basis-pedunculi|hypothalamus-regio)')];ind=np.zeros(L.shape,bool);x6=None
from scipy.ndimage import find_objects;ob=find_objects(A.astype(np.int32))
for n in PR:
    if n>len(ob) or ob[n-1] is None: continue
    l,nn=label(A[ob[n-1]]==n);c_=np.bincount(l.ravel());c_[0]=0
    if nn>1: mic=(c_<480)&(c_<.3*c_.max());mic[0]=False;ind[ob[n-1]]|=mic[l]
CEN=np.setdiff1d(np.arange(1,len(ID)),np.r_[0,np.where(ALB)[0],etich('^(ventric|aqued|plexus|cistern|arteri|vena|sinus|dura|nervus)'),MS]);r1=cel_mai_aproape(ind,CEN,A,2.6);r2=cel_mai_aproape(ind,np.setdiff1d(np.arange(1,len(ID)),etich('^(ventric|aqued|plexus)')),A,2.6)
t=ind&(gm<60);schimba(t,65535,'bucati: lichid');t=ind&(gm>=135)&(r1!=65535);schimba(t,r1,'bucati: scoarta sau nucleu');CAP=np.r_[etich('^(capsula-interna|corona-radiata).*massa-alba'),MS,etich('^(basis-pedunculi|hypothalamus-regio)')];t=ind&(gm>=60)&(gm<135)&np.isin(A,CAP);schimba(t,r2,'bucati: vecinul alb')
# zona incerta fara fante (zona.py): substanta alba din foaia inchisa ia numele ei
import trimesh,pickle
if os.path.exists(W+'out/rep_zzzzz_zona.pkl'):
    for (la,c),r in pickle.load(open(W+'out/rep_zzzzz_zona.pkl','rb')).items():
        c={'l':'s','r':'d'}[c];A=acum();m=np.zeros(L.shape,bool);tm=trimesh.Trimesh(ap(Ti,np.asarray(r['v'],float)),r['f']);lo,hi=tm.bounds
        for k_ in range(int((lo[2]-O[2])*2),int((hi[2]-O[2])*2)+2):
            q_=tm.section([0,0,1],[0,0,O[2]+k_*.5+1e-4])
            if q_ is None: continue
            from PIL import Image,ImageDraw
            im=Image.new('1',(X*4,Y*4));dr=ImageDraw.Draw(im)
            for e_ in q_.entities: dr.polygon([tuple(((w_[:2]-O[:2])*2*4+2).tolist()) for w_ in q_.vertices[e_.points]],fill=1)
            m[k_]=np.asarray(im)[2::4,2::4]
        schimba(m&(np.isin(A,BZ)|(A==MS)|(A==0)|ALB[A]),NR['zona-incerta-'+c],'zona incerta intreaga '+c)
# substanta perforata anterioara (perforata.py): fasia de tesut cenusiu de sub nuclei; dedesubtul ei, substanta innominata tine de substanta alba bazala, iar fata uncusului de vecinii ei
if os.path.exists(W+'out/perforata.npz'):
    _p=np.load(W+'out/perforata.npz');k=[int(round((_p['o'][a]-O[a])*2)) for a in(2,1,0)];sl=tuple(slice(a,a+n) for a,n in zip(k,_p['aps'].shape));pa,re_=np.zeros(L.shape,np.uint8),np.zeros(L.shape,np.uint8);pa[sl]=_p['aps'];re_[sl]=_p['rest'];st=np.broadcast_to(xx<0,L.shape)
    for i,c in enumerate('sd'): schimba(pa==i+1,NR['substantia-perforata-anterior-'+c],'substanta perforata anterioara '+c)
    A=acum();CX=etich('^(area-subcallosa|gyri-orbitales|sulcus-olfactorius)');q_=np.isin(A,CX);m=q_&(re_==1);schimba(m,np.where(st,NR['substantia-alba-basalis-massa-alba-s'],NR['substantia-alba-basalis-massa-alba-d']),'substanta innominata')
    A=acum();m=np.isin(A,CX)&(re_==2);r=cel_mai_aproape(m,etich('^(area-transitionis|nucle.*amygdal|corpus-amygdal|gyrus-parahippocampalis|area-amygdal|polus-temp|planum-polare)'),A,4.);schimba(m,r,'fata uncusului')
    A=acum();m=np.isin(A,CX)&(re_==3);schimba(m,65535,'cisterna si vase');m=np.isin(A,CX)&(re_>=4);schimba(m,np.where(re_==4,NR['sulcus-olfactorius-s'],NR['sulcus-circularis-insulae-pars-anterior-s']),'trigonul olfactiv')
# plexul si radacinile de pe marginea bulbului nu sunt bulb: foliile lobulilor IX si X isi iau numele, restul ramane fara nume
A=acum();m=(A==NR['medulla-oblongata'])&(abs(xx)>12)&(zz<-44);r=cel_mai_aproape(m,etich('^lobul.*cerebelli'),A,3.);schimba(m,np.where(gm>=112,r,65535),'marginea bulbului')
# bucata de sub operculul orbital stang, dincolo de santul lateral, este girus orbital, nu planum polare
A=acum();m=(A==NR['planum-polare-s'])&(xx>-37.2)&(yy>13)&(zz>-28);schimba(m,NR['gyri-orbitales-s'],'operculul orbital stang')
# resturi sub corpul calos si fornix: lichidul ramane fara nume
A=acum();m=(etich('^corpus-callosum-massa')[:,None,None,None]==A).any(0)&(abs(xx)<5)&(yy>-24)&(yy<-4)&(zz<17.5);r=cel_mai_aproape(m,etich('^fornix|^nucle.*thalam|^stria-med'),A,2.);schimba(m,np.where(gm<62,65535,r),'corp calos sub fornix')
# tesut fara nume inconjurat de structuri: gaurile din substanta alba si scoarta lipita dintre doua girusuri
A=acum();f=gf((A>0).astype(np.float32),2.2);m=(A==0)&(((f>.9)&(gm>=58))|((f>.62)&(gm>=112)));r=cel_mai_aproape(m,np.setdiff1d(np.arange(1,len(ID)),etich('^(ventric|aqued|plexus|arteri|vena|sinus|dura|nervus|cistern)')),A,1.6);m&=r!=65535;schimba(m,r,'tesut fara nume')
# substanta alba adanca este aproape la fel de inchisa ca lichidul: gaurile din mijlocul ei isi iau numele de la margini; la fel marginea piciorului peduncular
A=acum();f=gf((A>0).astype(np.float32),4.);BSP=np.r_[np.where(ALB)[0],etich('^(mesenceph|basis-ped|pons$|medulla-obl|pedunc|corpus-medull)')];r=cel_mai_aproape(A==0,np.arange(1,len(ID)),A,3.);m=(A==0)&(gm>=46)&(f>.72)&np.isin(r,BSP)&(edt(A==0,sampling=.5)<=3);schimba(m,r,'gauri in substanta alba')
for c in 'sd': A=acum();ax=xx*(-1 if c=='s' else 1);m=(A==0)&(GM>=34)&(ax>9)&(ax<20)&(yy>-28)&(yy<-14)&(zz>-20)&(zz<-9)&(gf((A>0).astype(np.float32),2.2)>.72);r=cel_mai_aproape(m,np.r_[NR['basis-pedunculi-'+c],etich('^(mesenceph|substantia-nigra)')],A,1.6);schimba(m&(r!=65535),r,'piciorul peduncular, gol '+c);A=acum();m=(A==0)&(gm>=72)&(ax>14)&(ax<24)&(yy>-28)&(yy<-19)&(zz>-13)&(zz<-9)&(edt(A!=NR['basis-pedunculi-'+c],sampling=.5)<1.8);schimba(m,NR['basis-pedunculi-'+c],'marginea piciorului peduncular '+c)
lame('lama din santuri, dupa umpleri')
# umplerile nu pun substanta alba acolo unde vecinii sunt mai ales scoarta: tesutul luminos este scoarta, restul ramane fara nume
A=acum();pus=(L==0)&(A>0)&ALB[A];f=gf(ALB[A].astype(np.float32),1.6)/np.maximum(gf((A>0).astype(np.float32),1.6),1e-3);q_=pus&(f<.72);m=q_&(GM>=105);r=cel_mai_aproape(q_,SCO,A,3.);m&=r!=65535;schimba(m,r,'umplere langa scoarta');schimba(q_&~m&(f<.55),65535,'umplere in lichid')
# numele de scoarta ale celeilalte emisfere, dincolo de linia mediana
A=acum()
for c,s_ in(('s',1),('d',-1)): nec=etich(r'^(gyr|sulc|lobulus-par|cuneus|precun|polus|planum|area-subc|isthmus).*-'+c+'$');m=np.isin(A,nec)&(xx*s_>3);bun=np.setdiff1d(np.r_[SCO,etich('^nucle|^substantia-perf')],etich('-'+c+'$'));r=cel_mai_aproape(m,bun,A,4.);schimba(m,r,'scoarta de partea cealalta '+c)
# stratul de jos al insulei stangi, spre limen
A=acum();m=(A==0)&(GM>=95)&(xx>-42)&(xx<-20)&(yy>0)&(yy<18)&(zz>-28)&(zz<-13);r=cel_mai_aproape(m,etich('^(gyri-breves-insulae|sulcus-circularis-insulae|gyri-orbitales|planum-polare|limen).*-s$'),A,3.5);schimba(m&(r!=65535),r,'insula stanga, jos')
# corpul nucleului caudat: tesutul la fel de luminos, lipit de el
for c in 'sd': A=acum();K=NR['nucleus-caudatus-'+c];m=ALB[A]&(GM>=168)&(edt(A!=K,sampling=.5)<=2.2)&(yy<8)&(zz>8);schimba(m,K,'corpul caudatului '+c)
# varful de jos si din fata al striatului: tesutul la fel de luminos, lipit de caudat, accumbens sau putamen, nu este substanta alba
for c in 'sd':
    A=acum();ST=etich('^(nucleus-caudatus|nucleus-accumbens|putamen)-'+c);CR=np.r_[LOB,NR['capsula-interna-crus-anterius-massa-alba-'+c]*np.ones(1,int)];ax=xx*(-1 if c=='s' else 1);m=np.isin(A,CR)&(GM>=122)&(yy>8)&(yy<27)&(zz>-15)&(zz<-4)&(ax>3)&(ax<27);r=cel_mai_aproape(m,ST,A,4.5);schimba(m&(r!=65535)&(edt(~np.isin(A,SCO),sampling=.5)>1.),r,'striatul din fata '+c)
# marginea luminoasa a putamenului, amigdalei si subiculului, cu nume de substanta alba: conteaza doar daca nucleul este mai aproape decat scoarta
_R=np.load(W+'out/pliuri_rk.npz')['R'];A=acum();NEG=np.r_[SCO,etich('^(putamen|claustrum|nucleus-amyg|area-trans|cornu-amm|gyrus-dent)')];ADC=etich('^(putamen|nucleus-amyg|area-trans|cornu-amm|subicul|presub)');m=np.isin(A,LOB)&(GM>=138)&(edt(~np.isin(A,etich('^ventric')),sampling=.5)>4);r=cel_mai_aproape(m,NEG,A,3.);m&=np.isin(r,ADC)&((_R>35)|~np.isin(r,etich('^(cornu-amm|subicul|presub)')));m&=~((abs(xx)<24)&(zz<-21)&(yy>-5));schimba(m,r,'marginea luminoasa a nucleilor')
# goluri mici inchise complet in trunchi si diencefal (fara scoarta, ventricul sau vase in jur): numele vecinului
def goluri():
    global A
    A=acum();h_=lambda c_:gf(np.isin(A,c_).astype(np.float32),1.6);tot=np.maximum(gf((A>0).astype(np.float32),1.6),1e-3);m=(A==0)&(tot>.8)&(GM>=36)&(abs(xx)<22)&(yy>-45)&(yy<6)&(zz>-40)&(zz<12)&((h_(SCO)+h_(CB)+h_(etich('^(ventric|aqued|plexus|arteri|vena|sinus|fimbria|hippoc|gyrus-dent)')))/tot<.12);r=cel_mai_aproape(m,np.setdiff1d(np.arange(1,len(ID)),etich('^(ventric|aqued|plexus|arteri|vena|sinus|dura|nervus|cistern|tractus-opt|chiasma)')),A,2.);schimba(m&(r!=65535),r,'goluri inchise in trunchi')
goluri()
# pe planul median, tesutul numit substanta alba a lobilor este scoarta circumvolutiunilor care se ating sau marginea corpului calos; ramane doar miezul alb vazut pe scanare
A=acum();m=np.isin(A,LOB)&(abs(xx)<=1.5);p=np.argwhere(m);w=np.zeros(L.shape,np.float32);w[m]=mc(_wm,((p*.5+O[::-1]-_O4[::-1])/.4).T,order=1);r=cel_mai_aproape(m,SCO,A,3.);r2=cel_mai_aproape(m,etich('^corpus-callosum'),A,3.);m&=(GM>=105)|(r2!=65535)|(w<.4);schimba(m,np.where((GM>=105)&(r!=65535),r,np.where(GM>=50,r2,65535)),'alba de lob pe linia mediana')
# faramiturile lasate de corectari (sub 5 mm3, desprinse) iau numele din jurul lor
for _ in range(2):
    A=acum();sch=(nou>0)&(vechi==L);n2=np.zeros(L.shape,np.uint16);m=np.zeros(L.shape,bool);ob=find_objects(A.astype(np.int32));PLX=etich('^(ventric|aqued|plexus)')
    for n in np.unique(A[sch]):
        if n==0: continue
        sl=tuple(slice(max(a.start-1,0),a.stop+1) for a in ob[n-1]);l,nn=label(A[sl]==n,x26);c_=np.bincount(l.ravel());c_[0]=0
        if nn<2: continue
        cs=np.bincount(l.ravel(),weights=sch[sl].ravel())
        for j in np.where((c_>0)&(c_<40)&(cs>.4*c_)&(c_<.3*c_.max()))[0]:
            o_=find_objects((l==j).astype(np.int8))[0];s2=tuple(slice(max(a.start-1,0),a.stop+1) for a in o_);q_=l[s2]==j;h=A[sl][s2][dil(q_,x26)&~q_];h=h[~np.isin(h,PLX)&(h!=n)]
            if gm[sl][s2][q_].mean()>62: h=h[h>0]
            if len(h): u,z_=np.unique(h,return_counts=True);n2[sl][s2][q_]=u[z_.argmax()] or 65535;m[sl][s2][q_]=True
    schimba(m,n2,'faramituri')
goluri()
# bucati luminoase de scoarta ramase fara nume (polul temporal, planul median): numele scoartei pe care stau
A=acum();m=(A==0)&(GM>=112);l,nn=label(m);ob=find_objects(l);c_=np.bincount(l.ravel());c_[0]=0;sc=np.isin(A,SCO);al=(A>0)&~sc;ia=np.zeros(nn+1,bool)
for j in np.where(c_>=8)[0]:
    sl=tuple(slice(max(a.start-1,0),a.stop+1) for a in ob[j-1]);q_=l[sl]==j;h=dil(q_)&~q_;n_=h.sum();ia[j]=sc[sl][h].sum()>=.25*n_ and al[sl][h].sum()<.1*n_
m=ia[l];r=cel_mai_aproape(m,SCO,A,5.);schimba(m&(r!=65535),r,'scoarta fara nume')
# marginile din margini.py raman scoarta, si daca intre timp o bucata a lor a trecut la insula sau la amigdala
A=acum();m=np.load(W+'out/margini.npz')['m']&~np.isin(A,SCO)&(A>0);r=cel_mai_aproape(m,SCO,A,6.);m&=r!=65535;schimba(m,r,'marginea substantei albe, a doua oara');LAMA[m]=2
# substanta alba de lob ramasa in vasele dintre maluri: bucati desprinse de restul substantei albe, iar langa linia mediana (sub 2,6 mm) bucati fara legatura laterala cu lobul lor
A=acum();FI=ALB|np.isin(np.arange(len(ID)),etich('^(corpus-callosum|fornix|stria|fimbria)'));l,nn=label(FI[A],x26);c_=np.bincount(l.ravel());m=np.isin(A,LOB)&(c_[l]<400);a=np.isin(A,LOB);l,nn=label(a&(abs(xx)<2.6));lat=np.zeros(nn+1)
for s_ in(-1,1): k=int(round((2.5*s_-O[0])*2));lat+=np.bincount((l[:,:,k]*a[:,:,k+s_]).ravel(),minlength=nn+1)
m|=(l>0)&(lat[l]==0);r=cel_mai_aproape(m,SCO,A,4.);schimba(m,np.where((GM>=LIM)&(r!=65535),r,65535),'alba de lob ratacita');LAMA[m]=1
# numele scoartei din volum se compara cu piesele 3D: un voxel aflat cu peste 1 mm mai departe de piesa lui decat de alta ia numele acesteia, apoi hotarele schimbate se netezesc
import os;os.environ['ATLAS']=D
from citire import ia
from scipy.spatial import cKDTree as KD
PCE={i:ap(Ti,np.asarray(P,float)) for i in SCO if S[i-1]['g'].startswith('cx') and 'totus' not in ID[i] for P in [ia(S[i-1])[0]] if P is not None and len(P)};_K=KD(np.concatenate(list(PCE.values())));_I=np.concatenate([np.full(len(v),i) for i,v in PCE.items()]);TR={i:KD(v) for i,v in PCE.items()}
def piese(nume):
    A=acum();TT=(xx>-61)&(xx<-39)&(yy>-34)&(yy<-10)&(zz>-6)&(zz<10);fund=np.isin(A,LOB)&(g5>92)&TT&(xx<-41)&(edt(~np.isin(A,SCO),sampling=.5)<4) # santul temporal transvers stang: petice, iar fundul lui era numit substanta alba
    m=np.isin(A,list(PCE))|fund;p=np.argwhere(m);x=p[:,::-1]*.5+O;l_=A[m];d,j=_K.query(x,workers=4);nr=_I[j];dl=np.full(len(p),99.)
    for i in np.unique(l_[nr!=l_]):
        if i in TR: k=(nr!=l_)&(l_==i);dl[k]=TR[i].query(x[k],workers=4)[0]
    ex=np.where(nr!=l_,dl-d,0);sc_=(ex>np.where(np.broadcast_to(TT,L.shape)[m],.2,1.))&(d<4.5)&((dl<99)|(d<3.2));M=np.zeros(L.shape,bool);M[tuple(p[sc_].T)]=True;R=np.zeros(L.shape,np.uint16);R[m]=nr;schimba(M,R,nume);LAMA[M]=3
    dep=np.zeros(L.shape,bool);dep[tuple(p[(d>=4.5)&(ex>3)].T)]=True;r=cel_mai_aproape(dep,np.setdiff1d(np.arange(1,len(ID)),np.r_[SCO,etich('^(ventric|aqued|plexus|arteri|vena|sinus)')]),A,3.);schimba(dep&(r!=65535),r,nume+': departe de scoarta');LAMA[dep]=3
    A=acum();Zn=dil(M,x26,iterations=2)&np.isin(A,list(PCE));l,nn=label(dil(Zn,x26));F=A.copy()
    for j_,o_ in enumerate(find_objects(l)):
        sl=tuple(slice(max(a.start-4,0),a.stop+4) for a in o_);B=A[sl];z_=Zn[sl]&(l[sl]==j_+1)
        if not z_.any(): continue
        c=np.setdiff1d(np.unique(B[dil(z_,x26,iterations=2)]),[0]);c=[i for i in c if i in PCE];V_=np.stack([gf((B==i).astype(np.float32),1.6) for i in c]);F[sl][z_]=np.array(c)[V_.argmax(0)][z_]
    m=F!=A;schimba(m,F,nume+': hotar netezit');LAMA[m]=3
piese('numele piesei 3D')
[print(f'{a:46s} {b_:8.1f} mm3') for a,b_ in gata]
np.savez_compressed(W+'out/corectii.npz',nou=nou,vechi=vechi);print(gata[-1]);np.save('/tmp/f/L1.npy',acum());np.savez_compressed(W+'out/lama.npz',m=LAMA)
import shutil
for n_ in('corectii','lama'): shutil.copy(W+f'out/{n_}.npz',W+f'out/{n_}_fin.npz') # de aici continua retusuri.py
