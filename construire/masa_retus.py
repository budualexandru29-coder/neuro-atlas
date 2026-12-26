# Retusuri ale hartii substantei albe (out/masa.npz) dupa a patra verificare; harta dinainte ramane in out/masa_v3.npz.
#  - segmentul retrolentiform stang incepe in spatele nucleului lentiform (y -16,5), ca in dreapta; ce este sub putamen tine de lobul temporal
#  - substanta alba din operculul orbital stang tine de lobul frontal, nu de insula
#  - banda de sub putamen si accumbens nu este bratul anterior al capsulei interne: aceasta sta intre caudat si lentiform; banda trece la lobul frontal
#  - limba de deasupra ventriculului lateral drept, inaintea santului central, tine de coroana radiata, ca in stanga
#  - lamele dintre malurile santurilor inchise (acolo unde se ating doua fete piale) ies din harta: nu sunt substanta alba, dupa masca citita pe scanare
#  - la fel scoarta din pliurile stranse, gasita cu prag local (pliuri.py)
#  - substanta innominata (perforata.py) intra in substanta alba bazala, iar substanta perforata anterioara iese din harta
import sys,os,json,shutil;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *
if not os.path.exists(W+'out/masa_v3.npz'): shutil.copy(W+'out/masa.npz',W+'out/masa_v3.npz')
z=dict(np.load(W+'out/masa_v3.npz'));L=z['L'];q=json.load(open(W+'site/data/irm.json'));O=np.array(q['org'],float);Z_,Y_,X_=L.shape;NR={s['id']:i+1 for i,s in enumerate(json.load(open(W+'site/data/atlas.json'))['structuri'])};A=lambda n:NR[n+'-massa-alba-s']
xx=(O[0]+.5*np.arange(X_))[None,None];yy=(O[1]+.5*np.arange(Y_))[None,:,None];zz=(O[2]+.5*np.arange(Z_))[:,None,None]
def pune(m,n,nume): L[m]=n;print(nume,m.sum()/8,'mm3')
pune((L==A('capsula-interna-pars-retrolentiformis'))&(yy>-16.5)&(zz<-4),A('substantia-alba-lobi-temporalis'),'retrolentiform -> temporal')
pune((L==A('substantia-alba-insulae'))&(yy>14)&(zz<-16)&(xx<-27)&(xx>-39),A('substantia-alba-lobi-frontalis'),'operculul orbital -> frontal')
p=np.load(W+'out/perforata.npz');k=[int(round((p['o'][a]-O[a])*2)) for a in(2,1,0)];sl=tuple(slice(a,a+n) for a,n in zip(k,p['aps'].shape));M=np.zeros(L.shape,np.uint8);M[sl]=p['rest'];pune((M==1)&(xx<0),NR['substantia-alba-basalis-massa-alba-s'],'innominata s');pune((M==1)&(xx>0),NR['substantia-alba-basalis-massa-alba-d'],'innominata d');M[:]=0;M[sl]=p['aps'];pune((M>0)&(L>0),0,'substanta perforata')
from scipy.ndimage import label
l,n=label(L==NR['tapetum-massa-alba-d'],np.ones((3,3,3)));c=np.bincount(l.ravel());c[0]=0;pune((l>0)&(l!=c.argmax()),NR['substantia-alba-lobi-temporalis-massa-alba-d'],'firul desprins al tapetumului drept, inaintea cornului temporal -> temporal')
from scipy.ndimage import gaussian_filter as gf
import gzip
b=np.frombuffer(gzip.decompress(open('/home/user/neuro-atlas/data/etichete.bin','rb').read()),np.uint8);N=L.size;V=(b[:N].astype(np.uint16)|b[N:].astype(np.uint16)<<8).reshape(L.shape);IDS=['']+[s['id'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']]
for c in 'sd':
    K=NR['capsula-interna-crus-anterius-massa-alba-'+c];ca=L==K;st=np.isin(V,[i for i,k in enumerate(IDS) if re.match('putamen|nucleus-accumbens|nucleus-caudatus|globus',k) and k.endswith('-'+c)]);sus,jos=np.zeros(ca.shape,bool),np.zeros(ca.shape,bool)
    for k in range(1,21): sus[:-k]|=st[k:];jos[k:]|=st[:-k]
    zb=np.where(st.any((0,2)),O[2]+.5*st.any(2).argmax(0),-7.)[None,:,None];m=ca&(((zz<-5)&sus&~jos)|(zz<np.minimum(zb+1,-7.)))&(yy>5);f=gf(m.astype(np.float32),1.5)/np.maximum(gf(ca.astype(np.float32),1.5),1e-3);pune(ca&(f>.5)&(zz<-3),NR['substantia-alba-lobi-frontalis-massa-alba-'+c],'sub putamen -> frontal '+c)
m=(L==NR['substantia-alba-lobi-parietalis-massa-alba-d'])&(yy>-20)&(xx>10)&(xx<32)&(zz>18)&(zz<42);pune(m,NR['corona-radiata-superior-massa-alba-d'],'deasupra ventriculului drept -> coroana radiata')
from scipy.ndimage import map_coordinates as mc
_C=np.load(W+'ex/crop.npy');_O4=np.load(W+'ex/A400.npy')[:3,3]+.4*_C[::-1,0];_wm=np.load(W+'ex/wm.npy').astype(np.float32);LOB=[NR[k] for k in NR if k.startswith(('substantia-alba-lobi','substantia-alba-insulae'))];SCO=[NR[k] for k in NR if re.match('gyr|sulc|lobulus-par|cuneus|precun|polus|planum|area-subc|incis|operc',k)]
a=np.isin(L,LOB);p=np.argwhere(a);w=np.zeros(L.shape,np.float32);w[a]=mc(_wm,((p*.5+O[::-1]-_O4[::-1])/.4).T,order=1);f=gf((((L>0)&~a)|(a&(w>.4))).astype(np.float32),1.4);fr=f/(f+gf((np.isin(V,SCO)&~(L>0)).astype(np.float32),1.4)+1e-3);from santuri import lama;pune(lama(a&(w<.25)&(fr<.6)),0,'lama din santuri')
pune(np.load(W+'out/pliuri.npz')['m']&np.isin(L,LOB),0,'scoarta din pliurile stranse (pliuri.py)')
pune(np.load(W+'out/margini.npz')['m']&np.isin(L,LOB),0,'marginea prea groasa (margini.py)')
if os.path.exists(W+'out/retus_alb.npz'): q_=np.load(W+'out/retus_alb.npz')['n'];pune((q_>0)&(L==0),q_[(q_>0)&(L==0)],'substanta alba taiata prea mult (retusuri.py)');m=np.isin(q_,[NR[k] for k in NR if k.startswith('corpus-callosum-massa')])&np.isin(L,LOB);pune(m,q_[m],'corpul calos sub santul lui (retusuri.py)')
np.savez_compressed(W+'out/masa.npz',**z)
