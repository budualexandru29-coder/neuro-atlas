# Scoarta din pliurile stranse, fara lichid vizibil intre maluri, ramasa cu nume de substanta alba. Partea laterala a creierului este mai inchisa in scanare, de aceea pragul dintre
# scoarta si substanta alba se citeste local: jumatatea dintre luminozitatea medie a celor doua, pe o raza de circa 10 mm.
# Foloseste volumul de nume publicat (0,5 mm) -> out/pliuri.npz (m: voxelii care sunt scoarta; ALBL, SCOL: luminozitatile locale), citit de masa_retus.py si etichete_fin.py      python3 pliuri.py [volum.npy]
import sys;sys.path.insert(0,'/home/user/w/scripts');VOL=sys.argv[1] if len(sys.argv)>1 else '/tmp/acord_vol.npy';sys.argv=['x','proba']
from common import *
import json
from scipy.ndimage import gaussian_filter as gf,label,distance_transform_edt as edt,find_objects,binary_dilation as dil
ID=['']+[s['id'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']];O=np.array([-72,-107.5,-69]);L=np.load(VOL);GM=gf(np.load(W+'ex/g5.npy').astype(np.float32),.8);E_=lambda r:np.array([bool(re.search(r,k)) for k in ID])[L]
SCO=E_(r'^(gyr|sulc|lobulus-par|cuneus|precun|polus|planum|area-subc|incis|operc|isthmus|limen)');LOB=E_('^substantia-alba-(lobi|insulae)');ALB=E_('massa-alba|^substantia-alba');VEN=E_('^ventric');cor=np.zeros(L.shape,bool)
def loc(m):
    a=gf(np.where(m,GM,0).astype(np.float32),9,truncate=3);b=gf(m.astype(np.float32),9,truncate=3);return a/np.maximum(b,1e-4),b
for it in range(5): # media substantei albe se reface fara voxelii gasiti
    mw,bw=loc(ALB&~cor);mc_,bc=loc((SCO|cor)&(GM>55));t=(GM-mw)/np.maximum(mc_-mw,12);cor=LOB&(t>.47)&(bw>.02)&(bc>.02);print(it,cor.sum()/8)
# Miezul alb din varful unor giri (mai ales precentral) este mai deschis decat in profunzime, dar ramane mai inchis decat panglica de scoarta din jurul lui: K, contrastul cu vecinatatea, este negativ acolo
# si pozitiv in scoarta pliata, inconjurata de substanta alba. R: unde sta voxelul intre substanta alba (0) si panglica de scoarta alaturata (1).
g_=(GM/100)**5*SCO;ref=gf((g_*GM).astype(np.float32),6,truncate=2.5)/np.maximum(gf(g_.astype(np.float32),6,truncate=2.5),1e-4);tis=(L>0)&(GM>45);R=(GM-mw)/np.maximum(ref-mw,12)
K=(GM-gf(np.where(tis,GM,0).astype(np.float32),4,truncate=2.5)/np.maximum(gf(tis.astype(np.float32),4,truncate=2.5),1e-3))/np.maximum(ref-mw,12);np.savez_compressed(W+'out/pliuri_rk.npz',R=np.clip(R*50,-127,127).astype(np.int8),K=np.clip(K*100,-127,127).astype(np.int8),H=edt(~E_(r'^(ventriculus-lat|cornu-|plexus|hippocampus|subiculum|presubiculum|fimbria)'),sampling=.5)<=.8)
dv=edt(~VEN,sampling=.5);m=np.zeros(L.shape,bool)
def alege(B,prag): # bucatile lui B care sunt scoarta pliata
    d=edt(B,sampling=.5);l,n=label(B);c=np.bincount(l.ravel());c[0]=0;ob=find_objects(l)
    for k in np.where(c>=24)[0]:
        a=tuple(slice(max(x.start-1,0),x.stop+1) for x in ob[k-1]);q=l[a]==k;h=dil(q)&~q;kk=np.median(K[a][q])
        if d[a][q].max()<.8 or np.median(dv[a][q])<5 or SCO[a][h].mean()<.2 or kk<prag: continue
        m[a]|=q;print(round(c[k]/8),'mm3 la',((np.argwhere(q).mean(0)+[x.start for x in a])[::-1]/2+O).round(),'adancime',d[a][q].max().round(1),'contrast',kk.round(2))
alege(cor,0.);alege(cor&~m&(K>0),.02)
print('scoarta cu nume de substanta alba',m.sum()/8,'mm3');np.savez_compressed(W+'out/pliuri.npz',m=m,ALBL=mw[::2,::2,::2].astype(np.float16),SCOL=mc_[::2,::2,::2].astype(np.float16))
