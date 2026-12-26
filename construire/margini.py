# Marginea prea groasa a substantei albe: scoarta luminoasa, in continuarea panglicii, ramasa cu nume de substanta alba (stratul profund al cortexului entorinal, varfuri de giri).
# R (0 substanta alba, 1 scoarta alaturata) si K vin din pliuri.py; volumul de nume de 0,5 mm -> out/margini.npz (m), citit de masa_retus.py si etichete_fin.py      python3 margini.py [volum.npy]
import sys;VOL=sys.argv[1] if len(sys.argv)>1 else '/tmp/acord_vol.npy'
import numpy as np,json,re
from scipy.ndimage import label,find_objects,distance_transform_edt as edt,binary_dilation as dil,gaussian_filter as gf
W='/home/user/w/';ID=['']+[s['id'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']];V=np.load(VOL);z=np.load(W+'out/pliuri_rk.npz');R,K=z['R'].astype(np.float32)/50,z['K'].astype(np.float32)/100;O=np.array([-72,-107.5,-69])
E_=lambda r:np.array([bool(re.search(r,k)) for k in ID])[V];LOB=E_('^substantia-alba-(lobi|insulae)');SCO=E_(r'^(gyr(?!us-dent)|sulc|lobulus-par|cuneus|precun|polus|planum|incis|operc|isthmus|limen)');dv=edt(~E_('^ventric'),sampling=.5);nz=V.shape
xx=(O[0]+.5*np.arange(nz[2]))[None,None];yy=(O[1]+.5*np.arange(nz[1]))[None,:,None];zz=(O[2]+.5*np.arange(nz[0]))[:,None,None];m=np.zeros(nz,bool)
b=LOB&(R>.62)&(K>-.02)&(dv>4);l,n=label(b);c=np.bincount(l.ravel());c[0]=0
for k,o in enumerate(find_objects(l),1):
    if c[k]<20: continue
    a=tuple(slice(max(x.start-1,0),x.stop+1) for x in o);q=l[a]==k
    if edt(q,sampling=.5).max()<.7 or np.median(K[a][q])>=.1 or SCO[a][dil(q)&~q].mean()<.25: continue
    m[a]|=q;print(c[k]/8,'mm3 la',((np.argwhere(q).mean(0)+[x.start for x in a])[::-1]/2+O).round(1))
for p,r_ in(((-60,-19,-7),.6),((-26,10,63),.5)): m|=LOB&(R>r_)&((xx-p[0])**2+(yy-p[1])**2+(zz-p[2])**2<3.6**2)
# cortexul entorinal: lamina dissecans, un strat mai inchis intre doua straturi de celule, nu este substanta alba
for s_ in(-1,1): ax=xx*s_;cut=LOB&(ax>15)&(ax<24)&(yy>-8)&(yy<8)&(zz>-36)&(zz<-21);e=cut&((R>.5)|(R>.3)&(ax<(21.2 if s_>0 else 18.5)));m|=e;print('entorinal',s_,e.sum()/8)
z_=dil(m,iterations=2)&(LOB)&((gf(m.astype(np.float32),1.)>.5)|m&(gf((m|SCO).astype(np.float32),1.)>.45));m=z_;print('margini',m.sum()/8,'mm3');np.savez_compressed(W+'out/margini.npz',m=m)
