# Marginea de sus a fetei mediane (out/med2_<x>.npz): masca se opreste la marginea de sus a corpului calos; inainte urca in doua cocoase in cisterna pericaloasa, peste girul cingular.
# Masca dinainte ramane in out/med2_v0_<x>.npz. Corpul calos se citeste din numele sectiunilor (data/etichete.bin).      python3 median2_margine.py
import gzip,json,numpy as np
from scipy.ndimage import gaussian_filter as gf,map_coordinates as mc,distance_transform_edt as dt
W='/home/user/w/';D=W+'site/data/';q=json.load(open(D+'irm.json'));X,Y,Z=q['dim'];O=np.array(q['org'],float);N=X*Y*Z;b=np.frombuffer(gzip.decompress(open(D+'etichete.bin','rb').read()),np.uint8);L=(b[:N].astype(np.uint16)|b[N:].astype(np.uint16)<<8).reshape(Z,Y,X)
CC=[i+1 for i,s in enumerate(json.load(open(D+'atlas.json'))['structuri']) if s['id'].startswith('corpus-callosum')];C=gf(np.isin(L,CC).astype(np.float32),(.9,.9,1.2))
for x in 'sd':
    z=dict(np.load(W+f'out/med2_v0_{x}.npz'));m=z['m'];H,K=m.shape;zz=-36+.2*np.arange(H);yy=-76+.2*np.arange(K);g=np.stack(np.meshgrid((zz-O[2])*2,(yy-O[1])*2,indexing='ij'));c=mc(C,[g[0],g[1],np.full(m.shape,(float(z['p'])-O[0])*2)],order=1)>.5
    sus=~c&~(np.cumsum(c[::-1],0)[::-1]>0);d=dt(~c)*.2;zona=sus&(zz[:,None]>4)&(d<9)&(np.arange(K)[None]>=np.flatnonzero(c.any(0))[0]+10)&(np.arange(K)[None]<=np.flatnonzero(c.any(0))[-1]+20) # deasupra corpului calos, pe toata lungimea lui
    n=np.where(zona,np.minimum(m,.15-d),m).astype(m.dtype);n=np.where(zona|(dt(~zona)*.2<.8),np.minimum(m,np.maximum(gf(n,1.5),-2)),m).astype(m.dtype);print(x,'pixeli scosi',int(((m>0)&(n<=0)).sum()),'mm2',round(((m>0)&(n<=0)).sum()*.04,1));z['m']=n;np.savez(W+f'out/med2_{x}.npz',**z)
