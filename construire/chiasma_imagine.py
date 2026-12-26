# Chiasma si tracturile optice erau taiate din imaginea sectiunilor (masca creierului se oprea la hipotalamus). Se redeseneaza planurile care le contin, cu masca largita cu forma lor -> site/data/sectiuni/*.webp
import sys;sys.path.insert(0,'/home/user/w/scripts')
import os,time;import hd_scrie as hs;from hd_im import *
import cv2,pickle
from PIL import Image
from scipy.ndimage import distance_transform_edt as edt
from multiprocessing import Pool
W='/home/user/w/';OUT=os.environ.get('IES',W+'site/data/sectiuni/')
import json
S=json.load(open(W+'site/data/atlas.json'))['structuri'];K_=[i+1 for i,s in enumerate(S) if s['id'].startswith(('chiasma-opt','tractus-opticus'))]
L2=np.load('/tmp/tr/L3.npy');M2=np.isin(L2,K_);L5v=hs.L5
class Larg: # volumul mastii, cu chiasma adaugata
    shape=L5v.shape;dtype=L5v.dtype
    def __getitem__(s,k): a=np.asarray(L5v[k]).copy();a[M2[k]&(a==0)]=1;return a
def una(t):
    hs.L5=Larg() if not t[2] else L5v;g,_,_=hs.imagine(t[0],t[1]);im=Image.fromarray(g[::-1]).convert('RGB')
    if t[2]: return g[::-1]
    im.save(f'{OUT}{t[0]}{t[1]}.webp',quality=60,method=4);return 1
if __name__=='__main__':
    t0=time.time();z,y,x=np.nonzero(M2);J=[]
    for i,(ax,c) in enumerate((('x',x),('y',y),('z',z))): lo,hi=c.min()*.5+O5[i],c.max()*.5+O5[i];J+=[(ax,v,0) for v in range(int(np.ceil(lo)),int(np.floor(hi))+1)]
    if 'proba' in sys.argv: J=[('y',5,0),('x',0,0)]
    print(len(J),'planuri')
    with Pool(3) as p: p.map(una,J,chunksize=2)
    print(round(time.time()-t0))
