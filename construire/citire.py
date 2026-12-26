import json,gzip,numpy as np,sys
import os
D=os.environ.get('ATLAS','/home/user/w/site/data/') # ATLAS = alt set de date, de pilda cel dinaintea unei corecturi
S=json.load(open(D+'atlas.json'))['structuri'];_B={}
def u16(B,o,k): a=np.frombuffer(B,np.uint8,2*k,o).astype(np.uint32);return a[:k]|a[k:]<<8
def u32(B,o,k): a=np.frombuffer(B,np.uint8,4*k,o).astype(np.int64);v=a[:k]|a[k:2*k]<<8|a[2*k:3*k]<<16|a[3*k:]<<24;return np.where(v>=2**31,v-2**32,v)
def ia(s,extra=False):
    f=s['f']
    if f not in _B: _B[f]=gzip.decompress(open(D+f+'.bin','rb').read())
    B=_B[f];o=s['o'];n=s['nv']
    if s.get('ln'): return None
    P=np.empty((n,3))
    for c in range(3):
        a=u16(B,o,n).astype(np.int64);o+=2*n;x=np.cumsum((a>>1)^-(a&1))&65535;P[:,c]=(x+s['q'][c])*s.get('h',.003) if 'q' in s else s['b'][c]+x/65535*s['b'][3+c]
    if s.get('nn'): o+=3*n
    li=None
    if s.get('ao'): li=np.cumsum(np.frombuffer(B,np.uint8,n,o))&1;o+=n
    t=s['nt'];r,w=(u32,4) if s.get('w') else (u16,2);q=[r(B,o+i*w*t,t).astype(np.int64) for i in range(3)]
    if w==2: q=[np.where(x>32767,x-65536,x) if i==0 else x for i,x in enumerate(q)]
    a=np.cumsum(q[0]);return (P,np.c_[a,a+q[1],a+q[2]])+((li,) if extra else ())
