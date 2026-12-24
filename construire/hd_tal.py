# Adauga talamusul, hipocampul si amigdala intregi in hartile de etichete: umple golurile dintre partile lor (sectiunile fine si volumul de 0,5 mm). Se ruleaza dupa pack.py, hd_scrie.py si vols2.py
import sys;sys.path.insert(0,'/home/user/w/scripts')
from hd_scrie import taietura
from common import *
import json,gzip,glob
from PIL import Image
from multiprocessing import Pool
D=W+'site/data/';S=json.load(open(D+'atlas.json'))['structuri'];NR={s['id']:i+1 for i,s in enumerate(S)}
TAL=[(NR[r['la'].lower().replace(' ','-')+'-'+('s' if r['side']=='l' else 'd')],ap(Ti,r['v']).astype(np.float32),np.asarray(r['f'],np.int32)) for r in pickle.load(open(W+'out/b_tal.pkl','rb'))]
LIB=np.array([0]+[NR['substantia-alba-hemispherii-cerebri-'+c] for c in 'sd']+[NR[s['id']] for s in S if s['g'] in('cxt','cxl')]);CUT=[(-72,72),(-108,77),(-70,83)];AX=dict(x=(1,2),y=(0,2),z=(0,1))
def una(t):
    ax,v=t;i='xyz'.index(ax);a,b=AX[ax]
    if not any(P[:,i].min()<=v<=P[:,i].max() for _,P,_ in TAL): return 0
    n=f'{D}sectiuni/{ax}{v}.bin';B=np.frombuffer(gzip.decompress(open(n,'rb').read()),np.uint8);w,h,k=B[:6].view('<u2');pal=B[6:6+2*k].view('<u2');x=np.bitwise_xor.accumulate(B[6+2*k:].reshape(h,w),0);l=pal[x].astype(np.uint16)[::-1].copy()
    g=np.asarray(Image.open(n[:-3]+'webp').convert('L').resize((w,h),Image.BOX))[::-1];c=0
    for nr,P,F in TAL:
        l[l==nr]=0;m=taietura(P,F,i,a,b,v,w,h,CUT[a][0],CUT[b][1]-.2*(h-1),.2)
        if m is None: continue
        m=m&np.isin(l,LIB)&(g>40);l[m]=nr;c+=int(m.sum())
    l=l[::-1];u,x=np.unique(l,return_inverse=True);assert len(u)<257;x=x.reshape(l.shape).astype(np.uint8);x[1:]^=x[:-1].copy()
    open(n,'wb').write(gzip.compress(np.array([w,h,len(u)],'<u2').tobytes()+u.astype('<u2').tobytes()+x.tobytes(),9,mtime=0));return c
if __name__=='__main__':
    J=[(ax,v) for ax,(lo,hi) in dict(x=(-71,71),y=(-107,76),z=(-70,82)).items() for v in range(lo,hi+1)]
    with Pool(4) as p: r=p.map(una,J,chunksize=4)
    print('sectiuni atinse',sum(q>0 for q in r),'pixeli',sum(r))
    j=json.load(open(D+'irm.json'));X,Y,Z=j['dim'];b=np.frombuffer(gzip.decompress(open(D+'etichete.bin','rb').read()),np.uint8);N=X*Y*Z;L=(b[:N].astype(np.uint16)|b[N:].astype(np.uint16)<<8).reshape(Z,Y,X);c=0
    for nr,P,F in TAL:
        L[L==nr]=0
        for k in range(Z):
            z=j['org'][2]+.5*k
            if P[:,2].min()<=z<=P[:,2].max() and (m:=taietura(P,F,2,0,1,z,X,Y,j['org'][0],j['org'][1],.5)) is not None: m=m&np.isin(L[k],LIB);L[k][m]=nr;c+=int(m.sum())
    q=L.ravel();open(D+'etichete.bin','wb').write(gzip.compress((q&255).astype(np.uint8).tobytes()+(q>>8).astype(np.uint8).tobytes(),9,mtime=0));print('voxeli 0,5 mm',c)
