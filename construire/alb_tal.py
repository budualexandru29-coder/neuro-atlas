# Pune in hartile de etichete structurile substantei albe (alb_reg.py) si fornixul: sectiunile fine si volumul de 0,5 mm. Se ruleaza dupa pack.py si hd_tal.py
import sys;sys.path.insert(0,'/home/user/w/scripts')
from hd_scrie import taietura
from common import *
import json,gzip,cv2
from alb_reg import REG
from multiprocessing import Pool
cv2.setNumThreads(1)
D=W+'site/data/';S=json.load(open(D+'atlas.json'))['structuri'];NR={s['id']:i+1 for i,s in enumerate(S)}
P0=NR['corpus-callosum-massa-alba-s'];SA=[NR['substantia-alba-hemispherii-cerebri-'+c] for c in 'sd'];FX=NR['fornix'];LIB=np.array([0]+SA+list(range(P0,P0+2*len(REG))))
CUT=[(-72,72),(-108,77),(-70,83)];AX=dict(x=(1,2),y=(0,2),z=(0,1));O=[-72.,-107.5,-69.];N=len(REG)
def zona(R,ax,v):  # harta regiunii celei mai probabile, pe grila de 0,5 mm a feliei; intoarce lista de straturi netezite
    i='xyz'.index(ax);q=(v-O[i])/.5;k=int(np.floor(q));t=q-k;d=2-i
    def st(j): return np.take(R,int(np.clip(j,0,R.shape[d+1]-1)),d+1).astype(np.float32)
    return st(k)*(1-t)+(st(k+1)*t if t>0 else 0)
def clase(R,ax,v,w,h,x0,y0,pas):
    a,b=AX[ax];Z=zona(R,ax,v);ok=np.flatnonzero(Z.reshape(N,-1).max(1)>2)
    if not len(ok): return None
    M=np.array([[pas/.5,0,(x0-O[a])/.5],[0,pas/.5,(y0-O[b])/.5]],np.float32);B=np.zeros((h,w),np.float32)+.5;C=np.full((h,w),-1,np.int16)
    for j in ok:
        u=cv2.warpAffine(Z[j],M,(w,h),flags=cv2.INTER_LINEAR|cv2.WARP_INVERSE_MAP,borderMode=cv2.BORDER_CONSTANT);m=u>B;B[m]=u[m];C[m]=j
    return C
def pune(l,ax,v,w,h,x0,y0,pas):
    m=(l>=P0)&(l<P0+2*N);l[m]=np.where((l[m]-P0)%2==0,SA[0],SA[1]);c=0
    if (np.isin(l,SA)).any() and (C:=clase(R,ax,v,w,h,x0,y0,pas)) is not None:
        for s in (0,1): m=(l==SA[s])&(C>=0);l[m]=P0+2*C[m]+s;c+=int(m.sum())
    i='xyz'.index(ax);a,b=AX[ax]
    l[l==FX]=0
    if FP[:,i].min()<=v<=FP[:,i].max() and (m:=taietura(FP,FF,i,a,b,v,w,h,x0,y0,pas)) is not None: m=m&np.isin(l,LIB);l[m]=FX
    return c
def una(t):
    ax,v=t;a,b=AX[ax];n=f'{D}sectiuni/{ax}{v}.bin';B=np.frombuffer(gzip.decompress(open(n,'rb').read()),np.uint8);w,h,k=(int(q) for q in B[:6].view('<u2'));pal=B[6:6+2*k].view('<u2');x=np.bitwise_xor.accumulate(B[6+2*k:].reshape(h,w),0);l=pal[x].astype(np.uint16)[::-1].copy()
    c=pune(l,ax,v,w,h,CUT[a][0],CUT[b][1]-.2*(h-1),.2);l=l[::-1];u,x=np.unique(l,return_inverse=True);assert len(u)<257;x=x.reshape(l.shape).astype(np.uint8);x[1:]^=x[:-1].copy()
    open(n,'wb').write(gzip.compress(np.array([w,h,len(u)],'<u2').tobytes()+u.astype('<u2').tobytes()+x.tobytes(),9,mtime=0));return c,len(u)
def strat(k):
    from scipy.ndimage import gaussian_filter
    return (gaussian_filter((L0==k+1).astype(np.float32),1.4)*250).astype(np.uint8)
if __name__=='__main__':
    import time;t0=time.time();L0=np.load(W+'out/alb_reg.npz')['L']
    s=S[FX-1];Q=[r for f in('b_tracts','b_sub','b_z','b_ex','b_hip') for r in pickle.load(open(W+f'out/{f}.pkl','rb')) if r.get('g')=='wa' and str(r.get('la','')).lower()=='fornix' and r.get('f') is not None];assert Q,'fornix';FP=ap(Ti,Q[0]['v']).astype(np.float32);FF=np.asarray(Q[0]['f'],np.int32)
    with Pool(4) as p: R=np.stack(p.map(strat,range(N),chunksize=1))
    print('straturi',R.shape,round(time.time()-t0),flush=True);q=json.load(open(D+'irm.json'));X,Y,Z=q['dim']
    J=[(ax,v) for ax,(lo,hi) in dict(x=(-71,71),y=(-107,76),z=(-70,82)).items() for v in range(lo,hi+1)]
    def vol():
        b=np.frombuffer(gzip.decompress(open(D+'etichete.bin','rb').read()),np.uint8);M=X*Y*Z;L=(b[:M].astype(np.uint16)|b[M:].astype(np.uint16)<<8).reshape(Z,Y,X);c=sum(pune(L[k],'z',q['org'][2]+.5*k,X,Y,q['org'][0],q['org'][1],.5) for k in range(Z));u=L.ravel()
        open(D+'etichete.bin','wb').write(gzip.compress((u&255).astype(np.uint8).tobytes()+(u>>8).astype(np.uint8).tobytes(),9,mtime=0));print('voxeli',c,round(time.time()-t0),flush=True)
    if 'proba' in sys.argv: J=J[70::60]
    from multiprocessing import Process
    pr=Process(target=vol);pr.start() if 'proba' not in sys.argv else 0
    with Pool(4) as p: r=p.map(una,J,chunksize=4)
    pr.join() if 'proba' not in sys.argv else 0;print('sectiuni',len(r),'pixeli',sum(a for a,_ in r),'max etichete',max(b for _,b in r),round(time.time()-t0))
