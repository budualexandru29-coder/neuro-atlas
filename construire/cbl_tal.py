# Aduce in sectiuni limitele noi ale lobulilor cerebelului (rep_c.py): pixelii de langa suprafata care si-a schimbat lobulul. Dupa pack.py
import sys;sys.path.insert(0,'/home/user/w/scripts')
from common import *
import json,gzip
from scipy.spatial import cKDTree
from multiprocessing import Pool
D=W+'site/data/';S=json.load(open(D+'atlas.json'))['structuri'];CUT=[(-72,72),(-108,77),(-70,83)];AX=dict(x=(1,2),y=(0,2),z=(0,1))
NM=['lobuli-i-iv-cerebelli','lobulus-v-cerebelli','lobulus-vi-cerebelli','lobulus-viia-crus-i-cerebelli','lobulus-viia-crus-ii-cerebelli','lobulus-viib-cerebelli','lobulus-viiia-cerebelli','lobulus-viiib-cerebelli','lobulus-ix-cerebelli','lobulus-x-cerebelli'];NR={s['id']:i+1 for i,s in enumerate(S)}
LAT=[0,0,5,4,4,5,7,6,4,4];OR=np.full(len(S)+1200,-1);TB=np.zeros((10,3),int) # s, v, d
for k,n in enumerate(NM):
    for j,c in enumerate('svd'):
        i=NR.get(f'{n}-{c}',0);TB[k,j]=i
        if i: OR[i]=k
Q=np.load(W+'ex/cbl_nou.npz');P=cKDTree(Q['v']);A,B=Q['vechi'],Q['nou']
def pune(l,p):  # l etichete, p pozitii MNI (n,3) ale pixelilor de cerebel
    k=OR[l];d,j=P.query(p,distance_upper_bound=9);ok=np.isfinite(d);j=np.where(ok,j,0);s=ok&(A[j]!=B[j])&(A[j]==k);n=B[j[s]];x=p[s,0];la=np.array(LAT)[n];c=np.where((la>0)&(abs(x)<la),1,np.where(x<0,0,2));l=l.copy();l[s]=TB[n,c];return l,int(s.sum())
def una(t):
    ax,v=t;i='xyz'.index(ax);a,b=AX[ax];f=f'{D}sectiuni/{ax}{v}.bin';H=np.frombuffer(gzip.decompress(open(f,'rb').read()),np.uint8);w,h,k=(int(q) for q in H[:6].view('<u2'));pal=H[6:6+2*k].view('<u2');x=np.bitwise_xor.accumulate(H[6+2*k:].reshape(h,w),0);l=pal[x].astype(np.uint16)
    m=np.argwhere(OR[l]>=0)
    if not len(m): return 0
    p=np.zeros((len(m),3));p[:,i]=v;p[:,a]=CUT[a][0]+.2*m[:,1];p[:,b]=CUT[b][1]-.2*m[:,0];q,c=pune(l[m[:,0],m[:,1]],p)
    if not c: return 0
    l[m[:,0],m[:,1]]=q;u,x=np.unique(l,return_inverse=True);assert len(u)<257;x=x.reshape(l.shape).astype(np.uint8);x[1:]^=x[:-1].copy()
    open(f,'wb').write(gzip.compress(np.array([w,h,len(u)],'<u2').tobytes()+u.astype('<u2').tobytes()+x.tobytes(),9,mtime=0));return c
if __name__=='__main__':
    J=[(ax,v) for ax,(lo,hi) in dict(x=(-71,71),y=(-107,76),z=(-70,82)).items() for v in range(lo,hi+1)]
    with Pool(4) as p: r=p.map(una,J,chunksize=4)
    print('sectiuni atinse',sum(c>0 for c in r),'pixeli',sum(r));q=json.load(open(D+'irm.json'));X,Y,Z=q['dim'];b=np.frombuffer(gzip.decompress(open(D+'etichete.bin','rb').read()),np.uint8);N=X*Y*Z;L=(b[:N].astype(np.uint16)|b[N:].astype(np.uint16)<<8).reshape(Z,Y,X)
    m=np.argwhere(OR[L]>=0);n,c=pune(L[tuple(m.T)],m[:,::-1]*.5+np.array(q['org']));L[tuple(m.T)]=n;u=L.ravel();open(D+'etichete.bin','wb').write(gzip.compress((u&255).astype(np.uint8).tobytes()+(u>>8).astype(np.uint8).tobytes(),9,mtime=0));print('voxeli',c)
