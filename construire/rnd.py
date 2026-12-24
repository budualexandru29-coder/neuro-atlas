# randare rapida pentru verificare: rnd.py out.jpg fisier.npz[,fisier] vedere[:x:y:z:semilatime] ...   (coordonate MNI)
import numpy as np,sys
from numba import njit
from PIL import Image
@njit(cache=True)
def ras(P,N,A,F,W,H,zb,nb,ab):
    for t in range(len(F)):
        a,b,c=F[t];x0,y0,z0=P[a];x1,y1,z1=P[b];x2,y2,z2=P[c]
        ar=(x1-x0)*(y2-y0)-(x2-x0)*(y1-y0)
        if abs(ar)<1e-9: continue
        for y in range(max(int(np.ceil(min(y0,y1,y2))),0),min(int(max(y0,y1,y2))+1,H)):
            for x in range(max(int(np.ceil(min(x0,x1,x2))),0),min(int(max(x0,x1,x2))+1,W)):
                u=((x1-x)*(y2-y)-(x2-x)*(y1-y))/ar;v=((x2-x)*(y0-y)-(x0-x)*(y2-y))/ar;w=1-u-v
                if u<0 or v<0 or w<0: continue
                z=u*z0+v*z1+w*z2
                if z>zb[y,x]:
                    zb[y,x]=z;ab[y,x]=u*A[a]+v*A[b]+w*A[c]
                    for k in range(3): nb[y,x,k]=u*N[a,k]+v*N[b,k]+w*N[c,k]
DIR={'st':((-1,0,0),(0,0,1)),'dr':((1,0,0),(0,0,1)),'sus':((0,0,1),(0,1,0)),'jos':((0,0,-1),(0,1,0)),'fata':((0,1,0),(0,0,1)),'spate':((0,-1,0),(0,0,1)),'sts':((-.8,-.5,.5),(0,0,1)),'drs':((.8,-.5,.5),(0,0,1))}
def randeaza(M,name,c=None,h=None,S=900,ss=2,cul=None):
    d,u=DIR[name];d=np.array(d,float);d/=np.linalg.norm(d);r=np.cross(u,d);r/=np.linalg.norm(r);u=np.cross(d,r);S2=S*ss
    allv=np.concatenate([m[0] for m in M]);
    if c is None: c=(allv.min(0)+allv.max(0))/2
    if h is None: q=(allv-c)@np.stack([r,u],1);h=np.abs(q).max()*1.03
    zb=np.full((S2,S2),-1e9);nb=np.zeros((S2,S2,3));ab=np.zeros((S2,S2))
    for v,f,n,a in M:
        q=v-c;P=np.stack([(q@r/h+1)*S2/2,(1-q@u/h)*S2/2,q@d],1);N=np.stack([n@r,n@u,n@d],1);ras(P.astype(float),N.astype(float),a.astype(float),f.astype(np.int64),S2,S2,zb,nb,ab)
    n=nb/np.maximum(np.linalg.norm(nb,axis=2,keepdims=True),1e-9);L=np.array([-.35,.55,.76]);L/=np.linalg.norm(L);df=np.clip((n*L).sum(2),0,1);hl=np.clip((n*(L+np.array([0,0,1]))/np.linalg.norm(L+np.array([0,0,1]))).sum(2),0,1)**30
    k=np.clip(ab,0,1)[...,None];col=np.array([.86,.70,.63])*(k+(1-k)*np.array([.30,.13,.12])/1.);im=col*(.32+.75*df[...,None])+.12*hl[...,None]*k;im[zb<-1e8]=(.105,.075,.09)
    return Image.fromarray((np.clip(im,0,1)**.9*255).astype(np.uint8)).resize((S,S),Image.LANCZOS)
def incarca(p):
    z=np.load(p);v=z['v'].astype(float);n=z['n'].astype(float);a=z['ao'] if 'ao' in z else 1-np.clip(z['d']/7,0,1)*.65 if 'd' in z else np.ones(len(v));return v,z['f'],n,a
if __name__=='__main__':
    M=[incarca(p) for p in sys.argv[2].split(',')];I=[]
    for a in sys.argv[3:]:
        b=a.split(':');I.append(randeaza(M,b[0],None if len(b)<4 else np.array([float(x) for x in b[1:4]]),None if len(b)<5 else float(b[4])))
    k=(len(I)+1)//2;W=Image.new('RGB',(1800,900*k))
    for i,x in enumerate(I): W.paste(x,((i%2)*900,(i//2)*900))
    W.save(sys.argv[1],quality=90)
