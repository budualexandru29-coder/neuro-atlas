import numpy as np,fast_simplification as fs
from scipy.ndimage import gaussian_filter,map_coordinates,distance_transform_edt as edt,binary_closing
from skimage.measure import marching_cubes
X='/home/user/w/ex/';o=np.load(X+'br.npy');C=np.load(X+'crop.npy');B=np.load(X+'A400.npy');O=B[:3,3]+.4*C[::-1,0]
def taubin(v,f,n=6,l=.5,m=-.53):
    import scipy.sparse as sp
    e=np.vstack([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]);e=np.vstack([e,e[:,::-1]]);A=sp.csr_matrix((np.ones(len(e),np.float32),(e[:,0],e[:,1])),(len(v),)*2);A.data[:]=1;D=sp.diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1));A=D@A
    for _ in range(n):
        for k in(l,m): v=v+k*(A@v-v)
    return v
for q,h in((1,'L'),(2,'R')):
    b=o==q;xs=np.where(b.any((0,1)))[0];x0=max(xs[0]-3,0);b=np.pad(b[:,:,x0:xs[-1]+4],3)
    f=gaussian_filter(b.astype(np.float32),.75);v,t,_,_=marching_cubes(f,.63);print(h,'mc',len(v),len(t))
    # adancimea santurilor: distanta pana la invelisul inchis (raza 9 mm)
    r=9/.4;pad=np.pad(b,30);dd=edt(~pad)<=r;hull=edt(dd)>r;hull=hull|pad;dep=(edt(hull)*.4).astype(np.float32)[30:-30,30:-30,30:-30]
    v=taubin(v,t,9)
    from scipy.sparse import csr_matrix;from scipy.sparse.csgraph import connected_components
    nc,cc=connected_components(csr_matrix((np.ones(len(t)*2),(np.r_[t[:,0],t[:,1]],np.r_[t[:,1],t[:,2]])),(len(v),)*2),directed=False);z=np.bincount(cc);k=cc==z.argmax();ix=np.cumsum(k)-1;t=ix[t[k[t[:,0]]]];v=v[k];print('componente',nc,'pastrat',k.mean())
    vs,ts=fs.simplify(v.astype(np.float32),t.astype(np.int32),target_count=340000,agg=7)
    g=np.stack([map_coordinates(np.gradient(gaussian_filter(f,.6),axis=a),vs.T,order=1) for a in range(3)],1);n=-g/np.maximum(np.linalg.norm(g,axis=1,keepdims=True),1e-6)
    d=map_coordinates(dep,(vs+n*.5).T,order=1)
    p=(vs-3)[:,::-1]*.4+O+[x0*.4,0,0];n=n[:,::-1]
    a,b_,c=p[ts[:,0]],p[ts[:,1]],p[ts[:,2]];fn=np.cross(b_-a,c-a)
    if (np.einsum('ij,ij->i',fn,n[ts[:,0]])<0).mean()>.5: ts=ts[:,::-1]
    print(h,len(p),len(ts),'arie cm2',np.linalg.norm(fn,axis=1).sum()/200,'adancime',np.quantile(d,[.05,.5,.95]).round(1));np.savez(X+f'pial_{h}.npz',v=p.astype(np.float32),f=ts.astype(np.int32),n=n.astype(np.float32),d=d.astype(np.float32))
