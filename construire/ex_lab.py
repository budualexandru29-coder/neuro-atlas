# Parcelarea Destrieux a creierului ex vivo prin fuziune multi-atlas: 40 de persoane (OpenNeuro, FreeSurfer), aliniate neliniar pe santuri
import numpy as np,glob,sys,time,os
import nibabel.freesurfer as F
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
X='/home/user/w/ex/';H=sys.argv[1];NAT=int(sys.argv[2]) if len(sys.argv)>2 else 40
P=np.load(X+f'pial_{H}.npz');V,Fc,N,D=(P[k].astype(np.float64) if k!='f' else P[k] for k in('v','f','n','d'))
rk=lambda d:np.argsort(np.argsort(d))/len(d)
def dep_like(d): return np.clip(d,0,20)/8. # adancime in unitati de ~8 mm
rng=np.random.default_rng(0);R=rng.choice(len(V),9000,replace=False)
def vn(v,f):
    n=np.zeros_like(v);c=np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]])
    for k in range(3): np.add.at(n,f[:,k],c)
    return n/np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-9)
def one(p):
    h=H.lower()+'h.'
    try:
        v,f,md=F.read_geometry(p+h+'pial',read_metadata=True);s=F.read_morph_data(p+h+'sulc').astype(float);l,ct,nm=F.read_annot(p+h+'aparc.a2009s.annot')
    except Exception as e: return None
    A=np.array([[float(x) for x in r.replace(';','').split()] for r in open(p+'talairach.xfm').read().split('Linear_Transform =')[1].strip().splitlines()[:3]])
    v=(v+md['cras'])@A[:,:3].T+A[:,3];M=np.array([[.9975,-.0073,.0176],[.0146,1.0009,-.0024],[-.0130,-.0093,.9971]]);v=v@M.T+[-.0429,1.5496,1.1840] # MNI305 -> MNI152
    n=vn(v,f.astype(np.int64)[:,::1]);n*=np.sign((n*(v-v.mean(0))).sum(1).mean())
    names=[x.decode() for x in nm];l=np.where(l<0,names.index('Medial_wall') if 'Medial_wall' in names else 0,l)
    # acelasi rang de adancime ca la tinta (exclus peretele medial)
    ds=np.empty(len(s));ds[np.argsort(s)]=np.interp(np.linspace(0,1,len(s)),np.linspace(0,1,len(D)),np.sort(np.clip(D,0,20)));ds/=8.
    dt=np.clip(D,0,20)/8.
    sub=rng.choice(len(v),60000,replace=False);v,n,ds,l=v[sub],n[sub],ds[sub],l[sub]
    # afin
    Y=v.copy()
    for it in range(12):
        w=9.;k=cKDTree(np.c_[Y,n*w,ds*w]);d,j=k.query(np.c_[V[R],N[R]*w,dt[R]*w]);ok=d<np.quantile(d,.8);S=np.c_[Y[j[ok]],np.ones(ok.sum())];Q=np.linalg.lstsq(S,V[R][ok],rcond=None)[0]
        if it<11: Y=np.c_[Y,np.ones(len(Y))]@Q
    # neliniar: deplasez atlasul spre tinta, cu netezire tot mai fina
    for sg,w in((18,8),(18,8),(14,8),(14,8),(11,7),(11,7),(8,7),(8,7),(6,6),(6,6),(5,6),(5,6),(4,5),(4,5)):
        k=cKDTree(np.c_[Y,n*w,ds*w]);d,j=k.query(np.c_[V[R],N[R]*w,dt[R]*w]);u=V[R]-Y[j];g=np.exp(-(d/12)**2)
        kt=cKDTree(Y[j]);dd,jj=kt.query(Y,k=48);ww=np.exp(-.5*(dd/sg)**2)*g[jj]+1e-9;Y=Y+.6*(ww[...,None]*u[jj]).sum(1)/ww.sum(1)[:,None]*np.clip(ww.sum(1)/1.0,0,1)[:,None]
    w=5.;k=cKDTree(np.c_[Y,n*w,ds*w]);q=np.c_[V,N*w,dt[:]*w];d,j=k.query(q,k=4);ww=np.exp(-(d/5.)**2)+1e-6
    return l[j].astype(np.int16),ww.astype(np.float32),names,float(np.median(d[:,0]))
if __name__=='__main__':
    t=time.time();ps=sorted(glob.glob(X+'fs/*/'))[:NAT];names=None
    with ProcessPoolExecutor(4) as e: r=[x for x in e.map(one,ps) if x]
    names=r[0][2];K=len(names);Pm=np.zeros((len(V),K),np.float32);I=np.arange(len(V))
    for l,w,nm,md in r:
        assert nm==names
        s=w.sum(1);w=w/np.maximum(s,.15)[:,None] # atlasele fara corespondent bun cantaresc mai putin
        for k in range(l.shape[1]): np.add.at(Pm,(I,l[:,k]),w[:,k])
    Pm/=np.maximum(Pm.sum(1,keepdims=True),1e-6);print(H,len(r),'atlase, reziduu median',np.median([x[3] for x in r]),'acord mediu',Pm.max(1).mean(),round(time.time()-t),'s')
    np.savez(X+f'vot_{H}.npz',P=Pm.astype(np.float16),names=np.array(names))
