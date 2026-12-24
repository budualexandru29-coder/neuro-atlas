import sys;sys.path.insert(0,'/home/user/w/scripts')
import pickle,re,numpy as np,nibabel as nib,os
from scipy.interpolate import RBFInterpolator,PchipInterpolator,CubicSpline
W='/home/user/w/';TF=W+'tf/'
_h=lambda A:np.r_[A,[[0,0,0,1]]]
_c={}
def Z(k):
    f={'N':'NervousSystem100','V':'CardioVascular41','K':'SkeletalSystem100','G':'VisceralSystem100','R':'Regions of human body100'}[k]
    if k not in _c:
        d={}
        for r in pickle.load(open(W+f'out/{f}.pkl','rb')):
            if r['v'] is None or len(r['f'])<30: continue
            n=r['name']; 
            if n in d: n=n+'#2'
            d[n]=(r['v']*10.0,np.asarray(r['f']),r['path'])
        _c[k]=d
    return _c[k]
T0=np.load(W+'out/T0.npy').copy(); T=T0.copy(); T[:3]*=10          # MNI mm -> corp mm
Ti=np.linalg.inv(T)
ap=lambda A,p:np.asarray(p)@A[:3,:3].T+A[:3,3]
mni=lambda p:ap(T,p)
def vol(f): i=nib.load(TF+f); return np.asarray(i.dataobj),i.affine
def pts(V,A,l): return ap(A,np.argwhere(np.isin(V,l)))
def slab(p,y,h=3): return p[np.abs(p[:,1]-y)<h]
def ring(p,y):
    s=slab(p,y); m=s[np.abs(s[:,0])<4]; m=m if len(m)>4 else s
    zf,zb=np.quantile(m[:,2],.97),np.quantile(m[:,2],.03); xm=np.quantile(np.abs(s[:,0]),.97); zm=(zf+zb)/2
    return np.array([[0,y,zf],[0,y,zb],[xm,y,zm],[-xm,y,zm]])
def landmarks():
    B,A=vol('tpl-MNI152NLin2009cAsym_seg-brainstem_res-1_dseg.nii.gz');S,As=vol('tpl-MNI152NLin2009cAsym_seg-aseg_res-1_dseg.nii.gz');M,Am=vol('tpl-MNI152NLin2009cAsym_atlas-MASSP20_res-1_dseg.nii.gz')
    N=Z('N');src=[];dst=[]
    def add(a,b): src.extend(np.atleast_2d(a));dst.extend(np.atleast_2d(b))
    up=lambda n:np.concatenate([N[n+'.l'][0],N[n+'.r'][0]])
    for n,l,ts in(('Midbrain',173,(.25,.75)),('Pons',174,(.1,.5,.9)),('Medulla oblongata',175,(.85,.5,.2))):
        a=mni(pts(B,A,[l]));z=up(n)
        if n[0:2]=='Me': ya=(1557,np.quantile(a[:,1],.99));yz=(1551,1577)
        else: ya=np.quantile(a[:,1],[.01,.99]);yz=np.quantile(z[:,1],[.01,.99])
        for t in ts: add(ring(z,yz[0]+t*(yz[1]-yz[0])),ring(a,ya[0]+t*(ya[1]-ya[0])))
    c=lambda p:(p.max(0)+p.min(0))/2
    for z,V,Af,l in(('Superior colliculus.l',M,Am,34),('Superior colliculus.r',M,Am,35),('Inferior colliculus.l',M,Am,32),('Inferior colliculus.r',M,Am,33),('Red nucleus.l',M,Am,7),('Red nucleus.r',M,Am,8),('Thalamus.l',S,As,10),('Thalamus.r',S,As,49),('Third ventricle',S,As,14),('Fourth ventricle',S,As,15)): add(c(N[z][0]),c(mni(pts(V,Af,[l]))))
    ch=mni(pts(S,As,[85])); add(c(up('Optic chiasm')),c(ch))
    # ancore fixe
    K=Z('K');r=np.random.default_rng(0);fx=[]
    for n,k in(('Occipital bone',90),('Sphenoid bone',110),('Temporal bone.l',70),('Temporal bone.r',70),('Frontal bone',60),('Parietal bone.l',30),('Parietal bone.r',30),('Atlas (C1)',30),('Axis (C2)',20),('Mandible',20),('Maxilla.l',15),('Maxilla.r',15)):
        v=K[n][0]; fx.append(v[r.choice(len(v),k,False)])
    fx=np.concatenate(fx);src=np.array(src);dst=np.array(dst)
    from scipy.spatial import cKDTree
    fx=fx[(cKDTree(src).query(fx)[0]>11)&(cKDTree(dst).query(fx)[0]>5)]
    return src,dst,fx
_w=None
def warp(p):
    global _w
    p=np.asarray(p,float)
    if _w is None:
        s,d,f=landmarks(); _w=RBFInterpolator(np.r_[s,f],np.r_[d-s,f*0],kernel='linear',smoothing=1.5)
    out=p.copy();k=(p[:,1]>1500)
    if k.any():
        q=p[k];w=np.clip((q[:,1]-1500)/45,0,1)[:,None]; out[k]=q+_w(q)*w
    return out
