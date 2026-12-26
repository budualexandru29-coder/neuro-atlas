# Corpurile geniculate laterale: petele de contact cu vecinii, desfacute la colturi (capac in stanga, limba subtire in dreapta), se inchid intr-o singura forma neteda -> out/rep_zzzzzz_v_genicul.pkl
import sys,pickle;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *
import trimesh
from scipy.ndimage import gaussian_filter as gf,label,zoom,distance_transform_edt as edt
from skimage.measure import marching_cubes
from scipy.spatial import cKDTree as KD
from perforata import finala
VEC=('Corpus geniculatum mediale','Nucleus pulvinaris inferior','Nucleus ventralis posterolateralis thalami','Nucleus pulvinaris lateralis','Nucleus pulvinaris anterior','Nucleus pulvinaris medialis');REP='rep_zzzzzz_v_genicul';D={}
def unghi(P,A,B,C): # unghiul solid al triunghiurilor vazut din fiecare punct (numarul de infasurare)
    w=np.zeros(len(P))
    for i in range(0,len(P),4000):
        p=P[i:i+4000,None];a=A-p;b=B-p;c=C-p;la,lb,lc=(np.linalg.norm(x,axis=2) for x in(a,b,c));w[i:i+4000]=2*np.arctan2((a*np.cross(b,c)).sum(2),la*lb*lc+(a*b).sum(2)*lc+(b*c).sum(2)*la+(c*a).sum(2)*lb).sum(1)
    return w/4/np.pi
for l in 'lr':
    r=finala('Corpus geniculatum laterale',l,REP);v=np.asarray(r['v'],float);t=v[np.asarray(r['f'])];h=.16;o=v.min(0)-1;n=np.ceil((v.max(0)+1-o)/h).astype(int);G=np.stack(np.meshgrid(*[np.arange(k) for k in n],indexing='ij'),-1).reshape(-1,3)*h+o
    w=unghi(G,t[:,0],t[:,1],t[:,2]).reshape(n);w=w*np.sign(w.flat[np.abs(w).argmax()]);m=w>.5;L,k=label(m);m=L==np.bincount(L.ravel())[1:].argmax()+1;phi=edt(m)-edt(~m);phi=gf(phi,1.6);V,F,_,_=marching_cubes(phi,0);V=V*h+o;M=trimesh.Trimesh(V,F);M=max(M.split(),key=lambda x:x.volume if x.volume>0 else -x.volume)
    trimesh.smoothing.filter_taubin(M,iterations=8);
    if M.volume<0: M.invert()
    k=min(1.,1600/len(M.faces));M=M.simplify_quadric_decimation(face_count=int(len(M.faces)*k)) if k<1 else M;P=np.asarray(M.vertices);d=KD(trimesh.sample.sample_surface(trimesh.Trimesh(v,r['f'],process=False),20000,seed=1)[0]).query(P)[0]
    print(l,'puncte',m.sum(),'volum',round(float(M.volume),1),'fete',len(M.faces),'inchis',M.is_watertight,'euler',M.euler_number,'abatere medie/max',d.mean().round(2),d.max().round(2))
    # linia de hotar: conturul petei de contact cu nucleii vecini
    c=KD(np.vstack([trimesh.sample.sample_surface(trimesh.Trimesh(x['v'],x['f'],process=False),60000,seed=1)[0] for x in (finala(a,l,REP) for a in VEC) if x is not None])).query(P)[0]<.3
    e=M.edges_unique;e=e[c[e[:,0]]!=c[e[:,1]]];dist=np.minimum(KD(P[e].mean(1)).query(P)[0],2.5) if len(e) else np.full(len(P),2.5);print('   in contact',c.mean().round(2))
    D[('Corpus geniculatum laterale',l)]=dict(v=P.astype(np.float32),f=np.asarray(M.faces),n=np.asarray(M.vertex_normals,np.float32),**{k:np.asarray(r[k],np.float32)[KD(v).query(P)[1]] for k in('ao',) if r.get(k) is not None},dist=dist.astype(np.float32),**{k:r[k] for k in('vol','fis') if r.get(k) is not None})
pickle.dump(D,open(W+'out/'+REP+'.pkl','wb'))
