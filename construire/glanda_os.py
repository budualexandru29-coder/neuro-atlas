# Glanda lacrimala intra pana la 2,9 mm in osul zigomatic: marginea ei se retrage lin spre orbita, la 0,25 mm de os.  -> out/rep_zzzzz_glanda.pkl
import sys,os,re;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x'];os.environ['ATLAS']='/home/user/w/ex/atlas8/'
from common import *
from citire import S,ia
import trimesh,pickle
from scipy.spatial import cKDTree as KD
A_=np.asarray;D={s['id']:s for s in S};R={}
def lucru(i,oase,tinta):
    s=D[i];V,F=ia(s)[:2];V=A_(V,float);F=A_(F);P=[];N=[]
    for o in oase:
        r=ia(D[o]);m=trimesh.Trimesh(A_(r[0],float),A_(r[1]),process=False);p,f=trimesh.sample.sample_surface(m,int(m.area*8),seed=1);P.append(p);N.append(m.face_normals[f])
    P=np.vstack(P);N=np.vstack(N);K=KD(P);adanc=lambda v:(lambda d,j:np.where(((v-P[j])*N[j]).sum(1)<0,np.where(d<4,-d,d),d))(*K.query(v))
    h0=adanc(V);W=V.copy();c0=V.mean(0)
    for _ in range(60): # numai deplasari afine (inclinare, usoara turtire): forma glandei ramane neteda
        d,j=K.query(W);h=adanc(W);b=h<.25
        if h.min()>-.35: break
        X=np.c_[W-c0,np.ones(len(W))];Y=W.copy();Y[b]+=N[j[b]]*(.25-h[b])[:,None];w=np.where(b,3.,.35)[:,None];M=np.linalg.lstsq(X*w,Y*w,rcond=None)[0];W=W+(X@M-W)*.6
    d,j=K.query(W);h=adanc(W);b=h<.1;W[b]+=N[j[b]]*(.1-h[b])[:,None]
    m=trimesh.Trimesh(W,F,process=False);print(i,'in os inainte',int((h0<0).sum()),(-h0.min()).round(1),'dupa',int((adanc(W)<0).sum()),'mutat',np.linalg.norm(W-V,axis=1).max().round(1),'volum',abs(trimesh.Trimesh(V,F,process=False).volume).round(0),abs(m.volume).round(0))
    R[s['la'].replace(')',''),{'s':'l','d':'r'}[i[-1]]]=dict(v=W.astype(np.float32),f=F.astype(np.int32),n=A_(m.vertex_normals).astype(np.float32))
for c in 'sd': lucru('glandula-lacrimalis-'+c,['os-zygomaticum-'+c,'os-frontale','os-sphenoidale'],lambda V,h:V[h>1.].mean(0))
pickle.dump(R,open('/home/user/w/out/rep_zzzzz_glanda.pkl','wb'))
