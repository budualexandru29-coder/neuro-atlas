# Arterele striate laterale proximale stangi plecau la 1,8 mm de cerebrala medie: trunchiul lor se prelungeste pana in artera.  -> out/rep_zzzzz_striate.pkl
import sys,os;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba'];os.environ['ATLAS']='/home/user/w/ex/atlas9/'
from common import *
from citire import S,ia
import trimesh
from scipy.spatial import cKDTree as KD
from perforata import finala
D={s['id']:s for s in S};r=finala('Rami striati laterales proximales','l','rep_zzzzz_striate');v=np.asarray(r['v'],float);n=np.asarray(r['n'],float);f=np.asarray(r['f'],np.int64)
a=trimesh.Trimesh(*[np.asarray(x) for x in ia(D['arteria-cerebri-media-pars-sphenoidalis-s'])[:2]],process=False)
j=np.linalg.norm(v-[14.3,1610.2,20.4],axis=1).argmin();q=np.linalg.norm(v-v[j],axis=1)<.8;p0=v[q].mean(0);raza=np.linalg.norm(v[q]-p0,axis=1);print('capat',p0.round(2),'raza',np.percentile(raza,[10,50,90]).round(2))
K=KD(v[np.linalg.norm(v-p0,axis=1)<3]);sus=v[(np.linalg.norm(v-p0,axis=1)<2.2)&(np.linalg.norm(v-p0,axis=1)>1.4)&(v[:,1]>p0[1])].mean(0);d,i=KD(a.vertices).query(p0);t=a.vertices[i];pin=t-a.vertex_normals[i]*.5;R0=.33;print('tinta',t.round(2),'dist',round(d,2),'directia ramurii',(p0-sus).round(2))
u=np.linspace(0,1,14)[:,None];c1=p0+(p0-sus)*.5;c=(1-u)**2*sus+0;B=(1-u)**3*sus+3*(1-u)**2*u*(p0+(p0-sus)*.1)+3*(1-u)*u**2*(pin+a.vertex_normals[i]*1.)+u**3*pin
tg=np.gradient(B,axis=0);tg/=np.linalg.norm(tg,axis=1,keepdims=True);nx=np.cross(tg[0],[0,0,1.]);nx/=np.linalg.norm(nx);V=[];N=[];rz=np.interp(u[:,0],[0,.5,1],[np.percentile(raza,30)*.0+.27,.3,.42])
for p,g,z in zip(B,tg,rz):
    nx=nx-g*(nx@g);nx/=np.linalg.norm(nx);ny=np.cross(g,nx);o=np.linspace(0,2*np.pi,10,endpoint=False);w=np.cos(o)[:,None]*nx+np.sin(o)[:,None]*ny;V.append(p+w*z);N.append(w)
m=len(B);F=[(i*10+k,i*10+(k+1)%10,(i+1)*10+k) for i in range(m-1) for k in range(10)]+[(i*10+(k+1)%10,(i+1)*10+(k+1)%10,(i+1)*10+k) for i in range(m-1) for k in range(10)]
V=np.concatenate(V);N=np.concatenate(N);F=np.array(F)
if (np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]])*N[F[:,0]]).sum()<0: F=F[:,::-1]
pickle.dump({('Rami striati laterales proximales','l'):dict(v=np.r_[v,V],f=np.r_[f,F+len(v)],n=np.r_[n,N])},open(W+'out/rep_zzzzz_striate.pkl','wb'));print('gata',len(V))
