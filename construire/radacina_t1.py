# Radacina T1 a plexului brahial mergea in linie dreapta prin coasta intai. Trece pe sub gatul coastei, prin fata lui, si urca peste marginea interna a coastei pana la C8 (trunchiul inferior).  -> out/rep_zzzzzz_t1.pkl
import sys,os,re;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x'];os.environ['ATLAS']='/home/user/w/ex/atlas8/'
from common import *
from citire import S,ia
import trimesh,pickle
from scipy.spatial import cKDTree as KD
A_=np.asarray;un=lambda v:v/(np.linalg.norm(v,axis=-1,keepdims=True)+1e-9);D={s['id']:s for s in S};R={}
for c in 'sd':
    sg=1 if c=='s' else -1;s=D['radices-plexus-brachialis-'+c];V,F=ia(s)[:2];m=trimesh.Trimesh(A_(V,float),A_(F),process=True);P=[];N=[]
    for o in [q['id'] for q in S if re.match('costae.*-%s$|vertebra-thoracica-t[1-3]$|vertebra-cervicalis-c7|discus-intervertebralis-(c7|t1|t2)'%c,q['id'])]:
        r=ia(D[o]);b=trimesh.Trimesh(A_(r[0],float),A_(r[1]),process=False);p,f=trimesh.sample.sample_surface(b,int(min(b.area*8,900000)),seed=1);k=(sg*p[:,0]>5)&(sg*p[:,0]<75)&(p[:,1]>1400)&(p[:,1]<1470)&(p[:,2]<30)&(p[:,2]>-60);P.append(p[k]);N.append(b.face_normals[f][k])
    P=np.vstack(P);N=np.vstack(N);K=KD(P)
    def ad(v): d,j=K.query(v);t=((v-P[j])*N[j]).sum(1);return np.where((t<0)&(d<8),-d,d)
    KS=m.split(only_watertight=False);q=[k for k in KS if len(k.vertices)>200 and abs(k.vertices[:,1].min()-1433)<2.5 and k.vertices[:,1].max()<1441];assert len(q)==1,len(q);q=q[0];x=sg*q.vertices[:,0];A0=q.vertices[x<x.min()+.4].mean(0);A1=q.vertices[x>x.max()-1.6].mean(0);print(s['id'],A0.round(1),A1.round(1))
    n=46;u=np.linspace(0,1,n)[:,None];ra=np.interp(u[:,0],[0,.1,.45,.95,1],[.32,.48,.75,1.4,1.3]);co=[]
    G1=A_([(sg*a,b_,z) for a in range(-9,13,3) for b_ in range(-12,16,4) for z in range(0,29,4)],float)
    G2=G1;C1=A0+(A1-A0)*.33;C2=A0+(A1-A0)*.67;best=(1e9,)
    for g1_ in G1: # curba cubica: doua puncte de control
        L=((1-u)**3)[None]*A0+3*((1-u)**2*u)[None]*(C1+g1_)+3*((1-u)*u**2)[None]*(C2+G2)[:,None]+(u**3)[None]*A1
        h=ad(L.reshape(-1,3)).reshape(len(G2),n);lung=np.linalg.norm(np.diff(L,axis=1),axis=2).sum(1);cv=np.linalg.norm(np.diff(L,2,axis=1),axis=2).max(1);e=np.maximum(ra+.2-h,0)[:,3:-1].sum(1)*3+lung*.12+cv*6;i=e.argmin()
        if e[i]<best[0]: best=(e[i],L[i],h[i],lung[i],g1_,G2[i])
    e,L,h,l,g1_,g2_=best;print('   lungime',l.round(1),'in loc de',np.linalg.norm(A1-A0).round(1),'distanta minima pana la os minus raza',(h-ra)[3:-1].min().round(2),'control',g1_,g2_);print('   ',L[::5].round(0).tolist())
    # tub cu raza variabila
    t=un(np.gradient(L,axis=0));a=un(np.cross(t,[0,0,1.]));b_=np.cross(t,a);w=np.linspace(0,2*np.pi,12,endpoint=False);v=(L[:,None]+ra[:,None,None]*(np.cos(w)[None,:,None]*a[:,None]+np.sin(w)[None,:,None]*b_[:,None])).reshape(-1,3);i,j=np.meshgrid(np.arange(n-1),np.arange(12),indexing='ij');i=i.ravel();j=j.ravel();j2=(j+1)%12;f=np.r_[np.c_[i*12+j,i*12+j2,(i+1)*12+j],np.c_[i*12+j2,(i+1)*12+j2,(i+1)*12+j]];v=np.vstack([v,L[0],L[-1]]);f=np.vstack([f]+[[[n*12,(k+1)%12,k]] for k in range(12)]+[[[n*12+1,(n-1)*12+k,(n-1)*12+(k+1)%12]] for k in range(12)])
    nou=trimesh.Trimesh(v,f,process=False)
    if nou.volume<0: nou.invert()
    X=trimesh.util.concatenate([k for k in KS if k is not q]+[nou]);R[s['la'].replace(')',''),{'s':'l','d':'r'}[c]]=dict(v=A_(X.vertices,np.float32),f=A_(X.faces,np.int32),n=A_(X.vertex_normals,np.float32))
pickle.dump(R,open(W+'out/rep_zzzzzz_t1.pkl','wb'));print(list(R))
