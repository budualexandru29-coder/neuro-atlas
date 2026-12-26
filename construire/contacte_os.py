# Nervi, vase si dura care intrau 1-2,8 mm in oasele de sub craniu (cautare pe toate oasele): portiunea atinsa se da lin la o parte, restul traseului ramane neschimbat.  -> out/rep_zzzzz_contacte.pkl
import sys,os,re;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x'];os.environ['ATLAS']='/home/user/w/ex/atlas8/'
from common import *
from citire import S,ia
import trimesh,pickle
from scipy.spatial import cKDTree as KD
A_=np.asarray;D={s['id']:s for s in S};R={}
C=[]
for c in 'sd': C+=[('ramus-anterior-nervi-obturatorii-'+c,['os-coxae-'+c]),('nervi-supraclaviculares-'+c,['clavicula-'+c]),('plexus-cervicalis-rami-ventrales-'+c,['atlas','axis']),('nervus-pectoralis-medialis-'+c,['costae-et-cartilagines-costales-'+c]),('vena-vertebralis-'+c,['axis','atlas']),('nervus-ilioinguinalis-'+c,['os-coxae-'+c]),('nervus-gluteus-superior-'+c,['os-sacrum','os-coxae-'+c]),('nervus-fibularis-superficialis-'+c,['fibula-'+c])]
C+=[('arteria-subclavia-dextra-d',['costae-et-cartilagines-costales-d']),('dura-mater-spinalis',['vertebra-thoracica-t%d'%k for k in(2,3,4,5,6,7)])]
for i,oase in C:
    s=D[i];V,F=ia(s)[:2];V=A_(V,float);F=A_(F);P=[];N=[];lo,hi=V.min(0)-12,V.max(0)+12
    for o in oase:
        r=ia(D[o]);m=trimesh.Trimesh(A_(r[0],float),A_(r[1]),process=False);p,f=trimesh.sample.sample_surface(m,int(min(m.area*8,900000)),seed=1);k=((p>lo)&(p<hi)).all(1);P.append(p[k]);N.append(m.face_normals[f][k])
    P=np.vstack(P);N=np.vstack(N);K=KD(P)
    def ad(v): d,j=K.query(v);t=((v-P[j])*N[j]).sum(1);return np.where((t<0)&(d<4),-d,d),j
    h0,_=ad(V);T=KD(V)
    def impinge(dr=None):
        W=V.copy()
        for _ in range(14 if dr is None else 30):
            h,j=ad(W);b=np.flatnonzero(h<-.05)
            if not len(b): break
            TB=KD(V[b]);nv=N[j[b]]*(.2-h[b])[:,None] if dr is None else np.tile(A_(dr)*.35,(len(b),1))
            d,q=TB.query(V,k=min(40,len(b)));d=d.reshape(len(V),-1);q=q.reshape(len(V),-1);g=np.exp(-d**2/32.)*np.linalg.norm(nv,axis=1)[q];a=g.argmax(1);z=np.arange(len(V));disp=nv[q[z,a]]*np.exp(-d[z,a]**2/32.)[:,None]
            near=np.flatnonzero(d[:,0]<14);dn=disp.copy()
            for v_ in near: dn[v_]=disp[T.query_ball_point(V[v_],2.)].mean(0)
            dn[d[:,0]>=14]=0;W+=dn*(.8 if dr is None else 1)
        h,_=ad(W);return W,int((h<-.05).sum()),np.linalg.norm(W-V,axis=1).max()
    W,ram,mut=impinge()
    if ram or mut>3.5: # osul este subtire si impingerea dupa normala sare de pe o fata pe alta: incerc directii fixe
        e=[]
        for dr in ((0,1,0),(0,0,1),(0,.7,.7),(0,-1,0),(0,-.7,.7),(1,0,0),(-1,0,0),(0,0,-1),(.7,.7,0),(-.7,.7,0)): e.append((*impinge(dr),dr))
        e.sort(key=lambda q:(q[1],q[2]));print('   directii',[(q[1],round(q[2],1),q[3]) for q in e[:4]]);W=e[0][0]
    h1,_=ad(W);m=trimesh.Trimesh(W,F,process=False);print(i,'in os',int((h0<-.05).sum()),(-h0.min()).round(1),'->',int((h1<-.05).sum()),max(0,-h1.min()).round(1) if h1.min()<0 else 0,'mutat',np.linalg.norm(W-V,axis=1).max().round(1),'varfuri',int((np.linalg.norm(W-V,axis=1)>.1).sum()),'din',len(V))
    R[s['la'].replace(')',''),{'s':'l','d':'r','':'m'}[s['s']]]=dict(v=W.astype(np.float32),f=F.astype(np.int32),n=A_(m.vertex_normals).astype(np.float32))
pickle.dump(R,open('/home/user/w/out/rep_zzzzz_contacte.pkl','wb'));print(list(R)[:3],len(R))
