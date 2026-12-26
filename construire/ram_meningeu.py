# Ramura meningee a nervului maxilar iesea din craniu, facea o bucla pana sub baza lui si urca pe fata din afara a osului temporal (pana la 3,8 mm in afara).
# Ramura aceasta nu paraseste niciodata craniul: pleaca din V2 inainte de gaura rotunda si merge pe dura fosei craniene mijlocii. O asez pe fata dinauntru a osului si trag din nou trunchiul ei.  -> out/rep_zzzzz_mening.pkl
import sys,os,re;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x'];os.environ['ATLAS']='/home/user/w/ex/atlas8/'
from common import *
from citire import S,ia
import trimesh,pickle
from scipy.spatial import cKDTree as KD
exec('def tub('+open('/home/user/w/scripts/nervi2.py').read().split('def tub(')[1].split('def bila(')[0])
from scipy.ndimage import minimum_filter,gaussian_filter
A_=np.asarray;un=lambda v:v/(np.linalg.norm(v,axis=-1,keepdims=True)+1e-9);D={s['id']:s for s in S};M=lambda i:trimesh.Trimesh(A_(ia(D[i])[0],float),A_(ia(D[i])[1]),process=False)
B=trimesh.util.concatenate([M(s['id']) for s in S if re.match('os-(temp|pari|front|occi|sphen)',s['id'])]);P=trimesh.sample.sample_surface(B,3000000,seed=1)[0];C=A_([0,1625.,-10])
def pol(v): d=v-C;r=np.linalg.norm(d,axis=1);u=d/r[:,None];return r,(np.arctan2(u[:,0],u[:,2])+np.pi)*100,np.arcsin(np.clip(u[:,1],-1,1))*100+160,u
r,k,t,_=pol(P);G=np.full((640,330),9e9);np.minimum.at(G,(k.astype(int),t.astype(int)),r);G=minimum_filter(G,3)
R={}
for c in 'sd':
    s=D['ramus-meningeus-nervi-maxillaris-'+c];V,F=ia(s)[:2];V=A_(V,float);W=KD(V);loc=W.query_ball_point(V,1.3);mij=A_([V[q].mean(0) for q in loc])
    q,k,t,u=pol(mij);g=G[k.astype(int),t.astype(int)];ok=(g<1e9)&(u[:,1]>-.42);dis=np.where(ok,np.minimum(0,g-.75-q),0.)
    vec=u*dis[:,None];v2=W.query_ball_point(V,2.2)
    for _ in range(4): vec=A_([vec[q_].mean(0) for q_ in v2])
    N=V+vec
    for _ in range(3): # ce a ramas afara dupa netezire
        W2=KD(N);loc=W2.query_ball_point(N,1.3);m2=A_([N[q_].mean(0) for q_ in loc]);q,k,t,u=pol(m2);g=G[k.astype(int),t.astype(int)];ok=(g<1e9)&(u[:,1]>-.42);e=np.where(ok,np.minimum(0,g-.6-q),0.);w=u*e[:,None];w=A_([w[q_].mean(0) for q_ in loc]);N+=w
    sg=1 if c=='s' else -1;F=A_(F);tine=(N[F][:,:,1]>1597).all(1)&(sg*N[F][:,:,0]>55).all(1);z=np.zeros(len(N),bool);z[np.unique(F[tine])]=1;y0=N[z,1].min();z&=(N[:,1]<y0+.8);P0=N[z].mean(0)
    q_=trimesh.Trimesh(N,F[tine],process=False);cc=trimesh.graph.connected_components(np.vstack([q_.edges,np.array(trimesh.grouping.group_rows(np.round(N,4),require_count=2)).reshape(-1,2)]),min_len=1);mare=np.zeros(len(N),bool)
    for w_ in cc:
        if np.ptp(N[w_],0).max()>=5: mare[w_]=1
    tine&=mare[F].all(1);KS=trimesh.Trimesh(N,F[tine],process=True).split(only_watertight=False);cap=[]
    for k_ in KS:
        if np.ptp(k_.vertices,0).max()<5: continue
        l=np.linalg.norm(k_.vertices-P0,axis=1);cap.append((l.min(),np.ptp(k_.vertices[:,1]),k_.vertices[l<l.min()+.7].mean(0)))
    cap=[q for q in cap if q[0]<9];P0=max(cap,key=lambda q:q[1])[2];alt=[q[2] for q in cap if np.linalg.norm(q[2]-P0)>.5];print('capete',[q.round(0).tolist() for q in [P0]+alt])
    X=A_(ia(D['nervus-maxillaris-'+c])[0],float);X=X[(X[:,2]>24.5)&(X[:,2]<27.5)&(X[:,1]>1575)];A0=X.mean(0)+[sg*.8,0,0]
    e=A_([A0,P0])-C;w_=np.linspace(0,1,60)[:,None];d0,d1=e/np.linalg.norm(e,axis=1)[:,None];u=d0*(1-w_)+d1*w_;u/=np.linalg.norm(u,axis=1)[:,None];L=C+u*100;q,k,t,_=pol(L);g=G[k.astype(int),t.astype(int)]-.75
    r=np.minimum(minimum_filter(g,5),1e3);r0=np.linalg.norm(e,axis=1);r[0]=r0[0];r[-1]=r0[1];r=np.r_[r[:1],gaussian_filter(np.r_[[r[0]]*8,r,[r[-1]]*8],3)[9:-9],r[-1:]];L=C+u*np.minimum(r,np.r_[r0[0],g[1:-1],r0[1]])[:,None]
    L[1:-1]=gaussian_filter(L,(1.5,0),mode='nearest')[1:-1];v,f,_=tub(L,.34,.3,k=10,pas=1.);leg=[]
    for q_ in alt: j_=np.linalg.norm(L-q_,axis=1).argmin();j_=max(0,min(j_,len(L)-6));w1,f1,_=tub(A_([L[j_],(L[j_]+q_)/2,q_]),.3,.26,k=10,pas=.8);f=np.vstack([f,A_(f1)+len(v)]);v=np.vstack([v,w1])
    print(s['id'],'trunchi nou',A0.round(0),'->',P0.round(0),L[::10].round(0).tolist())
    F=F[tine];N=np.vstack([N,v]);F=np.vstack([F,A_(f)+len(V)]);u_,iv=np.unique(F,return_inverse=True);N=N[u_];F=iv.reshape(-1,3);m=trimesh.Trimesh(N,F,process=False)
    R[s['la'].replace(')',''),{'s':'l','d':'r'}[c]]=dict(v=N.astype(np.float32),f=A_(F).astype(np.int32),n=A_(m.vertex_normals).astype(np.float32))
pickle.dump(R,open('/home/user/w/out/rep_zzzzz_mening.pkl','wb'));print(list(R))
