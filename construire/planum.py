# Planum temporale stang: cuta mototolita de 8 mm (resturi din malul de vizavi, lipite in scanare) devine o suprafata neteda prinsa in marginea sanatoasa.
# Peticul trece si peste hotarul cu girusul temporal superior, deci cele doua piese se lucreaza lipite si se taie la loc pe hotar -> out/rep_zzzzzz_v_planum.pkl
import sys,pickle;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *
import trimesh,scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from scipy.sparse.csgraph import connected_components as cc
from scipy.spatial import Delaunay,cKDTree as KD
from perforata import finala,taie,uneste
NUME=('Planum temporale','Gyrus temporalis superior');REP='rep_zzzzzz_v_planum'
def comp(f,n): return cc(sp.coo_matrix((np.ones(f.size),(f.ravel(),np.roll(f,1,1).ravel())),shape=(n,n)),directed=False)[1]
def muchii(f): e=np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]];u,ix,ct=np.unique(np.sort(e,1),axis=0,return_index=True,return_counts=True);return e[ix],ct
def ordine(bo): # marginea ca un sir inchis
    ve={}
    for x,y in bo: ve.setdefault(x,[]).append(y);ve.setdefault(y,[]).append(x)
    assert all(len(q)==2 for q in ve.values()),'marginea se ramifica'
    o=[bo[0][0]];p=None
    while len(o)<len(ve): w=[y for y in ve[o[-1]] if y!=p];p=o[-1];o.append(w[0])
    return np.array(o)
R=[finala(a,'l',REP) for a in NUME];o=[0,len(R[0]['v'])];v=np.vstack([np.asarray(r['v'],float) for r in R]);f=np.vstack([np.asarray(r['f'])+a for r,a in zip(R,o)]);al=np.repeat([0,1],[len(r['f']) for r in R]);ao=np.concatenate([np.asarray(r['ao'],float) for r in R])
_,fi,iv=np.unique(v.round(2),axis=0,return_index=True,return_inverse=True);iv=iv.ravel();V=v[fi].copy();ao=ao[fi];F=iv[f];ok=(F[:,0]!=F[:,1])&(F[:,1]!=F[:,2])&(F[:,0]!=F[:,2]);F=F[ok];al=al[ok];n=len(V);MV=ap(Ti,V)
def seg(P,a,b): a=np.array(a);b=np.array(b);t=np.clip((P-a)@(b-a)/((b-a)@(b-a)),0,1);return np.linalg.norm(P-(a+t[:,None]*(b-a)),axis=1)
def zona(r1,r2):
    fz=(seg(MV,[-60.,-36,18],[-68.3,-36.2,20.6])<r1)|(seg(MV,[-67.5,-36.5,20.5],[-69.5,-37,19.5])<r2);k=np.where(fz[F].all(1))[0];l=comp(F[k],n)[F[k][:,0]];q=np.bincount(l).argmax();sc=k[l==q]
    while True: # varfuri prin care peticul doar se atinge cu el insusi: se scot si fetele din jur
        e,ct=muchii(F[sc]);b=e[ct==1].ravel();u,c=np.unique(b,return_counts=True);rau=u[c>2]
        if len(rau)==0: break
        sc=np.union1d(sc,np.where(np.isin(F,rau).any(1))[0])
    # insulele lasate in mijloc intra si ele
    e,ct=muchii(F[sc]);b=e[ct==1];lb=cc(sp.coo_matrix((np.ones(len(b)),(b[:,0],b[:,1])),shape=(n,n)),directed=False)[1];return sc,b,lb
sc,bo,lb=zona(3.4,3.4);bu=[(int((lb[bo[:,0]]==x).sum()),MV[bo[lb[bo[:,0]]==x][:,0]].mean(0).round(1).tolist()) for x in np.unique(lb[bo[:,0]])];print('fete scoase',len(sc),'din piese',np.bincount(al[sc]),'bucle',bu)
if __name__=='__main__':
    x=lb[bo[:,0]];bo=bo[x==np.bincount(x).argmax()];B=ordine(bo)
    if not any((bo==(B[0],B[1])).all(1)): B=B[::-1] # acelasi sens ca fetele scoase
    P=V[B];s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(np.r_[P,P[:1]],axis=0),axis=1))];th=2*np.pi*s[:-1]/s[-1];C=np.c_[np.cos(th),np.sin(th)];Rm=s[-1]/2/np.pi;pas=.75/Rm
    G=np.array([(x+(j%2)*pas/2,y) for j,y in enumerate(np.arange(-1,1,pas*.866)) for x in np.arange(-1,1.01,pas)]);G=G[np.linalg.norm(G,axis=1)<1-pas*.6];p2=np.r_[C,G];t=Delaunay(p2).simplices;x_=p2[t[:,1]]-p2[t[:,0]];y_=p2[t[:,2]]-p2[t[:,0]];ar=x_[:,0]*y_[:,1]-x_[:,1]*y_[:,0];t=t[np.abs(ar)>1e-9];ar=ar[np.abs(ar)>1e-9];t[ar<0]=t[ar<0][:,::-1]
    ids=np.r_[B,n+np.arange(len(G))];Vn=np.r_[V,np.zeros((len(G),3))];nf=ids[t];rest=np.delete(F,sc,0);ar_=np.delete(al,sc);Fn=np.r_[rest,nf];N_=len(Vn);lib=np.arange(n,N_)
    A=sp.coo_matrix((np.ones(6*len(Fn)),(np.r_[Fn.ravel(),np.roll(Fn,1,1).ravel()],np.r_[np.roll(Fn,1,1).ravel(),Fn.ravel()])),shape=(N_,N_)).tocsr();A.data[:]=1;gr=np.asarray(A.sum(1)).ravel();Lp=(sp.identity(N_)-sp.diags(1/np.maximum(gr,1))@A).tocsr()
    def rez(M_,lib,X): fx=np.setdiff1d(np.arange(N_),lib);y=X.copy();y[lib]=spsolve(M_[lib][:,lib].tocsc(),-(M_[lib][:,fx]@X[fx])).reshape(y[lib].shape);return y
    Vn=rez(Lp,lib,Vn);e,ct=muchii(Fn);marg=np.unique(e[ct==1]);inel=np.union1d(lib,B)
    inel=np.setdiff1d(inel,marg);Vn=rez((Lp.T@Lp).tocsr(),inel,Vn) # marginea se asaza si ea, apoi totul iese lin din ce este in jur
    a_=rez(Lp,lib,np.r_[ao,np.zeros(len(G))][:,None])[:,0]
    # hotarul dintre cele doua piese, neted, intre punctele in care intra in petic
    w0=np.bincount(rest[ar_==0].ravel(),minlength=N_)>0;w1=np.bincount(rest[ar_==1].ravel(),minlength=N_)>0;h=np.zeros(N_);h[B]=w1[B]*1.-w0[B]*1.;h=rez(Lp,lib,h[:,None])[:,0]
    Tn=trimesh.Trimesh(Vn,Fn,process=False);nn=np.asarray(Tn.vertex_normals);x=Tn.face_adjacency_angles;y=Tn.vertices[Tn.face_adjacency_edges].mean(1);ap_=KD(Vn[lib]).query(y)[0]<1.5
    print('petic',len(nf),'puncte noi',len(G),'unghi max',np.degrees(x[ap_].max()).round(),'peste 50:',(x[ap_]>np.radians(50)).sum(),'margini mutate cu',np.linalg.norm(Vn[:n]-V,axis=1).max().round(2),'euler',len(np.unique(Fn))-len(ct)+len(Fn),'margine deschisa',(ct==1).sum())
    for i in np.where(ap_&(x>np.radians(50)))[0][:12]: print('   ',ap(Ti,y[i][None])[0].round(1),int(np.degrees(x[i])))
    D={};pp=taie(Vn,nf,dict(n=nn,ao=a_),h)
    for q in (0,1):
        g=rest[ar_==q];u,i=np.unique(g,return_inverse=True);r=uneste(dict(v=Vn[u],f=i.reshape(-1,3),n=nn[u],ao=a_[u]),pp[q]);r['n']=r['n']/np.maximum(np.linalg.norm(r['n'],axis=1,keepdims=True),1e-9);D[(NUME[q],'l')]={k:(x.astype(np.float32) if k!='f' else x) for k,x in r.items()};print(NUME[q],len(R[q]['f']),'->',len(r['f']))
    pickle.dump(D,open(W+'out/'+REP+'.pkl','wb'))
