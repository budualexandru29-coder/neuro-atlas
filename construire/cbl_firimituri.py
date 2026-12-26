# Trei varfuri ale substantei albe a cerebelului strapungeau fata lobulilor langa pedunculul cerebelos mijlociu drept, la (17,-38,-48), ca niste firimituri albe, iar alte 31 la capatul taiat al pedunculilor cerebelosi superiori: varfurile din afara se trag la 0,3 mm sub suprafata.
# La capetele taiate ale pedunculilor superiori triunghiurile mari treceau de pe un perete pe altul prin adancitura puntii: acolo reteaua se indeseste si se trage inauntrul suprafetei inchise a cerebelului.
# -> out/rep_zzzzzz_zc_cbl.pkl     python3 cbl_firimituri.py (dupa punte_lobuli.py) ; apoi pack.py
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *;from scipy.spatial import cKDTree
MD=('Corpus medullare cerebelli, arbor vitae','m');R=pickle.load(open(W+'out/rep_zzzzzz_zb_punte.pkl','rb'));na=len(pickle.load(open(W+'out/cbl_alb2.pkl','rb'))['v']);r=dict(R[MD]);v=np.asarray(r['v'],float).copy();n0=len(v)-na
z=np.load(W+'ex/cbl3_punte.npz');P=z['v'].astype(float);P=ap(Ti,P) if np.abs(P).max()>300 else P;F=z['f'].astype(np.int64);fn=np.cross(P[F[:,1]]-P[F[:,0]],P[F[:,2]]-P[F[:,0]]);n1=np.stack([np.bincount(F.ravel(),np.repeat(fn[:,k],3),len(P)) for k in range(3)],1);n1/=np.maximum(np.linalg.norm(n1,axis=1,keepdims=True),1e-9);n1*=np.sign(np.einsum('ij,ij->',fn,P[F].mean(1)-P.mean(0)))
p=ap(Ti,v[:n0]);k=np.flatnonzero((np.linalg.norm(p-[17,-38,-48.5],axis=1)<6)|(np.abs(p[:,0])<14)&(p[:,1]>-47)&(p[:,1]<-35)&(p[:,2]>-33)&(p[:,2]<-14));T3=cKDTree(P)
def semn(q): d,j=T3.query(q,k=6);w=1/(d+.05);m=(n1[j]*w[...,None]).sum(1);return (np.einsum('ijk,ijk->ij',q[:,None]-P[j],n1[j])*w).sum(1)/w.sum(1),m/np.linalg.norm(m,axis=1,keepdims=True)
for _ in range(3):
    e,m=semn(p[k]);s=np.maximum(e+.3,0);print('varfuri mutate',int((s>0).sum()),'cel mult',s.max().round(2),'mm; afara raman',int((e>0).sum()));p[k]-=m*s[:,None]
from hd_scrie import taietura;from scipy.ndimage import distance_transform_edt as edt,gaussian_filter as gf,map_coordinates as mc;import scipy.sparse as sp
f=np.asarray(r['f'],np.int64);fa=(f>=n0).all(1);g=f[~fa];nr=np.asarray(r['n'],float)[:n0];H=.2;o=np.array([-11.,-49.,-34.]);N=np.array([111,61,81]);V=np.zeros(N[::-1],bool)
for i in range(N[2]):
    m=taietura(P,F,2,0,1,o[2]+i*H,N[0],N[1],o[0],o[1],H)
    if m is not None: V[i]=m
ye=lambda z_:-41.5+(np.clip(z_,-34,-19)+21)*.35;D=gf(((edt(V)-edt(~V))*H).astype(np.float32),1.);G=np.stack(np.gradient(D,H)[::-1],-1);la=lambda A_,q:mc(A_,((q-o)/H)[:,::-1].T,order=1,mode='nearest');ra=lambda t_:np.clip(t_,0,1);pond=lambda q:ra(np.abs(q[:,0])-1.2)*ra((np.interp(q[:,2],[-31.,-27.,-24.,-21.],[8.,7.2,6.4,5.6])-np.abs(q[:,0]))/.8)*ra((q[:,1]+46.8)/1.2)*ra((-39.5-q[:,1])/.5)*ra((q[:,2]+29.6)/1.6)*ra(-20-q[:,2]);loc=lambda q:pond(q)>0
bun=lambda q:np.minimum(la(D,q),(ye(q[:,2])-q[:,1])/1.06) # cat de adanc este punctul in cerebel si in spatele capatului taiat
def rau(p,g): c=(p[g].mean(1)[:,None]+p[g][:,:,None].mean(2)*0+p[g])/2;c=np.concatenate([p[g].mean(1),(p[g[:,0]]+p[g[:,1]])/2,(p[g[:,1]]+p[g[:,2]])/2,(p[g[:,2]]+p[g[:,0]])/2]);b=(bun(c)<.12)&loc(c);return b.reshape(4,-1).any(0)
zon=loc(p[g].mean(1));u=np.unique(g[zon]);vec=np.zeros(len(p),bool);vec[u]=True;print('capete: triunghiuri care ies',int(rau(p,g).sum()),'din',int(zon.sum()))
for _ in range(5): # indesire: laturile lungi din zona se taie la mijloc, la fel in ambele triunghiuri
    e=np.sort(np.r_[g[:,[0,1]],g[:,[1,2]],g[:,[2,0]]],1);le=np.linalg.norm(p[e[:,0]]-p[e[:,1]],axis=1);tz=np.tile(loc(p[g].mean(1)),3);eu,ie=np.unique(e,axis=0,return_inverse=True);ie=ie.ravel();t_=np.zeros(len(eu),bool);t_[ie[tz&(le>.4)]]=True
    if not t_.any(): break
    nou=np.full(len(eu),-1);nou[t_]=len(p)+np.arange(t_.sum());p=np.r_[p,p[eu[t_]].mean(1)];nr=np.r_[nr,nr[eu[t_]].mean(1)];m=nou[ie].reshape(3,-1).T;T_=[]
    for (a,b,c),(ab,bc,ca) in zip(g[(m>=0).any(1)],m[(m>=0).any(1)]):
        po=[a]+([ab] if ab>=0 else [])+[b]+([bc] if bc>=0 else [])+[c]+([ca] if ca>=0 else []);n_=len(po)
        if n_==6: T_+=[[a,ab,ca],[ab,b,bc],[ca,bc,c],[ab,bc,ca]]
        elif n_==4: j=[i for i,q in enumerate(po) if q in(ab,bc,ca) and q>=0][0];T_+=[[po[j],po[(j+1)%4],po[(j+2)%4]],[po[j],po[(j+2)%4],po[(j+3)%4]]]
        else: j=[i for i,q in enumerate(po) if q in(a,b,c) and po[i-1] in(ab,bc,ca) and po[(i+1)%5] in(ab,bc,ca)][0];w=po[j:]+po[:j];T_+=[[w[0],w[1],w[4]],[w[1],w[2],w[3]],[w[1],w[3],w[4]]]
    g=np.r_[g[(m<0).all(1)],np.array(T_)]
e=np.r_[g[:,[0,1]],g[:,[1,2]],g[:,[2,0]]];A=sp.csr_matrix((np.ones(2*len(e)),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),(len(p),)*2);A.data[:]=1;A=sp.diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A;p0=p.copy();mb=np.zeros(len(p))
for it in range(60):
    k=np.flatnonzero(loc(p));q=p[k];wq=pond(q)[:,None];d=la(D,q);s=np.maximum(.3-d,0);n_=np.stack([la(G[...,a],q) for a in range(3)],1);n_/=np.maximum(np.linalg.norm(n_,axis=1,keepdims=True),1e-6);q=q+wq*n_*np.minimum(s,.3)[:,None];t=np.maximum(q[:,1]-ye(q[:,2])+.3,0);q[:,1]-=wq[:,0]*np.minimum(t,.3);p[k]=q;mb=np.maximum(mb,(np.linalg.norm(p-p0,axis=1)>.02)*1.)
    if it<50: w=np.minimum(1,A@(A@mb)*2)[:,None]*pond(p)[:,None];p=p+.4*w*(A@p-p) # neted unde s-a miscat
print('capete: varfuri',n0,'->',len(p),'mutate',int(mb.sum()),'cel mult',np.linalg.norm(p-p0,axis=1).max().round(2),'mm; ies',int(rau(p,g).sum()))
pb=ap(T,p);fn=np.cross(pb[g[:,1]]-pb[g[:,0]],pb[g[:,2]]-pb[g[:,0]]);nn=np.stack([np.bincount(g.ravel(),np.repeat(fn[:,a],3),len(p)) for a in range(3)],1);nn/=np.maximum(np.linalg.norm(nn,axis=1,keepdims=True),1e-9);sg=np.sign(np.einsum('ij,ij->',nn[:n0],nr[:n0]));k=(np.linalg.norm(p-p0,axis=1)>.02)|(np.arange(len(p))>=n0);nr[k]=nn[k]*sg
v=np.r_[ap(T,p),v[n0:]];r['n']=np.r_[nr,np.asarray(r['n'],float)[n0:]].astype(np.float32);r['f']=np.r_[g,f[fa]-n0+len(p)];r['lim']=None if r.get('lim') is None else np.zeros(len(v),bool)
r['v']=v.astype(np.float32);pickle.dump({MD:r},open(W+'out/rep_zzzzzz_zc_cbl.pkl','wb'))
