# Suprafata cerebelului: (1) fetele prin care pedunculii intra in cerebel sunt substanta alba, nu scoarta de lobul; (2) amigdalele si peretii vallecula tin de emisfere, nu de vermis;
# (3) nodulul se opreste la fisura de deasupra uvulei; (4) hotarele dintre lobuli sunt netede, fara zimti si fara aschii -> out/rep_zzz_cerebel.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts')
from common import *
from ex_cx import split,adj
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components as cc
from scipy.ndimage import map_coordinates as mc
from scipy.spatial import cKDTree
R0=pickle.load(open(W+'out/rep_c.pkl','rb'));K=[k for k in R0 if 'obul' in k[0]];un=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9)
V=[];A=[];F=[];LF=[];k0=0
for i,k in enumerate(K): r=R0[k];V.append(r['v']);A.append(np.c_[r['n'],r['ao']]);F.append(np.asarray(r['f'],np.int64)+k0);LF+=[i]*len(r['f']);k0+=len(r['v'])
V=np.concatenate(V);A=np.concatenate(A);F=np.concatenate(F);LF=np.array(LF)
_,ix,iv=np.unique(np.round(V,3),axis=0,return_index=True,return_inverse=True);iv=iv.ravel();v=V[ix];at=A[ix];f=iv[F];ok=(f[:,0]!=f[:,1])&(f[:,1]!=f[:,2])&(f[:,0]!=f[:,2]);f=f[ok];LF=LF[ok]
e=np.sort(np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]],1);c=np.unique(e,axis=0,return_counts=True)[1];print('varfuri',len(v),'fete',len(f),'muchii libere',(c==1).sum(),'multiple',(c>2).sum())
p=ap(Ti,v);n=un(ap(Ti,v+at[:,:3])-p);x,y,z=p.T;a=adj(len(v),f);M=sp.diags(1/np.maximum(np.asarray(a.sum(1)).ravel(),1)).astype(np.float32)@a
U=np.load(W+'ex/u200.npy',mmap_mode='r');O=np.array([-98.05,-134.05,-72.05]);j0=int((-105-O[1])/.2);i0=int((-70-O[0])/.2);B=np.asarray(U[:360,j0:j0+460,i0:i0+720]);o=O+[i0*.2,j0*.2,0]
I1=np.mean([mc(B,((p-n*d-o)/.2)[:,::-1].T,order=1,mode='nearest',output=np.float32) for d in(.8,1.2,1.6,2.)],0);
from scipy.ndimage import gaussian_filter as gf,maximum_filter
b_=B[::5,::5,::5].astype(np.float32);b_=gf(b_,.6);b_[b_>235]=0;k_=((b_>.8*maximum_filter(b_,25))&(b_>120)).astype(np.float32);sc_=gf(b_*k_,9)/np.maximum(gf(k_,9),1e-4);I1=I1/mc(sc_,((p-o)/1.)[:,::-1].T,order=1,mode='nearest');print('raport',np.percentile(I1,[5,20,50,80,95]).round(2));w=I1.copy()
for _ in range(14): w=.4*w+.6*(M@w)
# scoruri: partea din fetele vecine
S=np.zeros((len(v),len(K)+1),np.float32)
for i in range(3): np.add.at(S,(f[:,i],LF),1)
S/=np.maximum(S.sum(1,keepdims=True),1);lab=S.argmax(1);ID={k:i for i,k in enumerate(K)};g=lambda q,s:next(i for k,i in ID.items() if k[0].startswith('Lobulus '+q+' ') and k[1]==s)
print(K)
xm=np.interp(y,[-80,-68,-62,-56],[-2.2,-2.2,-1.,-1.]);hem=lambda q:np.where(x<xm,g(q,'l'),g(q,'r'));L2=lab.copy()
for q,zl in(('VIIIB',-49.5),('IX',-47.5)):
    m=(L2==g(q,'v'))&(z<zl);L2[m]=hem(q)[m];print(q,'din vermis in emisfere',m.sum())
m=(L2==g('IX','v'))&(z>-36.3)&(y>-58);L2[m]=g('X','v');m2=(L2==g('X','v'))&(z<-36.3);L2[m2]=g('IX','v');print('nodul/uvula',m.sum(),m2.sum())
m=np.isin(L2,[g('X','l'),g('X','r')])&(abs(x)<8)&(y<-40);L2[m]=np.where(z[m]>-36.3,g('X','v'),np.where(x[m]<0,g('IX','l'),g('IX','r')));print('aschii X',m.sum())
br=np.isin(L2,[g('IX','l'),g('IX','r')])&(abs(x)>13.5);r=np.flatnonzero(~br);L2[br]=L2[r[cKDTree(p[r]).query(p[br])[1]]];print('brate IX',br.sum())
# santul dintre crus II si VIIB urca spre mijloc pana la z=-38 (citit pe planurile sagitale, vermis.py)
m=(L2==g('VIIA, crus II','v'))&(abs(x)<3.2)&(z<np.interp(abs(x),[0,1.5,3.2],[-38,-40.3,-43.4]))&(z>-48);L2[m]=g('VIIB','v');print('crus II -> VIIB',m.sum())
# fetele albe ale pedunculilor (luminozitatea raportata la scoarta din jur)
PR=.80
alb=(w<PR)&(abs(x)<27)&(y>-56)&(z>-46)&(z<-13);c,l=cc(a[alb][:,alb],directed=False);q=np.bincount(l);idx=np.flatnonzero(alb);t=np.zeros(len(v),bool)
for i in np.argsort(-q)[:8]:
    s=idx[l==i];print('alb',q[i],p[s].mean(0).round(1),p[s].min(0).round(1),p[s].max(0).round(1))
    if q[i]>600: t[s]=True
t&=~((abs(x)>19.5)&(z<-38));L2[t]=len(K);nk=len(K)+1
def buc(l): # piesele fiecarei etichete; cele mici trec la vecinul cu care au cel mai mult hotar
    e=a.tocoo()
    for it in range(4):
        s=l[e.row]==l[e.col];_,c=cc(sp.coo_matrix((np.ones(s.sum()),(e.row[s],e.col[s])),a.shape),directed=False);z_=np.bincount(c);et=np.zeros(len(z_),int);et[c]=l;mx=np.zeros(nk,int);np.maximum.at(mx,et,z_);mic=z_<np.maximum(.12*mx[et],60)
        if not mic.any(): break
        h=mic[c[e.row]]&(l[e.col]!=l[e.row]);H=sp.coo_matrix((np.ones(h.sum()),(c[e.row[h]],l[e.col[h]])),(len(z_),nk)).toarray();nou=np.where(H.sum(1)>0,H.argmax(1),et);l=np.where(mic[c],nou[c],l)
    return l
L2=buc(L2);S=np.zeros((len(v),nk),np.float32);S[np.arange(len(v)),L2]=1
for _ in range(26): S=.3*S+.7*(M@S)
l3=buc(S.argmax(1));S[np.arange(len(v)),l3]+=.0;bad=S.argmax(1)!=l3;S[bad]=0;S[bad,l3[bad]]=1
V2,F2,L_=split(v,f,at,S,l3);lb=sorted({k[0] for k in K});li=np.array([lb.index(k[0]) for k in K]+[-1])[L_];mn=np.full(len(V2),99);mx=np.full(len(V2),-1);z_=li>=0
for i in range(3): np.minimum.at(mn,F2[z_,i],li[z_]);np.maximum.at(mx,F2[z_,i],li[z_])
lim=mx>mn;R={}
for k in range(nk):
    q=F2[L_==k];w_,i=np.unique(q,return_inverse=True);r=dict(v=V2[w_,:3],f=i.reshape(-1,3),n=un(V2[w_,3:6]),ao=np.clip(V2[w_,6],.05,1),lim=lim[w_])
    ar=np.linalg.norm(np.cross(r['v'][r['f'][:,1]]-r['v'][r['f'][:,0]],r['v'][r['f'][:,2]]-r['v'][r['f'][:,0]]),axis=1).sum()/2;print('alb' if k==len(K) else K[k],len(r['v']),round(ar))
    if k<len(K): R[K[k]]=r
    else: alb_=r
cm=pickle.load(open(W+'out/rep_x.pkl','rb'))[('Corpus medullare cerebelli, arbor vitae','m')];k0=len(cm['v'])
R[('Corpus medullare cerebelli, arbor vitae','m')]=dict(v=np.r_[cm['v'],alb_['v']],f=np.r_[np.asarray(cm['f'],np.int64),alb_['f']+k0],n=np.r_[cm['n'],alb_['n']],ao=None)
pickle.dump(alb_,open(W+'out/cbl_alb.pkl','wb'));pickle.dump(R,open(W+'out/rep_zzz_cerebel.pkl','wb'))
