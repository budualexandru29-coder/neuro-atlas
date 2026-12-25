# Trunchiul cu relief: camp (rel2) -> suprafata, impartita in partile vechi si in reliefurile cu nume -> out/rel_bs.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
from taieturi import *
from ex_cx import split,adj
from skimage.measure import marching_cubes
import fast_simplification as fs
unit=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9)
Q=np.load(X+'rel2.npz');D=Q['D'].astype(np.float32);o=Q['o'];H=.2;TR={k[2:]:Q[k] for k in Q.files if k[:2]=='u_'}
D=np.pad(D,2,constant_values=-6);o=o-2*H;v,t,_,_=marching_cubes(D,0.);t=t.astype(np.int64)
c=connected_components(adj(len(v),t),directed=False)[1];t=t[c[t[:,0]]==np.bincount(c).argmax()];u,t=np.unique(t,return_inverse=True);v=v[u];t=t.reshape(-1,3)
v,t=fs.simplify(v.astype(np.float32),t.astype(np.int32),target_count=230000,agg=4);t=t.astype(np.int64);say('fete',len(t))
g=gf(D,.7);nz=unit(-np.stack([mc(np.gradient(g,axis=a),v.T,order=1) for a in range(3)],1)) # spre exterior
I=(D>0).astype(np.float32);oc=lambda s,d:mc(gf(I,s/H),(v+nz*d/H).T,order=1);ao=1-np.clip((oc(.7,.45)-.30)*1.5,0,1)*.45-np.clip((oc(1.7,1.1)-.36)*1.4,0,1)*.45
p=v[:,::-1]*H+o;n=nz[:,::-1]
if (np.cross(p[t[:,1]]-p[t[:,0]],p[t[:,2]]-p[t[:,0]])*n[t[:,0]]).sum()<0: t=t[:,::-1]
# ---------- regiuni
q=np.load(X+'bs_vechi.npz');Vv,Lv=q['V'],q['L'];baza={'mesencephalon':0,'pons':1,'medulla-oblongata':2} # impartirea in mezencefal, punte, bulb si picioarele pedunculare: cea dinainte
k=np.isin(Lv,list(baza));l=np.array([baza.get(a,-1) for a in Lv[k]])[cKDTree(Vv[k]).query(p)[1]];k2=np.char.startswith(Lv,'basis');dB=cKDTree(Vv[k2]).query(p)[0];dM=cKDTree(Vv[k]).query(p)[0]
NUME=[('Mesencephalon','m'),('Pons','m'),('Medulla oblongata','m')];x,y,z=p.T;ax=np.abs(x);ny=n[:,1];cy=np.interp(z,[-70,-62,-55,-47],[-43,-41.5,-39.5,-37.5]);ang=np.degrees(np.arctan2(ax,y-cy))
def la(nume,q,m=None): # marcheaza regiunea; pe ambele parti daca m este None
    for sd,k in((('l',x<0),('r',x>=0)) if m is None else (('m',np.ones(len(x),bool)),)): NUME.append((nume,sd));l[q&k]=len(NUME)-1
tr=lambda k:TR[k+'d'][np.argsort(TR[k+'d'][:,2])]
at=lambda k,c:np.interp(z,tr(k)[:,2],tr(k)[:,c]) # coordonata santului la inaltimea fiecarui punct
an=lambda k:np.degrees(np.arctan2(at(k,0),at(k,1)-np.interp(z,[-70,-62,-55,-47],[-43,-41.5,-39.5,-37.5])))
d=lambda k:np.minimum(cKDTree(TR[k+'d']).query(p)[0],cKDTree(TR[k+'s']).query(p)[0])
bulb=l==2
la('Basis pedunculi',(l==0)&(dB<dM))
la('Pyramis medullae oblongatae',(ang<an('preolivar'))&(z<-46.8)&(z>-60)&(y>-37.5)&(y<-28))
la('Oliva',(ang>=an('preolivar'))&(ang<an('postolivar'))&(z<-46.8)&(z>-60.6)&(ax>4))
la('Decussatio pyramidum',(ax<2.6)&(z<=-59.4)&(z>-63.6)&(y>cy),1)
la('Fossa interpeduncularis',(l==0)&(ax<4.6)&(y>-24)&(z<-9)&(z>-21.5),1)
la('Sulcus basilaris pontis',(l==1)&(ax<1.7)&(ny>.3)&(z<-21.5)&(z>-46.3),1)
la('Lamina tecti mesencephali',(z>-16)&(np.minimum(d('col_sup'),d('col_inf'))<4.6)&(y<-29.5)|(z>-15)&(y<-31)&(ax<4),1)
podea=(ny<.1)&(y<-33)&(y>-47.6);xl=at('limitans',0);med=podea&(ax<xl)&(cKDTree(np.concatenate([TR['median_fosa'],TR['limitansd'],TR['limitanss']])).query(p)[0]<2.6)
la('Eminentia medialis',med&(z<-21.5)&(z>-46))
la('Area vestibularis',podea&(ax>=xl)&(z<-33.5)&(z>-47.5)&(d('vestibular')<3.4)&(ax<9))
la('Colliculus facialis',med&(z<-35)&(z>-41.2)&(d('facial')<2.1))
la('Striae medullares ventriculi quarti',podea&(z<-41.4)&(z>-46)&(ax<9)&((ax<xl)&med|(d('vestibular')<4.2)&(ax>=xl)),1)
la('Trigonum nervi hypoglossi',med&(z<=-46)&(z>-54)&(d('hipoglos')<=d('vag')))
la('Trigonum nervi vagi',med&(z<=-46)&(z>-54.6)&(d('hipoglos')>d('vag')))
la('Area postrema',(z<=-53.8)&(z>-55.6)&(ax<2.2)&(y<-44))
xi,xp=at('intermediar',0),at('posterolateral',0);sp=(y<-43)&(ny<.35)
la('Tuberculum gracile',sp&(z<=-55.4)&(z>-61.5)&(ax<xi))
la('Tuberculum cuneatum',sp&(z<=-53.6)&(z>-60.8)&(ax>=xi)&(ax<xp))
la('Tuberculum trigeminale',(z<=-55)&(z>-63)&(ax>=np.minimum(xp,99))&(ang>an('postolivar')+14)&(y<-41.5)&(ax>4.5))
R=len(NUME);S_=np.zeros((len(p),R),np.float32);S_[np.arange(len(p)),l]=1;a=adj(len(p),t);Mx=sp_=None
import scipy.sparse as sp
Mx=sp.diags(1/np.maximum(np.asarray(a.sum(1)).ravel(),1)).astype(np.float32)@a
for _ in range(14): S_=.3*S_+.7*(Mx@S_)
lab=S_.argmax(1)
for _ in range(8): # insulele trec la vecini
    e=a.tocoo();k=lab[e.row]==lab[e.col];nc,cc=connected_components(sp.csr_matrix((np.ones(k.sum()),(e.row[k],e.col[k])),a.shape),directed=False);sz=np.bincount(cc);mx=np.zeros(R);fi=np.zeros(nc,int);fi[cc]=lab;np.maximum.at(mx,fi,sz);bad=sz[cc]<mx[lab]*.999
    if not bad.any(): break
    S_[bad,lab[bad]]=0;S_[bad]=.2*S_[bad]+(Mx@S_)[bad]+1e-9*(Mx@Mx@S_)[bad];lab=S_.argmax(1)
vb=mni(p);nb=unit(n@T[:3,:3].T);V2,F2,L2=split(vb,t,np.c_[nb,ao],S_,lab);out={}
for i,(nm,sd) in enumerate(NUME):
    u,ix=np.unique(F2[L2==i],return_inverse=True);out[nm,sd]=dict(v=V2[u,:3],f=ix.reshape(-1,3),n=unit(V2[u,3:6]),ao=np.clip(V2[u,6],.08,1),fid='S');say(nm,sd,len(ix)//3)
pickle.dump(out,open(W+'out/rel_bs.pkl','wb'));np.savez(X+'rel3.npz',p=p,t=t,n=n,l=lab,ao=ao)
# ---------- controlul nucleilor: cat din fiecare iese prin suprafata noua
for s in S:
    if s['g'] in('bn','cn','wk','wp','wa') and not s.get('ln'):
        P=ap(Ti,ia(s)[0]);k=(P>o+1).all(1)&(P<o+H*np.array(D.shape[::-1])-1).all(1);q=mc(D,((P[k]-o)/H).T[::-1],order=1)
        if len(q) and (q<.0).mean()>.01 and s['g'] in('bn','cn'): print('iese',s['id'],round((q<0).mean()*100,1),'%',q.min().round(2))
