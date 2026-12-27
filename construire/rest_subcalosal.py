# Un rest de foaie de scoarta (circa 8 mm2) ramas in interiorul nucleului accumbens drept, la (12,7,-11), unde nici scanarea, nici sectiunile nu au scoarta: triunghiurile din acel loc se scot din piesele de care tin
# (pack.py le alipea ariei subcaloase).       -> out/rep_zzzzzz_zd_rest.pkl     python3 rest_subcalosal.py ; apoi pack.py
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *;import glob
F={}
for r in pickle.load(open(W+'out/b_cortex.pkl','rb')): F[(r['la'],r['side'])]=r
for p in sorted(glob.glob(W+'out/rep_*.pkl')):
    if 'zd_rest' in p: continue
    for k,r in pickle.load(open(p,'rb')).items():
        if k!='noi' and k in F and r and r.get('v') is not None: F[k]=r
R={}
for k in F:
    if k[1]!='r': continue
    r=F[k];p=ap(Ti,np.asarray(r['v'],float));f=np.asarray(r['f'],np.int64);c=p[f].mean(1);q=(c[:,0]>11)&(c[:,0]<15.4)&(c[:,1]>4.2)&(c[:,1]<8.6)&(c[:,2]>-15.05)&(c[:,2]<-9)
    if not q.any(): continue
    a=np.linalg.norm(np.cross(p[f[:,1]]-p[f[:,0]],p[f[:,2]]-p[f[:,0]]),axis=1)/2;g=f[~q];u,ix=np.unique(g,return_inverse=True);n_=len(p);print(k,'scos',a[q].sum().round(1),'mm2 din',a.sum().round(1))
    R[k]={b:np.asarray(r[b])[u] for b in('v','n','ao','lim') if r.get(b) is not None and len(r[b])==n_};R[k]['f']=ix.reshape(-1,3).astype(np.asarray(r['f']).dtype)
# in stanga, o limba a ariei subcaloase intra pana in insula (x < -14 mm). Partea ei din insula (x < -24,3) trece la santul circular; fasia de 0,3 mm care o lega de aria subcaloasa, pe marginea scoartei, sta lipita de substanta
# perforata anterioara, care are forma ei, asa ca se scoate; petele de langa santul olfactiv trec la el. Fetele de taietura urmeaza aceeasi impartire: taieturi_limba.py
import scipy.sparse as sp;from scipy.sparse.csgraph import connected_components as cc
KA,KS,KO=[(k,'l') for k in('Area subcallosa','Sulcus circularis insulae, pars anterior','Sulcus olfactorius')];X1,X2=-14.,-24.3
def alege(r_,m): u,ix=np.unique(np.asarray(r_['f'],np.int64)[m],return_inverse=True);n_=len(r_['v']);return {b:np.asarray(r_[b])[u] for b in('v','n','ao','lim') if r_.get(b) is not None and len(r_[b])==n_}|{'f':ix.reshape(-1,3)}
def cen(r_): return ap(Ti,np.asarray(r_['v'],float))[np.asarray(r_['f'],np.int64)].mean(1)
def arie(r_): t=np.asarray(r_['v'],float)[r_['f']];return np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1).sum()/2
def taie(r_,x0): # triunghiurile care trec prin planul x = x0 se impart pe plan, ca marginea sa fie dreapta
    x=ap(Ti,np.asarray(r_['v'],float))[:,0]-x0;f=np.asarray(r_['f'],np.int64);k=(x[f].min(1)<-1e-3)&(x[f].max(1)>1e-3);A_={b:list(np.asarray(r_[b])) for b in r_ if b!='f'};out=[f[~k]]
    for t in f[k]:
        s=np.sign(np.where(np.abs(x[t])<1e-3,0,x[t]));i=[j for j in range(3) if s[j]!=0 and (s==s[j]).sum()==1];i=i[0];t=np.roll(t,-i);s=np.roll(s,-i);m=[]
        for j in(1,2):
            if s[j]==0: m.append(t[j]);continue
            w=x[t[0]]/(x[t[0]]-x[t[j]]);m.append(len(A_['v']))
            for b in A_: q_=np.asarray(A_[b][t[0]],float)*(1-w)+np.asarray(A_[b][t[j]],float)*w;A_[b].append(q_/(np.linalg.norm(q_)+1e-9) if b=='n' else q_)
        out.append([[t[0],m[0],m[1]]]+([[m[0],t[1],t[2]],[m[0],t[2],m[1]]] if s[1] and s[2] else [[m[0],t[1],t[2]]] if s[1] else [[m[1],t[1],t[2]]]))
    g=np.concatenate([np.asarray(o_,np.int64).reshape(-1,3) for o_ in out]);return {b:np.asarray(A_[b],np.asarray(r_[b]).dtype) for b in A_}|{'f':g}
def lipeste(y,x): y=alege(y,np.ones(len(y['f']),bool));return {b:np.concatenate([np.asarray(y[b]),np.asarray(x[b])+(len(y['v']) if b=='f' else 0)]) for b in y if b in x}
r=taie(alege(F[KA],np.ones(len(F[KA]['f']),bool)),X2);c=cen(r);jos=c[:,2]<-18.5;q=c[:,0]<X1;ci=q&((c[:,0]<X2)|(jos&(c[:,0]<-22.7)));ol=q&jos&~ci;ci&=~((c[:,0]<-25)&(c[:,1]>4.85)&(c[:,2]>-18.15)&(c[:,2]<-16.5));fs=q&~ci&~ol # fara gatul buzunarului inchis din tesut
R[KA]=alege(r,~q);R[KS]=lipeste(F[KS],alege(r,ci));R[KO]=lipeste(F[KO],alege(r,ol));print('limba stanga: la santul circular',arie(alege(r,ci)).round(1),'la santul olfactiv',arie(alege(r,ol)).round(1),'fasia scoasa',arie(alege(r,fs)).round(1),'mm2')
t=R[KS];f=np.asarray(t['f'],np.int64);g=np.unique(np.round(ap(Ti,np.asarray(t['v'],float)),2),axis=0,return_inverse=True)[1].ravel()[f];l=cc(sp.coo_matrix((np.ones(2*len(g)),(np.r_[g[:,0],g[:,1]],np.r_[g[:,1],g[:,2]])),(g.max()+1,)*2),directed=False)[1][g[:,0]];c=cen(t) # bulele mici ale santului, inchise in tesut langa substanta perforata
sc=np.zeros(len(f),bool)
for k in np.unique(l):
    if (l==k).mean()<.5 and arie(alege(t,l==k))<5: sc|=l==k
print('bule scoase',arie(alege(t,sc)).round(2) if sc.any() else 0);R[KS]=alege(t,~sc)
pickle.dump(R,open(W+'out/rep_zzzzzz_zd_rest.pkl','wb'));print(list(R))
