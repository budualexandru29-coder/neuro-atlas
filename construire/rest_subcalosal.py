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
# in stanga, o limba a ariei subcaloase intra pana in fundul santului circular al insulei (x < -14 mm): triunghiurile ei trec la santul circular, iar petele lipite de santul olfactiv trec la el
import scipy.sparse as sp;from scipy.sparse.csgraph import connected_components as cc;from scipy.spatial import cKDTree
KA,KS=('Area subcallosa','l'),('Sulcus circularis insulae, pars anterior','l');r,t=F[KA],F[KS];p=ap(Ti,np.asarray(r['v'],float));f=np.asarray(r['f'],np.int64);pt=ap(Ti,np.asarray(t['v'],float));g=np.unique(np.round(p,2),axis=0,return_inverse=True)[1].ravel();fg=g[f]
q=p[f].mean(1)[:,0]<-14;a=np.linalg.norm(np.cross(p[f[:,1]]-p[f[:,0]],p[f[:,2]]-p[f[:,0]]),axis=1)/2;fq=fg[q];n_=g.max()+1;_,l=cc(sp.coo_matrix((np.ones(len(fq)*2),(np.r_[fq[:,0],fq[:,1]],np.r_[fq[:,1],fq[:,2]])),(n_,n_)),directed=False);lf=l[fq[:,0]];d=cKDTree(pt).query(p[f[q]].reshape(-1,3))[0].reshape(-1,3).min(1);iq=np.flatnonzero(q);la_=[];sc_=[]
for c in np.unique(lf): (la_ if d[lf==c].min()<.05 else sc_).append(iq[lf==c])
print('limba stanga: la santul circular',[a[i].sum().round(1) for i in la_],'la santul olfactiv',[a[i].sum().round(1) for i in sc_],[p[f[i]].mean((0,1)).round(1).tolist() for i in la_+sc_])
def alege(r_,m): u,ix=np.unique(np.asarray(r_['f'],np.int64)[m],return_inverse=True);n_=len(r_['v']);return {b:np.asarray(r_[b])[u] for b in('v','n','ao','lim') if r_.get(b) is not None and len(r_[b])==n_}|{'f':ix.reshape(-1,3)}
R[KA]=alege(r,~q);KO=('Sulcus olfactorius','l');KP=('Substantia perforata anterior','l');F[KP]=[r_ for r_ in pickle.load(open(W+'out/rep_zzzzz_perforata.pkl','rb'))['noi'] if (r_['la'],r_['side'])==KP][0]
cx_=p[f].mean(1)[:,0];pp_=[i[cx_[i]>-19.2] for i in la_];la_=[i[cx_[i]<=-19.2] for i in la_];print('fasia ingusta dintre ele, la substanta perforata',sum(a[i].sum() for i in pp_).round(1),'mm2') # intre x = -19,2 si -14 limba era doar o fasie de 0,5 mm pe marginea substantei perforate
for K_,i in((KS,la_),(KP,pp_),(KO,sc_)):
    if i: x=alege(r,np.concatenate(i));y=alege(F[K_],np.ones(len(F[K_]['f']),bool));R[K_]={b:np.concatenate([np.asarray(y[b]),np.asarray(x[b])+(len(y['v']) if b=='f' else 0)]) for b in y if b in x}
print('chei',{k:(list(F[k]),list(R[k])) for k in(KA,KS)})
pickle.dump(R,open(W+'out/rep_zzzzzz_zd_rest.pkl','wb'));print(list(R))
