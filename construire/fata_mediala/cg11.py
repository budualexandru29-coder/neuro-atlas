import sys;sys.argv=['x','proba'];sys.path.insert(0,'/home/user/w/scripts')
from common import *
import json,re,scipy.sparse as sp,scipy.sparse.csgraph
from scipy.spatial import cKDTree
from scipy.ndimage import distance_transform_edt as edt,gaussian_filter as gf,map_coordinates as mc
X=W+'ex/';BK='/home/user/w/ex/fm/bk/';NM={}
for l in open(W+'scripts/names1.txt',encoding='utf8'):
    if l[0]!='#': a=l.rstrip('\n').split('|');NM[(a[0],a[1])]=a[2:]
S=json.load(open(W+'site/data/atlas.json'))['structuri'];B=np.load(os.environ.get('VOL','/home/user/w/ex/fm/vol.npy'));OL=np.array([-72,-107.5,-69])
def m4(F): E=np.sort(np.r_[F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]],1);return (np.unique(E,axis=0,return_counts=True)[1]!=2).sum()
def neted(h,v,f,vechi): # acolo unde girurile celor doua emisfere se ating, fisura nu se vede pe scanare si hotarul iese in trepte: se netezeste, numai pe directia stanga-dreapta
    Q=np.load(f"/home/user/w/ex/fm/cusut_{'R' if h=='L' else 'L'}.npz");d=cKDTree(Q['v'][Q['viu']>=int(Q['n0'])]).query(v)[0];c=np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]);n=np.stack([np.bincount(f.ravel(),np.repeat(c[:,a],3),len(v)) for a in range(3)],1);n/=np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-12)
    E=np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]];ad=sp.csr_matrix((np.ones(len(E)),(E[:,0],E[:,1])),(len(v),)*2);ad=((ad+ad.T)>0).astype(np.float64);ad=sp.diags(1/np.maximum(np.asarray(ad.sum(1)).ravel(),1))@ad;nx=n[:,0]
    for _ in range(6): nx=ad@nx
    s=((d<1.6)&(np.abs(nx)>.45)&~vechi).astype(float);t=((np.abs(nx)>.45)&~vechi).astype(float)
    for _ in range(14): s=ad@s;t=ad@t
    s=np.clip(s*1.6-.3,0,1)*~vechi;t=np.clip(t*1.6-.4,0,1)*~vechi;x=v[:,0].copy()
    for i in range(N1): x+=.6*np.where(i<N2,np.maximum(s,t),s)*(ad@x-x)
    dx=np.clip(x-v[:,0],-1.4,1.4);print(h,'netezit in zona de contact:',int((s>.5).sum()),'varfuri, mutare mediana',np.abs(dx[s>.5]).mean().round(2),'max',np.abs(dx).max().round(2));w=v.copy();w[:,0]+=dx;return w
N1,N2=int(os.environ.get('N1',90)),int(os.environ.get('N2',12))
for h in 'LR':
    P=dict(np.load(BK+f'pial_{h}.npz'));Q=np.load(f'/home/user/w/ex/fm/cusut_{h}.npz');v,f,viu,n0,nb=Q['v'],Q['f'].astype(np.int64),Q['viu'],int(Q['n0']),int(Q['nb']);E=np.r_[f[:,[0,1]],f[:,[1,2]]];nc,cl=sp.csgraph.connected_components(sp.csr_matrix((np.ones(len(E)),(E[:,0],E[:,1])),(len(v),)*2),directed=False);mare=np.bincount(cl)[cl]>=200;tin=mare|(viu<n0);print(h,'bucati marunte scoase:',int((~tin).sum()),'varfuri');nu_=np.cumsum(tin)-1;f=nu_[f[tin[f].all(1)]];v=v[tin];viu=viu[tin]
    vechi=viu<n0;v=neted(h,v,f,vechi);print(h,'varfuri',n0,'->',len(v),'pastrate',vechi.sum(),'muchii nemanifold vechi',m4(P['f']),'nou',m4(f))
    c=np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]);n=np.stack([np.bincount(f.ravel(),np.repeat(c[:,a],3),len(v)) for a in range(3)],1);n/=np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-12);o=P['n'][viu[vechi]].astype(float)
    if (n[vechi]*o).sum()<0: n=-n;f=f[:,::-1]
    # varfurile vechi isi pastreaza normala, afara de cele ale caror triunghiuri s-au schimbat
    fv=P['f'];ve=set(map(tuple,np.sort(fv,1).tolist()));g=np.where(viu[f]<n0,viu[f],-1);sch=np.array([tuple(sorted(t)) not in ve for t in g.tolist()]);at=np.zeros(len(v),bool);at[f[sch].ravel()]=True;n[vechi&~at]=P['n'][viu[vechi&~at]];print('  normala la varfurile vechi: unghi median',np.degrees(np.arccos(np.clip((n[vechi]*o).sum(1),-1,1))).max().round(1))
    # cusatura: se netezesc usor pozitia (sub 0,25 mm) si normalele, ca sa nu se vada ca o linie
    E=np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]];ad=sp.csr_matrix((np.ones(len(E)),(E[:,0],E[:,1])),(len(v),)*2);ad=((ad+ad.T)>0).astype(np.float64);ad=sp.diags(1/np.maximum(np.asarray(ad.sum(1)).ravel(),1))@ad
    s=np.zeros(len(v));mx=vechi[f].any(1)&(~vechi[f]).any(1);s[f[mx].ravel()]=1.;cus=s>0
    for _ in range(3): s=np.maximum(s,(ad@(s>0).astype(float)>0)*.5*(s==0))
    x=v.copy()
    for _ in range(6): x+=(.5*s)[:,None]*(ad@x-x)
    e=x-v;l_=np.linalg.norm(e,axis=1,keepdims=True);v=v+e*np.minimum(1,.25/np.maximum(l_,1e-9))
    c=np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]);n2=np.stack([np.bincount(f.ravel(),np.repeat(c[:,a],3),len(v)) for a in range(3)],1);n2/=np.maximum(np.linalg.norm(n2,axis=1,keepdims=True),1e-12);n2*=np.sign((n2*n).sum()) or 1;w=np.clip(cKDTree(v[cus]).query(v,distance_upper_bound=3.)[0],0,3.);w=np.clip((3.-w)/2.,0,1);n=np.where((s>0)[:,None],n2,n);m=n.copy()
    for _ in range(8): m=.5*m+.5*(ad@m);m/=np.maximum(np.linalg.norm(m,axis=1,keepdims=True),1e-9)
    n=n*(1-w[:,None])+m*w[:,None];n/=np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-9);print('  cusatura:',int(cus.sum()),'varfuri')
    d=np.zeros(len(v),P['d'].dtype);d[vechi]=P['d'][viu[vechi]];j=cKDTree(P['v']).query(v[~vechi])[1];d[~vechi]=P['d'][j]
    z=dict(np.load(BK+f'lab_{h}.npz',allow_pickle=True));nm=[str(a) for a in z['names']];K=len(nm);sd={'L':'s','R':'d'}[h];LA={s['la'].replace(')',''):i+1 for i,s in enumerate(S) if s['s']==sd};nr=np.zeros(len(S)+1,int)-1
    for k,x in enumerate(nm):
        q=NM.get(('D',x))
        if q and q[1].replace(')','') in LA: nr[LA[q[1].replace(')','')]]=k
    MW=nm.index('Medial_wall');print('  arii cu numar',(nr>=0).sum(),'din',K)
    # numele: din volum, la 0,8 mm sub suprafata; unde sub ea nu este scoarta, perete median
    a=[slice(20,300),slice(60,340),slice(100,190)];A=B[tuple(a)];oa=OL+.5*np.array([100,60,20]);cx=nr[A]>=0;ds,ix=edt(~cx,sampling=.5,return_indices=True);nu=[i+1 for i,s in enumerate(S) if re.match(r'corpus-callosum|septum|fornix|corpus-forn|ventric|columna|commiss',s['id'])];dm=edt(~np.isin(A,nu),sampling=.5);cc_=[i+1 for i,s in enumerate(S) if s['id'].startswith('corpus-callosum')];DC=gf(edt(~np.isin(A,cc_),sampling=.5).astype(np.float32)-edt(np.isin(A,cc_),sampling=.5).astype(np.float32),1.5);GD=np.gradient(DC,.5)[::-1]
    w=np.flatnonzero(~vechi);p=v[w]-n[w]*.8;i=np.clip(np.round((p-oa)*2).astype(int)[:,::-1],0,np.array(A.shape)-1);t=tuple(i.T);l=nr[A[tuple(q[t] for q in ix)]];l=np.where((dm[t]<ds[t])|(ds[t]>3),MW,l);pr_=((v[w]-oa)*2)[:,::-1].T;gd=np.stack([mc(g_,pr_,order=1) for g_ in GD],1);dc=mc(DC,pr_,order=1);l_cal=(v[w,1]<-36)&(v[w,2]>7)&(dc<2.6)&((gd*n[w]).sum(1)>.25);l=np.where(l_cal,MW,l) # in spatele spleniului peretele dinspre corpul calos nu este scoarta
    lab={};E=np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]];ad=sp.csr_matrix((np.ones(len(E)),(E[:,0],E[:,1])),(len(v),)*2);ad=((ad+ad.T)>0).astype(np.float32);ad=sp.diags(1/np.maximum(np.asarray(ad.sum(1)).ravel(),1))@ad
    for key in('lab','lab0'):
        y=np.zeros(len(v),z[key].dtype);y[vechi]=z[key][viu[vechi]];y[w]=l;u=np.unique(y);O1=(y[:,None]==u[None]).astype(np.float32);fx=vechi
        T1=O1.copy()
        for _ in range(12): T1[w]=.4*T1[w]+.6*(ad@T1)[w]
        y[w]=u[T1[w].argmax(1)];lab[key]=y
    from collections import Counter;print('  nume noi',Counter(nm[i] for i in lab['lab'][w]).most_common(12))
    pe=np.load(BK+f'perete_{h}.npy');pn=np.zeros(len(v),bool);pn[vechi]=pe[viu[vechi]];print('  perete ventricul: varfuri pierdute',pe.sum()-pn.sum());k_=w[(l_cal)&(lab['lab'][w]==MW)];pn[k_]=True;print('  peretele dinspre spleniu:',len(k_),'varfuri')
    np.savez(X+f'pial_{h}.npz',v=v.astype(np.float32),f=f.astype(np.int32),n=n.astype(np.float32),d=d);z.update(lab);z['v']=v.astype(z['v'].dtype);np.savez(X+f'lab_{h}.npz',**z);np.save(X+f'perete_{h}.npy',pn)
