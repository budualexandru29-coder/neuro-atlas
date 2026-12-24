# Cerebel: lobuli SUIT pe suprafata cu folii, substanta alba, nucleul dintat -> out/b_cbl2.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
exec(open('/home/user/w/scripts/b_brain.py').read().split("part=sys.argv[1]")[0])
from ex_cx import split,adj
import time
from scipy.ndimage import label,distance_transform_edt as edt,binary_opening as opn,binary_closing as clo,binary_dilation as dil,generate_binary_structure as gbs,map_coordinates
X=W+'ex/';t0=time.time();say=lambda *a:print(round(time.time()-t0),*a,flush=True)
A2=np.load(X+'A200.npy');org=np.load(X+'cb_org.npy');O=A2[:3,3]+.2*org[::-1]
o=np.load(X+'cb.npy');wm0=np.load(X+'cb_wm.npy')
for ax,lim in((0,0),(0,0),(1,0)): # resturi de dura si radacini lipite dedesubt / in spate: strat subtire urmat de un gol
    q=np.moveaxis(o,ax,0);z0=int((-46-O[2])/.2) if ax==0 else q.shape[0]//3;fi=q.argmax(0);J,K_=np.meshgrid(*[np.arange(k) for k in fi.shape],indexing='ij');run=np.zeros(fi.shape,int);on=q.any(0)
    for k in range(12): run+=((run==k)&q[np.minimum(fi+k,q.shape[0]-1),J,K_]).astype(int)
    bad=on&(run<=9)&(fi<z0);bad=opn(bad,np.ones((5,5)));
    for k in range(10): r_=bad&(k<run);q[(fi+k)[r_],J[r_],K_[r_]]=False
lb_,k_=label(opn(o,gbs(3,1))|(wm0&o));z_=np.bincount(lb_.ravel());z_[0]=0;o=lb_==z_.argmax();del lb_
D=json_=__import__('json').loads(open(W+'site/data/atlas.json',encoding='utf8').read())['structuri']
def body(v): return mni(v[:,::-1]*.2+O)
def go(mask,sig,target,it=5):
    f=gaussian_filter(np.pad(mask,3).astype(np.float32),sig);v,t,_,_=marching_cubes(f,.5);v=taubin(v,t,it);say('mc',len(t))
    v=v.astype(np.float32);t=t.astype(np.int32)
    for ag in(6,7,8,9):
        if len(t)>target*1.05: v,t=fs.simplify(v,t,target_count=target,agg=ag)
    say('simplificat',len(t));g=gaussian_filter(f,.7);n=-np.stack([map_coordinates(np.gradient(g,axis=a),v.T,order=1) for a in range(3)],1);n=n[:,::-1]@T[:3,:3].T;n/=np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-9)
    v=v.astype(float)-3;vb=body(v);t=t.astype(np.int64)
    if (np.cross(vb[t[:,1]]-vb[t[:,0]],vb[t[:,2]]-vb[t[:,0]])*n[t[:,0]]).sum()<0: t=t[:,::-1]
    return v,vb,t,n
v,vb,t,n=go(o,.8,440000);say('suprafata')
of=o.astype(np.float32);g1=gaussian_filter(of,3.2);g2=gaussian_filter(of,14,truncate=2);nz=(n@np.linalg.inv(T[:3,:3]).T);nz/=np.linalg.norm(nz,axis=1,keepdims=True);nz=nz[:,::-1]
s_=lambda g,k:map_coordinates(g,(v+nz*k).T,order=1)
ao=1-np.clip((s_(g1,3)-.42)*1.25,0,1)*.6-np.clip((s_(g2,8)-.45)*1.2,0,1)*.4;del g1,g2,of
# etichete SUIT (1 mm, 2009c)
E=np.load(X+'suit.npz');L,As=E['L'],E['A'];K=[str(x) for x in E['k']];iv=np.linalg.inv(As);j=edt(L==0,return_distances=False,return_indices=True)
z=np.round(ap(iv,v[:,::-1]*.2+O-nz[:,::-1]*.6)).astype(int);z=np.clip(z,0,np.array(L.shape)-1);l=L[tuple(j[:,z[:,0],z[:,1],z[:,2]])]
S=np.zeros((len(v),len(K)+1),np.float32);S[np.arange(len(v)),l]=1;a=adj(len(v),t);M=sp.diags(1/np.maximum(np.asarray(a.sum(1)).ravel(),1)).astype(np.float32)@a
for _ in range(45): S=.3*S+.7*(M@S)
lab=S.argmax(1);V2,F2,L2=split(vb,t,np.c_[n,ao],S,lab)
vx=np.bincount(L.ravel(),minlength=len(K)+1)
for k,x in enumerate(K,1):
    q=F2[L2==k]
    if not len(q): print('gol',x);continue
    key,side=x.rsplit('|',1);u,i=np.unique(q,return_inverse=True);ro,la,g=NM[('C',key)]
    if g!='cbl': continue
    out.append(dict(src='E',key=key,side=side,ro=ro,la=la,g=g,v=V2[u,:3],f=i.reshape(-1,3),n=V2[u,3:6]/np.maximum(np.linalg.norm(V2[u,3:6],axis=1,keepdims=True),1e-9),ao=np.clip(V2[u,6],.05,1),fid='S',vol=float(vx[k])))
say('lobuli',len(out))
wm=np.load(X+'cb_wm.npy');v,vb,t,nn=go(wm,.7,130000);out.append(dict(src='E',key='wm',side='m',ro='Substanța albă a cerebelului (arborele vieții)',la='Corpus medullare cerebelli, arbor vitae',g='wm',v=vb,f=t,n=nn,fid='S',vol=float(wm.sum()*.008)))
# dintat: panglica luminoasa in substanta alba centrala
N=np.load(X+'cb_n.npy').astype(np.float32)
for x in('Dentate|l','Dentate|r'):
    if x not in K: print('nu e',x,K);continue
    q=np.argwhere(L==K.index(x)+1);p=(ap(As,q)-O)/.2;lo=np.maximum(p.min(0)-26,0).astype(int)[::-1];hi=(p.max(0)+26).astype(int)[::-1];b=tuple(slice(int(c),int(d)) for c,d in zip(lo,hi));c=N[b]
    pr=np.zeros(c.shape,np.float32);ip=np.round(p[:,::-1]-lo).astype(int);pr[tuple(np.clip(ip,0,np.array(c.shape)-1).T)]=1;pr=gaussian_filter(pr,4);near=edt(pr<pr.max()*.25)*.2
    s=gaussian_filter(c,.7);th=s-gaussian_filter(c,5);far=edt(~opn(s>.62,gbs(3,1),iterations=3))*.2 # departe de scoarta
    r=(near<2.6)&(th>.055)&(s<.75)&(far>1.);lb,k=label(r,gbs(3,1));z=np.bincount(lb.ravel());z[0]=0;r=(z>.12*z.max())[lb]&(lb>0);say(x,'mm3',r.sum()*.008,(z>.12*z.max()).sum(),'componente')
    f=gaussian_filter(np.pad(r,3).astype(np.float32),.8);v,t,_,_=marching_cubes(f,.42);v=taubin(v,t,4);vv=mni((v-3+lo)[:,::-1]*.2+O);vv,t=simp(vv,t,36000);key,side=x.split('|');ro,la,g=NM[('C',key)];out.append(dict(src='E',key=key,side=side,ro=ro,la=la,g=g,v=vv,f=orient(vv,t),n=None,fid='S',vol=float(r.sum()*.008)))
pickle.dump(out,open(W+'out/b_cbl2.pkl','wb'));say(len(out),sum(len(r['f']) for r in out))
