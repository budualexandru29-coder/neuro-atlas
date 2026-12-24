# Cerebel (suprafata din ex_cbl3.py): lobuli SUIT pe suprafata cu folii, substanta alba, nucleul dintat -> out/b_cbl2.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
exec(open('/home/user/w/scripts/b_brain.py').read().split("part=sys.argv[1]")[0])
from ex_cx import split,adj
import time
from scipy.ndimage import label,distance_transform_edt as edt,binary_opening as opn,binary_closing as clo,binary_dilation as dil,generate_binary_structure as gbs,map_coordinates
X=W+'ex/';t0=time.time();say=lambda *a:print(round(time.time()-t0),*a,flush=True)
A2=np.load(X+'A200.npy');org=np.load(X+'cb_org.npy')+np.load(X+'cb3_b.npy')[:,0];O=A2[:3,3]+.2*org[::-1]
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
Q=np.load(X+'cbl3.npz');vm=Q['v'].astype(float);t=Q['f'].astype(np.int64);vb=mni(vm);v=((vm-O)/.2)[:,::-1];n=Q['n'].astype(float)@T[:3,:3].T;n/=np.linalg.norm(n,axis=1,keepdims=True)
if (np.cross(vb[t[:,1]]-vb[t[:,0]],vb[t[:,2]]-vb[t[:,0]])*n[t[:,0]]).sum()<0: t=t[:,::-1]
nz=Q['n'].astype(float)[:,::-1]
sd=np.load(X+'cb3_sd.npy').astype(np.float32);tis=(sd>0).astype(np.float32);g2=gaussian_filter(tis,14,truncate=2);s_=lambda g,k:map_coordinates(g,(v+nz*k).T,order=1)
d=Q['d'];a=adj(len(v),t);M=sp.diags(1/np.maximum(np.asarray(a.sum(1)).ravel(),1)).astype(np.float32)@a
for _ in range(2): d=.5*d+.5*(M@d)
ao=1-np.clip((d-.12)/1.1,0,1)*.62-np.clip((s_(g2,8)-.45)*1.2,0,1)*.4;del g2,tis,sd;say('suprafata')
# etichete SUIT (1 mm, 2009c)
E=np.load(X+'suit.npz');L,As=E['L'],E['A'];K=[str(x) for x in E['k']];iv=np.linalg.inv(As);j=edt(L==0,return_distances=False,return_indices=True)
z=np.round(ap(iv,v[:,::-1]*.2+O-nz[:,::-1]*np.where(abs(vm[:,:1])<9,2.2,.6))).astype(int);z=np.clip(z,0,np.array(L.shape)-1);l=L[tuple(j[:,z[:,0],z[:,1],z[:,2]])]
from scipy.spatial import cKDTree;kv=K.index('VIIb|v')+1;dq_=cKDTree(ap(As,np.argwhere(L==kv))).query(vm)[0];near_=dq_<dq_.min()+1.3;print(dq_.min(),(L==kv).sum());l=np.where(near_,kv,l);print('VIIb v',int(near_.sum()))
S=np.zeros((len(v),len(K)+1),np.float32);S[np.arange(len(v)),l]=1;
print({x:int((l==k).sum()) for k,x in enumerate(K,1) if x.endswith('|v')})
for _ in range(16): S=.3*S+.7*(M@S)
vb_={'VIIb|v':6.,'IX|v':3.,'VIIIb|v':2.,'VIIIa|v':1.5,'CrusII|v':1.5};S*=np.array([1.]+[vb_.get(x,1.) for x in K],np.float32);lab=S.argmax(1);V2,F2,L2=split(vb,t,np.c_[n,ao],S,lab)
vx=np.bincount(L.ravel(),minlength=len(K)+1)
for k,x in enumerate(K,1):
    q=F2[L2==k]
    if not len(q): print('gol',x);continue
    key,side=x.rsplit('|',1);u,i=np.unique(q,return_inverse=True);ro,la,g=NM[('C',key)]
    if g!='cbl': continue
    out.append(dict(src='E',key=key,side=side,ro=ro,la=la,g=g,v=V2[u,:3],f=i.reshape(-1,3),n=V2[u,3:6]/np.maximum(np.linalg.norm(V2[u,3:6],axis=1,keepdims=True),1e-9),ao=np.clip(V2[u,6],.05,1),fid='S',vol=float(vx[k])))
say('lobuli',len(out))
wm=np.load(X+'cb_wm3.npy');wm=opn(wm,gbs(3,1))|(edt(wm)>1.5);lb_,k_=label(wm);z_=np.bincount(lb_.ravel());z_[0]=0;wm=lb_==z_.argmax();del lb_
v,vb,t,nn=go(wm,.95,150000,14);v2=None;out.append(dict(src='E',key='wm',side='m',ro='Substanța albă a cerebelului (arborele vieții)',la='Corpus medullare cerebelli, arbor vitae',g='wm',v=vb,f=t,n=nn,fid='S',vol=float(wm.sum()*.008)))
# nucleul dintat ramane cel extras din vechea clasificare (ex_cbl2.py)
out+=[r for r in pickle.load(open(W+'ex/v2/b_cbl2.pkl','rb')) if r['g']=='cbn' or 'entat' in r['ro'] or 'ințat' in r['ro']]
print([(r['ro'],len(r['f'])) for r in out if r['g']!='cbl'])
pickle.dump(out,open(W+'out/b_cbl2.pkl','wb'));say(len(out),sum(len(r['f']) for r in out))
