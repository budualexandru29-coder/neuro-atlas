import sys;sys.path.insert(0,'/home/user/w/scripts')
from common import *
import fast_simplification as fs
from skimage.measure import marching_cubes
from scipy.ndimage import gaussian_filter,zoom,map_coordinates
import scipy.sparse as sp
out=[]
def names():
    r={}
    for l in open(W+'scripts/names1.txt',encoding='utf8'):
        if l[0]!='#': a=l.rstrip('\n').split('|'); r[(a[0],a[1])]=a[2:]
    return r
NM=names()
def lap(n,f):
    e=np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]];e=np.r_[e,e[:,::-1]]
    A=sp.csr_matrix((np.ones(len(e)),(e[:,0],e[:,1])),(n,n));A.data[:]=1
    return sp.diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A
def taubin(v,f,it=10,l=.5,m=-.53):
    L=lap(len(v),f)
    for _ in range(it): v=v+l*(L@v-v); v=v+m*(L@v-v)
    return v
def vnorm(v,f):
    n=np.zeros_like(v);c=np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]])
    for i in range(3): np.add.at(n,f[:,i],c)
    return n/np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-9)
def simp(v,f,target):
    if len(f)<=target: return v,f
    a,b=fs.simplify(v.astype(np.float32),f.astype(np.int32),target_count=int(target),agg=4); return a.astype(float),b
def mesh(mask,A,xf,tri_mm2=1.1,up=3,sig=1.,it=8):
    q=np.argwhere(mask); lo=np.maximum(q.min(0)-4,0);hi=np.minimum(q.max(0)+5,mask.shape)
    m=mask[tuple(slice(a,b) for a,b in zip(lo,hi))].astype(np.float32)
    g=zoom(m,up,order=1,grid_mode=True,mode='nearest'); g=gaussian_filter(g,sig*up)
    n=int(m.sum()*up**3); th=np.partition(g.ravel(),-n)[-n]; th=min(max(th,.12 if n>160 else .02),.6,.55*float(g.max()))
    v,f,_,_=marching_cubes(g,th); v=(v+.5)/up-.5+lo
    v=taubin(v,f,it); v=ap(A,v)
    vol=float(m.sum()*abs(np.linalg.det(A[:3,:3])))
    v=xf(v)
    ar=np.linalg.norm(np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]),axis=1).sum()/2
    v,f=simp(v,f,max(160,ar/tri_mm2)); return v,f,vol
def orient(v,f):
    s=(np.cross(v[f[:,0]],v[f[:,1]])*v[f[:,2]]).sum()
    return f if s>0 else f[:,::-1]
def add(src,key,side,v,f,fid,vol=None,n=None,**k):
    ro,la,g=NM[(src,key)]
    if vol is not None and vol<20: fid='A'
    if n is None: f=orient(v,f)
    out.append(dict(src=src,key=key,side=side,ro=ro,la=la,g=g,v=v,f=f,n=n,fid=fid,vol=vol,**k))
part=sys.argv[1]
if part=='cortex':
    wm,A=vol('tpl-MNI152NLin2009cAsym_res-01_label-WM_probseg.nii.gz');w=gaussian_filter(np.asarray(wm,np.float32),.6);iv=np.linalg.inv(A)
    M=np.load(W+'out/A_fs2mni.npy');M=np.r_[M,[[0,0,0,1]]]
    for h in 'LR':
        P,F=nib.load(f'{TF}tpl-fsaverage_hemi-{h}_den-164k_pial.surf.gii').agg_data();Wh,_=nib.load(f'{TF}tpl-fsaverage_hemi-{h}_den-164k_white.surf.gii').agg_data()
        g=nib.load(f'{TF}tpl-fsaverage_hemi-{h}_den-164k_atlas-Destrieux2009_dseg.label.gii');lab=g.agg_data();nm={k:(x.decode() if isinstance(x,bytes) else x) for k,x in g.labeltable.get_labels_as_dict().items()}
        P=ap(M,P.astype(float));Wh=ap(M,Wh.astype(float));L=lap(len(P),F)
        samp=lambda q:map_coordinates(w,ap(iv,q).T,order=1,mode='nearest')
        med=np.array([nm[x].endswith('Medial_wall') or x==0 for x in lab])
        d0=np.abs(samp(Wh)[~med]-.5).mean();tot=np.zeros_like(P);ts=np.arange(-4,4.01,.5)
        for it in range(6):
            q=Wh+tot;n=vnorm(q,F);pr=np.stack([samp(q+t*n) for t in ts],1)-.5
            s=np.full(len(q),np.nan);best=np.full(len(q),9.)
            for j in range(len(ts)-1):
                c=(pr[:,j]>0)&(pr[:,j+1]<=0);t=ts[j]+.5*pr[:,j]/(pr[:,j]-pr[:,j+1]+1e-9);u=c&(np.abs(t)<best);best[u]=np.abs(t[u]);s[u]=t[u]
            ok=~np.isnan(s)&~med;dv=np.where(ok[:,None],n*np.nan_to_num(s)[:,None],0);wt=ok.astype(float)
            for _ in range(60): dv=L@dv;wt=L@wt
            tot=tot+.8*dv/np.maximum(wt,.05)[:,None]*np.minimum(wt/.3,1)[:,None]
        print(h,'WM |p-.5|',d0,np.abs(samp(Wh+tot)[~med]-.5).mean(),'deplasare mediana/max',np.median(np.linalg.norm(tot,axis=1)),np.linalg.norm(tot,axis=1).max())
        np.save(W+f'out/tot_{h}.npy',tot)
        v=mni(P+tot);v2,f2=simp(v,F,125000);n2=vnorm(v2,f2)
        from scipy.spatial import cKDTree
        l2=lab[cKDTree(v).query(v2)[1]]
        s=np.sign((np.cross(v2[f2[:,0]],v2[f2[:,1]])*v2[f2[:,2]]).sum())
        if s<0: f2=f2[:,::-1];n2=-n2
        fl=l2[f2];fm=np.where(fl[:,1]==fl[:,2],fl[:,1],fl[:,0])
        fullv=mni(P+tot)
        for k,x in nm.items():
            t=f2[fm==k]
            if len(t)==0: continue
            u,i=np.unique(t,return_inverse=True);key=x[2:] if x[:2] in('L_','R_') else x
            if key.endswith('Medial_wall') or k==0: continue
            add('D',key,h.lower(),v2[u],i.reshape(-1,3),'S',n=n2[u])
elif part=='sub':
    V,A=vol('tpl-MNI152NLin2009cAsym_atlas-MASSP20_res-1_dseg.nii.gz')
    tab={}
    import csv
    E='caudate caudate subthalamic-nuclei subthalamic-nuclei substantia-nigra substantia-nigra red-nucleus red-nucleus globus-pallidus-interna globus-pallidus-interna globus-pallidus-externa globus-pallidus-externa'.split()
    L={1:'caudate',3:'subthalamic-nuclei',5:'substantia-nigra',7:'red-nucleus',9:'globus-pallidus-interna',11:'globus-pallidus-externa',21:'internal-capsule',23:'ventral-tegmental-area',28:'pedunculopontine-nucleus',30:'claustrum',32:'inferior-colliculus',34:'superior-colliculus',36:'lateral-habenula',38:'putamen',40:'nucleus-accumbens',56:'cholinergic-forebrain-nuclei'}
    for i,k in L.items():
        for j,s in((i,'l'),(i+1,'r')): add('M',k,s,*(lambda r:(r[0],r[1]))(R:=mesh(V==j,A,mni,.45)),'S',vol=R[2])
    for i,k in{25:'fornix',54:'anterior-commissure',55:'posterior-commissure',58:'dorsal-raphe-nuclei',59:'median-raphe-nuclei'}.items():
        R=mesh(V==i,A,mni,.45);add('M',k,'m',R[0],R[1],'S',vol=R[2])
    R=mesh(np.isin(V,[26,27]),A,mni,.45);add('M','periaqueductal-grey','m',R[0],R[1],'S',vol=R[2])
    V,A=vol('tpl-MNI152NLin2009cAsym_seg-thalamicNuclei_res-1_dseg.nii.gz')
    tb={l.split('\t')[1]:int(l.split('\t')[0]) for l in open(TF+'tpl-MNI152NLin2009cAsym_seg-thalamicNuclei_dseg.tsv').read().splitlines()[1:]}
    for (s_,k) in NM:
        if s_=='T':
            for p,s in(('Left-','l'),('Right-','r')):
                m=V==tb[p+k]; print(k,s,int(m.sum())) if m.sum()<40 else None
                R=mesh(m,A,mni,.4);add('T',k,s,R[0],R[1],'S',vol=R[2])
    V,A=vol('tpl-MNI152NLin2009cAsym_seg-hippocampusAmygdala_res-1_dseg.nii.gz')
    X=ap(A,np.stack(np.meshgrid(*[np.arange(n) for n in V.shape],indexing='ij'),-1).reshape(-1,3))[:,0].reshape(V.shape)
    for (s_,k) in NM:
        if s_=='H':
            for s,sg in(('l',-1),('r',1)):
                m=np.isin(V,[int(x) for x in k.split(',')])&(X*sg>0)
                if m.sum()<5: print('mic',k,s,m.sum());continue
                R=mesh(m,A,mni,.4);add('H',k,s,R[0],R[1],'S',vol=R[2])
    V,A=vol('tpl-MNI152NLin2009cAsym_seg-aseg_res-1_dseg.nii.gz')
    for (s_,k) in NM:
        if s_=='A':
            p=k.split('/')
            for q,s in zip(p,'lr' if len(p)>1 else 'm'):
                R=mesh(np.isin(V,[int(x) for x in q.split(',')]),A,mni,.6);add('A',k,s,R[0],R[1],'S',vol=R[2])
    V,A=vol('tpl-MNI152NLin2009cAsym_seg-brainstem_res-1_dseg.nii.gz')
    for k in('173','174','175'):
        m=V==int(k); R=mesh(m,A,mni,.9,it=8,sig=.8);add('B',k,'m',R[0],R[1],'S',vol=R[2])
elif part=='cbl':
    import h5py
    with h5py.File(TF+'tpl-MNI152NLin6Asym_from-MNI152NLin2009cAsym_mode-image_xfm.h5') as h:
        G=h['TransformGroup'];tr=[]
        for k in sorted(G,key=int):
            t=G[k]['TransformType'][()][0].decode();
            if 'Composite' in t: continue
            tr.append((t,G[k]['TransformParameters'][()] if 'TransformParameters' in G[k] else G[k]['TranformParameters'][()],G[k]['TransformFixedParameters'][()] if 'TransformFixedParameters' in G[k] else G[k]['TranformFixedParameters'][()]))
    print([(t[0],t[1].shape,t[2][:12]) for t in tr])
    def tx(p):
        q=np.asarray(p,float)*[-1,-1,1]
        for t,pr,fx in tr[::-1]:
            if 'Displacement' in t:
                sz=fx[:3].astype(int);og=fx[3:6];sp_=fx[6:9];D=fx[9:18].reshape(3,3)
                d=pr.reshape(sz[2],sz[1],sz[0],3);ix=((q-og)@D)/sp_
                q=q+np.stack([map_coordinates(d[...,c],ix[:,::-1].T,order=1,mode='nearest') for c in range(3)],1)
            else:
                M=pr[:9].reshape(3,3);t_=pr[9:12];c=fx[:3];q=(q-c)@M.T+c+t_
        return q*[-1,-1,1]
    V,A=vol('tpl-MNI152NLin6Asym_atlas-Diedrichsen2009_res-1_dseg.nii.gz')
    S,As=vol('tpl-MNI152NLin2009cAsym_seg-aseg_res-1_dseg.nii.gz');cb=np.isin(S,[7,8,46,47])
    p=ap(A,np.argwhere(V>0));
    for nme,q in(('fara',p),('cu warp',tx(p))):
        i=np.round(ap(np.linalg.inv(As),q)).astype(int);print(nme,'fractie in cerebelul 2009c',cb[tuple(i.T)].mean())
    lab='Left_I_IV Right_I_IV Left_V Right_V Left_VI Vermis_VI Right_VI Left_CrusI Vermis_CrusI Right_CrusI Left_CrusII Vermis_CrusII Right_CrusII Left_VIIb Vermis_VIIb Right_VIIb Left_VIIIa Vermis_VIIIa Right_VIIIa Left_VIIIb Vermis_VIIIb Right_VIIIb Left_IX Vermis_IX Right_IX Left_X Vermis_X Right_X Left_Dentate Right_Dentate Left_Interposed Right_Interposed Left_Fastigial Right_Fastigial'.split()
    for i,n in enumerate(lab,1):
        s,k=n.split('_',1);m=V==i
        if m.sum()<3: print('lipsa',n,m.sum());continue
        R=mesh(m,A,lambda v:mni(tx(v)),1.0 if i<29 else .7);add('C',k,{'Left':'l','Right':'r','Vermis':'v'}[s],R[0],R[1],'S',vol=R[2])
elif part=='tracts':
    import mat4
    r=mat4.read('/home/user/data-others/tract/human.tt.gz');b=r['track'].tobytes();cl=r['cluster'];nn=[l.strip() for l in open('/home/user/data-others/tract/human.txt') if l.strip()]
    o=0;tr=[]
    while o<len(b):
        n=int.from_bytes(b[o:o+4],'little');h=np.frombuffer(b,'<i4',3,o+4);d=np.frombuffer(b,'i1',n-3,o+16).reshape(-1,3);tr.append(np.r_[h[None],h+np.cumsum(d.astype(int),0)]/32.);o+=n+13
    print(len(tr),len(cl),o,len(b),len(nn),cl.max())
    def rdp(p,e):
        k=np.zeros(len(p),bool);k[[0,-1]]=1;st=[(0,len(p)-1)]
        while st:
            a,c=st.pop()
            if c<=a+1: continue
            d=p[c]-p[a];L_=np.linalg.norm(d);q=p[a+1:c]-p[a];ds=np.linalg.norm(np.cross(q,d),axis=1)/L_ if L_>1e-6 else np.linalg.norm(q,axis=1);i=ds.argmax()
            if ds[i]>e: k[a+1+i]=1;st+=[(a,a+1+i),(a+1+i,c)]
        return p[k]
    by={}
    for t,c in zip(tr,cl): by.setdefault(int(c),[]).append(t)
    for c,ts in by.items():
        raw=nn[c];x=raw.split('_',1)[1]
        if raw.startswith('CranialNerve'): continue
        m=re.match(r'(.*?)([LR])(?:_(.*))?$',x);s='m'
        if m and x not in('Vermis',) and not x.startswith(('AnteriorCommissure','CorpusCallosum','MiddleC','SuperiorCerebellar','DentatorubrothalamicTract-')): k=m[1]+(m[3] or '');s=m[2].lower()
        else: k=x
        if ('F',k) not in NM: print('??',raw,k);continue
        P=[mni(rdp(t*[-1,-1,1]+[78,76,-50],.35)) for t in ts];P=[p for p in P if len(p)>1]
        ro,la,g=NM[('F',k)];out.append(dict(src='F',key=k,side=s,ro=ro,la=la,g=g,lines=P,fid='T',vol=None,cnt=len(P)))
    print(sum(len(p) for q in out for p in q['lines']))
pickle.dump(out,open(W+f'out/b_{part}.pkl','wb'));print(part,len(out),sum(len(r['f']) for r in out if 'f' in r))
