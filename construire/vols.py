import sys;sys.path.insert(0,'/home/user/w/scripts')
from common import *
import json,gzip,h5py
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates,distance_transform_edt
D=json.loads(open(W+'site/data/atlas.json',encoding='utf8').read());ID={e['id']:i+1 for i,e in enumerate(D['structuri'])}
by={(e['src'],e['la'],e['s']):e['id'] for e in D['structuri']}
NM={}
for l in open(W+'scripts/names1.txt',encoding='utf8'):
    if l[0]!='#': a=l.rstrip('\n').split('|');NM.setdefault(a[0],{})[a[1]]=a[3]
idx=lambda s,k,sd:ID[by[(s,NM[s][k],sd)]]
t1,A=vol('tpl-MNI152NLin2009cAsym_res-01_T1w.nii.gz');t1=np.asarray(t1,np.float32);sh=t1.shape;print(sh,A.tolist())
S,As=vol('tpl-MNI152NLin2009cAsym_seg-aseg_res-1_dseg.nii.gz');assert np.allclose(A,As) and S.shape==sh
L=np.zeros(sh,np.uint16)
ctx=np.isin(S,[3,42]);ii=np.argwhere(ctx);p=ap(A,ii)
M=np.load(W+'out/A_fs2mni.npy');M=np.r_[M,[[0,0,0,1]]]
for h,sd,lb in(('L','s',3),('R','d',42)):
    P=nib.load(f'{TF}tpl-fsaverage_hemi-{h}_den-164k_pial.surf.gii').agg_data()[0];Q=nib.load(f'{TF}tpl-fsaverage_hemi-{h}_den-164k_white.surf.gii').agg_data()[0]
    g=nib.load(f'{TF}tpl-fsaverage_hemi-{h}_den-164k_atlas-Destrieux2009_dseg.label.gii');lab=g.agg_data();nm={k:(x.decode() if isinstance(x,bytes) else x) for k,x in g.labeltable.get_labels_as_dict().items()}
    v=ap(M,(P+Q)/2.)+np.load(W+f'out/tot_{h}.npy');lut={}
    for k,x in nm.items():
        k2=x[2:] if x[:2] in('L_','R_') else x
        lut[k]=idx('D',k2,sd) if k2 in NM['D'] else 0
    m=S[tuple(ii.T)]==lb;q=ii[m];L[tuple(q.T)]=np.array([lut[x] for x in lab[cKDTree(v).query(p[m])[1]]],np.uint16)
B,_=vol('tpl-MNI152NLin2009cAsym_seg-brainstem_res-1_dseg.nii.gz')
for k in('173','174','175'): L[B==int(k)]=idx('B',k,'')
for k in NM['A']:
    q=k.split('/')
    for a,sd in zip(q,('s','d') if len(q)>1 else ('',)): L[np.isin(S,[int(x) for x in a.split(',')])]=idx('A',k,sd)
# cerebel: voxel 2009c -> 6Asym
C,Ac=vol('tpl-MNI152NLin6Asym_atlas-Diedrichsen2009_res-1_dseg.nii.gz');cb=np.argwhere(np.isin(S,[7,8,46,47]));q=ap(A,cb)*[-1,-1,1]
with h5py.File(TF+'tpl-MNI152NLin2009cAsym_from-MNI152NLin6Asym_mode-image_xfm.h5') as h:
    G=h['TransformGroup']
    for k in sorted(G,key=int)[::-1]:
        t=G[k]['TransformType'][()][0].decode()
        if 'Composite' in t: continue
        pk=[x for x in G[k] if 'Parameters' in x and 'Fixed' not in x][0];fk=[x for x in G[k] if 'FixedParameters' in x][0];pr=G[k][pk][()];fx=G[k][fk][()]
        if 'Displacement' in t:
            z=fx[:3].astype(int);d=pr.reshape(z[2],z[1],z[0],3);ix=((q-fx[3:6])@fx[9:18].reshape(3,3))/fx[6:9];q=q+np.stack([map_coordinates(d[...,c],ix[:,::-1].T,order=1,mode='nearest') for c in range(3)],1)
        else: q=(q-fx[:3])@pr[:9].reshape(3,3).T+fx[:3]+pr[9:12]
j=np.round(ap(np.linalg.inv(Ac),q*[-1,-1,1])).astype(int);j=np.clip(j,0,np.array(C.shape)-1)
lab='Left_I_IV Right_I_IV Left_V Right_V Left_VI Vermis_VI Right_VI Left_CrusI Vermis_CrusI Right_CrusI Left_CrusII Vermis_CrusII Right_CrusII Left_VIIb Vermis_VIIb Right_VIIb Left_VIIIa Vermis_VIIIa Right_VIIIa Left_VIIIb Vermis_VIIIb Right_VIIIb Left_IX Vermis_IX Right_IX Left_X Vermis_X Right_X Left_Dentate Right_Dentate Left_Interposed Right_Interposed Left_Fastigial Right_Fastigial'.split()
cl=[0]
for n in lab:
    s,k=n.split('_',1);sd={'Left':'s','Right':'d','Vermis':'v'}[s];cl.append(ID.get(by.get(('C',NM['C'][k],sd),''),0))
L[tuple(cb.T)]=np.array(cl,np.uint16)[np.asarray(C)[tuple(j.T)].astype(int)]
V,Am=vol('tpl-MNI152NLin2009cAsym_atlas-MASSP20_res-1_dseg.nii.gz');print('massp',V.shape,np.allclose(A,Am))
mt={1:'caudate',3:'subthalamic-nuclei',5:'substantia-nigra',7:'red-nucleus',9:'globus-pallidus-interna',11:'globus-pallidus-externa',21:'internal-capsule',23:'ventral-tegmental-area',28:'pedunculopontine-nucleus',30:'claustrum',32:'inferior-colliculus',34:'superior-colliculus',36:'lateral-habenula',38:'putamen',40:'nucleus-accumbens',56:'cholinergic-forebrain-nuclei'}
def put(V,l,i,Af):
    q=np.argwhere(np.isin(V,l));k=np.round(ap(np.linalg.inv(A),ap(Af,q))).astype(int);ok=((k>=0)&(k<np.array(sh))).all(1);L[tuple(k[ok].T)]=i
for k,x in mt.items(): put(V,[k],idx('M',x,'s'),Am);put(V,[k+1],idx('M',x,'d'),Am)
for k,x in{25:'fornix',54:'anterior-commissure',55:'posterior-commissure',58:'dorsal-raphe-nuclei',59:'median-raphe-nuclei'}.items(): put(V,[k],idx('M',x,''),Am)
put(V,[26,27],idx('M','periaqueductal-grey',''),Am)
tb={l.split('\t')[1]:int(l.split('\t')[0]) for l in open(TF+'tpl-MNI152NLin2009cAsym_seg-thalamicNuclei_dseg.tsv').read().splitlines()[1:]}
V,At=vol('tpl-MNI152NLin2009cAsym_seg-thalamicNuclei_res-1_dseg.nii.gz')
for k in NM['T']: put(V,[tb['Left-'+k]],idx('T',k,'s'),At);put(V,[tb['Right-'+k]],idx('T',k,'d'),At)
V,At=vol('tpl-MNI152NLin2009cAsym_seg-hippocampusAmygdala_res-1_dseg.nii.gz');X=np.arange(sh[0])*A[0,0]+A[0,3]
for k in NM['H']:
    l=[int(x) for x in k.split(',')]
    for sd,mm in(('s',X<0),('d',X>0)): put(V*mm[:,None,None],l,idx('H',k,sd),At)
# taie la cutia utila si scrie
lo=np.array([0,0,0]);
hi=np.quantile(t1[S>0],.995);u=np.clip(t1/hi*235,0,255).astype(np.uint8)
from scipy.ndimage import label,binary_dilation,binary_opening
c_,_=label(binary_opening(u>26,iterations=2));m_=binary_dilation(c_==np.bincount(c_.ravel())[1:].argmax()+1,iterations=3)
u[~m_&(L==0)]=0
def pk(a): return a.transpose(2,1,0)
a=pk(u).astype(np.int16);d=(np.diff(a,axis=2,prepend=0)&255).astype(np.uint8)
z=gzip.compress(d.tobytes(),9,mtime=0);open(W+'site/data/irm.bin','wb').write(z);print('irm MB',len(z)/1e6)
b=pk(L).astype('<u2').tobytes();b=np.frombuffer(b,np.uint8).reshape(-1,2).T.tobytes();z=gzip.compress(b,9,mtime=0);open(W+'site/data/etichete.bin','wb').write(z);print('etichete MB',len(z)/1e6,len(np.unique(L))-1,'etichete')
json.dump(dict(dim=list(sh),org=[float(x) for x in A[:3,3]]),open(W+'site/data/irm.json','w'))
import collections;print('cortex etichetat',(L[ctx]>0).mean())
