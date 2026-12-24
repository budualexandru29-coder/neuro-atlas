import pickle,re,numpy as np,nibabel as nib
from scipy.spatial import cKDTree
W='/home/user/w/'
S={r['name']:r for r in pickle.load(open(W+'out/NervousSystem100.pkl','rb')) if r['v'] is not None and len(r['v'])}
M=dict([('G_precentral','Precentral gyrus'),('G_postcentral','Postcentral gyrus'),('S_central','Central sulcus'),('G_front_sup','Superior frontal gyrus'),('G_front_middle','Middle frontal gyrus'),('G_cuneus','Cuneus'),('S_calcarine','Calcarine sulcus'),('G_temporal_middle','Middle temporal gyrus'),('G_temporal_inf','Inferior temporal gyrus'),('Pole_temporal','Temporal pole'),('Pole_occipital','Occipital pole'),('G_pariet_inf-Angular','Angular gyrus'),('G_precuneus','Precuneus'),('G_rectus','Straight gyrus (Gyrus rectus)'),('G_oc-temp_med-Lingual','Lingual gyrus'),('S_temporal_sup','Superior temporal sulcus'),('S_front_sup','Superior frontal sulcus'),('G_parietal_sup','Superior parietal lobule')])
P=[];Q=[];F={}
for h in 'LR':
    v,f=nib.load(f'{W}tf/tpl-fsaverage_hemi-{h}_den-164k_pial.surf.gii').agg_data()
    g=nib.load(f'{W}tf/tpl-fsaverage_hemi-{h}_den-164k_atlas-Destrieux2009_dseg.label.gii'); lab=g.agg_data(); names=g.labeltable.get_labels_as_dict()
    names={k:(n.decode() if isinstance(n,bytes) else n) for k,n in names.items()}
    F[h]=(v,f,lab,names)
    inv={n:k for k,n in names.items()}
    for a,b in M.items():
        k=[x for n,x in inv.items() if n.endswith(a)]
        z=S[b+'.'+h.lower()]
        P.append(v[lab==k[0]].mean(0)); Q.append(z['v'].mean(0))
P=np.array(P);Q=np.array(Q)
def aff(p,q):
    X=np.linalg.lstsq(np.c_[p,np.ones(len(p))],q,rcond=None)[0]; return X.T
A=aff(P,Q); print('centroid resid',np.abs(np.c_[P,np.ones(len(P))]@A.T-Q).max(),'cm');print(A)
# icp
src=np.r_[F['L'][0],F['R'][0]]
zz=np.concatenate([r['v'] for n,r in S.items() if any('Cerebral' in p or 'lobe' in p.lower() for p in r['path']) and re.search(r'(gyr|sulc|pole|cuneus|lobule|plane|insula)',n,re.I)])
print(len(zz),len(np.unique(zz.round(4),axis=0)))
zz=np.unique(zz.round(5),axis=0)
for it in range(30):
    t=cKDTree(np.c_[src,np.ones(len(src))]@A.T); d,i=t.query(zz); ok=d<np.quantile(d,.95); A=aff(src[i[ok]],zz[ok])
print('icp mm median,p95,max',np.quantile(d*10,[.5,.95,1])); print(A); print('scales',np.linalg.svd(A[:,:3])[1]*10)
np.save(W+'out/A_fs2z.npy',A)
