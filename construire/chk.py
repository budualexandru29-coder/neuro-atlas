import pickle,numpy as np,nibabel as nib
W='/home/user/w/'
S={r['name']:r for r in pickle.load(open(W+'out/NervousSystem100.pkl','rb')) if r['v'] is not None and len(r['v'])}
h=lambda A:np.r_[A,[[0,0,0,1]]]
T=h(np.load(W+'out/A_fs2z.npy'))@np.linalg.inv(h(np.load(W+'out/A_fs2mni.npy')))
np.save(W+'out/T0.npy',T)
def load(f): i=nib.load(W+'tf/'+f); return np.asarray(i.dataobj).astype(int),i.affine
aseg,A=load('tpl-MNI152NLin2009cAsym_seg-aseg_res-1_dseg.nii.gz'); mas,A2=load('tpl-MNI152NLin2009cAsym_atlas-MASSP20_res-1_dseg.nii.gz')
def bx(V,A,l):
    q=np.argwhere(np.isin(V,l)); p=q@A[:3,:3].T+A[:3,3]; z=p@T[:3,:3].T+T[:3,3]; return z*10
for n,V,Af,l in [('Thalamus.l',aseg,A,[10]),('Thalamus.r',aseg,A,[49]),('Caudate nucleus.l',mas,A2,[1]),('Putamen.l',mas,A2,[38]),('Putamen.r',mas,A2,[39]),('Hippocampus.l',aseg,A,[17]),('Amygdaloid body.l',aseg,A,[18]),('Lateral ventricle.l',aseg,A,[4,5]),('Third ventricle',aseg,A,[14]),('Fourth ventricle',aseg,A,[15]),('Red nucleus.l',mas,A2,[7]),('Superior colliculus.l',mas,A2,[34]),('Anterior commissure',mas,A2,[54]),('Corpus callosum',aseg,A,[251,252,253,254,255]),('Optic chiasm.l',aseg,A,[85]),('Brainstem',aseg,A,[16]),('Cerebellum',aseg,A,[8,47,7,46])]:
    if n=='Brainstem': v=np.concatenate([S[k]['v'] for k in S if k.split('.')[0] in('Midbrain','Pons','Medulla oblongata')and len(S[k]['f'])>100])
    elif n=='Cerebellum': v=np.concatenate([S[k]['v'] for k in S if any(t in k for t in('lobule.','semilunar','Tonsil','vermis','Declive','Culmen'))and 'parietal' not in k])
    else: v=S[n]['v']
    v=v*10; z=bx(V,Af,l); c=lambda q:(q.max(0)+q.min(0))/2
    print(f'{n:22s} dC(mm)',np.round(c(z)-c(v),1),' size Z',np.round(np.ptp(v,0),0),' atlas',np.round(np.ptp(z,0),0))
v,f=S['Spinal cord.j']['v'],0
for k in ['White matter of spinal cord','Spinal dura','Cauda equina','Medulla oblongata.l','Precentral gyrus.l','Pons.l']: print(k,S[k]['v'].min(0).round(1),S[k]['v'].max(0).round(1))
