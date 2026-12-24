import pickle,numpy as np,nibabel as nib
W='/home/user/w/'
S={r['name']:r for r in pickle.load(open(W+'out/NervousSystem100.pkl','rb')) if r['v'] is not None and len(r['v'])}
T=np.load(W+'out/T0.npy')
i=nib.load(W+'tf/tpl-MNI152NLin2009cAsym_seg-brainstem_res-1_dseg.nii.gz');V=np.asarray(i.dataobj).astype(int);A=i.affine
for n,l,k in [('Midbrain',173,['Midbrain.l','Midbrain.r']),('Pons',174,['Pons.l','Pons.r']),('Medulla',175,['Medulla oblongata.l','Medulla oblongata.r'])]:
    p=np.argwhere(V==l)@A[:3,:3].T+A[:3,3]; z=(p@T[:3,:3].T+T[:3,3])*10; v=np.concatenate([S[q]['v'] for q in k])*10
    print(n,'mni',p.min(0),p.max(0)); 
    for q,w in((z,'atl'),(v,'Z  ')): print('  ',w,q.min(0).round(0),q.max(0).round(0),q.mean(0).round(1))
# by level: center in Z for both
p=np.argwhere(V>0)@A[:3,:3].T+A[:3,3]; z=(p@T[:3,:3].T+T[:3,3])*10
v=np.concatenate([S[q]['v'] for q in S if q.split('.')[0] in('Midbrain','Pons','Medulla oblongata') and len(S[q]['f'])>100])*10
for y in range(1535,1640,6):
    a=z[abs(z[:,1]-y)<3];b=v[abs(v[:,1]-y)<3]
    f=lambda q:(q[:,2].min().round(0),q[:,2].max().round(0),np.ptp(q[:,0]).round(0)) if len(q)>5 else None
    print(y,'atl',f(a),'Z',f(b))
c=S['White matter of spinal cord']['v']*10
for y in range(1050,1550,25):
    q=c[abs(c[:,1]-y)<13]; print(y,q.min(0).round(1),q.max(0).round(1)) if len(q) else None
for k in S:
    if k in('Atlas (C1)',): print(k)
B={r['name']:r for r in pickle.load(open(W+'out/SkeletalSystem100.pkl','rb')) if r['v'] is not None and len(r['v'])}
for n in ['Occipital bone','Atlas (C1)','Axis (C2)']+['Vertebra '+a for a in 'C3 C4 C5 C6 C7 T1 T6 T12 L1 L2 L5'.split()]: q=B[n]['v']*10; print(n,q.min(0).round(0),q.max(0).round(0))
