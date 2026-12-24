import nibabel as nb,numpy as np,time
i=nb.load('/home/user/w/neu/MNI152b_atlas_labels_0.25mm.nii.gz');print(i.shape,i.get_data_dtype(),i.affine.round(3).tolist(),flush=True)
A=i.affine;inv=np.linalg.inv(A);a=inv@[-45,-45,-35,1];b=inv@[45,40,25,1];lo=np.floor(np.minimum(a,b)[:3]).astype(int);hi=np.ceil(np.maximum(a,b)[:3]).astype(int)
d=np.asarray(i.dataobj[lo[0]:hi[0],lo[1]:hi[1],lo[2]:hi[2]]);d=np.round(d).astype(np.uint8);B=A.copy();B[:3,3]=A[:3,:3]@lo+A[:3,3];np.savez('/home/user/w/neu/crop.npz',L=d,A=B)
z=np.argwhere(d);l=d[tuple(z.T)];q=z@B[:3,:3].T+B[:3,3]
for k in np.unique(l): p=q[l==k];print(k,round(len(p)/64,1),p.mean(0).round(1),p.min(0).round(1),p.max(0).round(1))
