import numpy as np,nibabel as nib
from scipy.optimize import least_squares
from scipy.ndimage import map_coordinates
W='/home/user/w/tf/'
wm=nib.load(W+'tpl-MNI152NLin2009cAsym_res-01_label-WM_probseg.nii.gz');gm=nib.load(W+'tpl-MNI152NLin2009cAsym_res-01_label-GM_probseg.nii.gz');iv=np.linalg.inv(wm.affine)
w=wm.get_fdata(dtype=np.float32);g=gm.get_fdata(dtype=np.float32);b=w+g
A0=np.array([[.9975,-.0073,.0176,-.0429],[.0146,1.0009,-.0024,1.5496],[-.0130,-.0093,.9971,1.1840]])
vw=[];vp=[];nn=[]
for h in 'LR':
    a,f=nib.load(f'{W}tpl-fsaverage_hemi-{h}_den-164k_white.surf.gii').agg_data();p,_=nib.load(f'{W}tpl-fsaverage_hemi-{h}_den-164k_pial.surf.gii').agg_data()
    lab=nib.load(f'{W}tpl-fsaverage_hemi-{h}_den-164k_atlas-Destrieux2009_dseg.label.gii').agg_data()
    k=(lab!=1644825)&(lab!=0); vw.append(a[k][::12]);vp.append(p[k][::12])
vw=np.concatenate(vw);vp=np.concatenate(vp)
def s(V,x): 
    q=x@iv[:3,:3].T+iv[:3,3]; return map_coordinates(V,q.T,order=1,mode='nearest')
def res(p):
    A=p.reshape(3,4); a=vw@A[:,:3].T+A[:,3]; c=vp@A[:,:3].T+A[:,3]
    return np.r_[s(w,a)-.5, s(b,c)-.6]
r0=res(A0.ravel()); o=least_squares(res,A0.ravel(),loss='soft_l1',f_scale=.2,x_scale=np.tile([.01,.01,.01,1],3))
A=o.x.reshape(3,4); print('rms',np.sqrt((r0**2).mean()),np.sqrt((o.fun**2).mean()));print(A); c=np.array([[60,0,0],[-60,0,0],[0,60,0],[0,-90,0],[0,0,70]])
print('shift vs FS matrix',(c@A[:,:3].T+A[:,3])-(c@A0[:,:3].T+A0[:,3])); np.save('/home/user/w/out/A_fs2mni.npy',A)
