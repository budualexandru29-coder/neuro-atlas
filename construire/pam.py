import nibabel as nib,numpy as np
P='/home/user/spinalcordtoolbox/pam50/'
for f in ['PAM50_cord','PAM50_levels','PAM50_spinal_levels','PAM50_label_disc','PAM50_rootlets','PAM50_gm']:
    i=nib.load(P+f'template/{f}.nii.gz'); d=np.asarray(i.dataobj); A=i.affine
    if f=='PAM50_cord': print(d.shape,A.tolist())
    p=np.argwhere(d>0.5); m=p@A[:3,:3].T+A[:3,3]; print(f,m.min(0).round(1),m.max(0).round(1))
    if f not in('PAM50_cord','PAM50_gm'):
        L=d[tuple(p.T)].round().astype(int); print({int(l):(m[L==l][:,2].min().round(0).item(),m[L==l][:,2].max().round(0).item(),int((L==l).sum())) for l in np.unique(L)})
i=nib.load(P+'atlas/PAM50_atlas_04.nii.gz');d=np.asarray(i.dataobj);p=np.argwhere(d>.5);print(i.shape,(p@i.affine[:3,:3].T+i.affine[:3,3]).min(0),(p@i.affine[:3,:3].T+i.affine[:3,3]).max(0),d.max())
