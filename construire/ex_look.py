import nibabel as nib,numpy as np
from PIL import Image
i=nib.load('/home/user/w/ex/ex500.nii.gz');d=np.asarray(i.dataobj);print(d.shape,d.dtype,i.affine.tolist(),np.quantile(d[::4,::4,::4],[0,.01,.25,.5,.75,.9,.99,1]))
A=np.linalg.inv(i.affine);hi=np.quantile(d[::4,::4,::4],.995);u=np.clip(d/hi*255,0,255).astype(np.uint8);np.save('/home/user/w/ex/u500.npy',u)
def pl(ax,mm):
    p=[0,0,0,1];p[ax]=mm;k=int(round((A@p)[ax]));return np.rot90(np.take(u,k,ax))
I=[pl(0,-4),pl(0,-30),pl(1,-18),pl(1,-60),pl(2,4),pl(2,-30)]
W=Image.new('L',(1500,1500));x=y=0;h=0
for a in I:
    im=Image.fromarray(a)
    if x+im.width>1500:x=0;y+=h;h=0
    W.paste(im,(x,y));x+=im.width;h=max(h,im.height)
W.save('/home/user/w/ex/look.png')
