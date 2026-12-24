# ex200.nii.gz (float32) -> u200.npy (uint8, ordinea z,y,x), citit in flux
import gzip,struct,numpy as np,nibabel as nib
f=gzip.open('/home/user/w/ex/ex200.nii.gz','rb');h=f.read(352);nx,ny,nz=struct.unpack('<3h',h[42:48]);dt=struct.unpack('<h',h[70:72])[0]
A=nib.Nifti1Header(h[:348],check=False).get_best_affine();print(nx,ny,nz,dt,A.tolist());vo=int(struct.unpack('<f',h[108:112])[0]);f.read(vo-352)
o=np.lib.format.open_memmap('/home/user/w/ex/u200.npy','w+',np.uint8,(nz,ny,nx));t=np.dtype('<f4') if dt==16 else None
for k in range(nz): o[k]=np.clip(np.frombuffer(f.read(nx*ny*t.itemsize),t).reshape(ny,nx)*(255/45.),0,255)
np.save('/home/user/w/ex/A200.npy',A)
