# Scanarea la 100 um (float32, nifti comprimat) -> hd/u100.npy (uint8, ordinea z,y,x), decupata la cutia sectiunilor, citita in flux
import struct,time,numpy as np,nibabel as nib,rapidgzip
X='/home/user/w/hd/';t0=time.time();f=rapidgzip.open(X+'ex100.nii.gz',parallelization=4)
def cit(n):
    b=bytearray()
    while len(b)<n:
        c=f.read(n-len(b))
        if not c: raise EOFError(len(b))
        b+=c
    return b
h=cit(352);nx,ny,nz=struct.unpack('<3h',h[42:48]);dt=struct.unpack('<h',h[70:72])[0];vo=int(struct.unpack('<f',h[108:112])[0]);A=nib.Nifti1Header(bytes(h[:348]),check=False).get_best_affine();print(nx,ny,nz,dt,A.tolist(),flush=True)
if vo>352: cit(vo-352)
org=np.array([-73.,-109.,-72.]);d=np.array([1460,1870,1560]);i0=np.round((org-A[:3,3])/.1).astype(int);i0=np.maximum(i0,0);d=np.minimum(d,np.array([nx,ny,nz])-i0);A[:3,3]+=.1*i0;np.save(X+'A100.npy',A);print(i0,d,A[:3,3])
t=np.dtype({16:'<f4',4:'<i2',2:'u1',512:'<u2'}[dt]);o=np.lib.format.open_memmap(X+'u100.npy','w+',np.uint8,tuple(int(q) for q in d[::-1]))
for k in range(i0[2]+d[2]):
    b=cit(nx*ny*t.itemsize)
    if k>=i0[2]: o[k-i0[2]]=np.clip(np.frombuffer(b,t).reshape(ny,nx)[i0[1]:i0[1]+d[1],i0[0]:i0[0]+d[0]]*(255/45.),0,255)
    if k%200==0: print(k,round(time.time()-t0),flush=True)
o.flush();print('gata',round(time.time()-t0))
