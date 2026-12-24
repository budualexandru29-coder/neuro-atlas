import gzip,struct,numpy as np
T={0:np.float64,1:np.float32,2:np.int32,3:np.int16,4:np.uint16,5:np.uint8}
def read(p):
    b=gzip.open(p).read(); o=0; r={}
    while o+20<=len(b):
        t,m,n,im,nl=struct.unpack_from('<5i',b,o); o+=20
        name=b[o:o+nl-1].decode('latin1'); o+=nl
        d=np.dtype(T[(t//10)%10]); c=m*n*d.itemsize
        a=np.frombuffer(b,d,m*n,o); o+=c
        r[name]=a if 1 in(m,n) else a.reshape(n,m)
    return r
