# netezire Taubin a unei plase inchise (nu o micsoreaza); varfurile cu fix=True raman pe loc, iar langa ele miscarea creste treptat
import numpy as np,scipy.sparse as sp
def neted(v,f,n=40,fix=None,la=.5,mu=-.515,rampa=None):
    v=np.asarray(v,float).copy();f=np.asarray(f);e=np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]];A=sp.csr_matrix((np.ones(len(e)*2),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),(len(v),)*2);A.data[:]=1;A=sp.diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A
    w=np.ones(len(v)) if rampa is None else np.clip(rampa,0,1).astype(float)
    if fix is not None: w=np.where(fix,0,w)
    for i in range(n): v+=w[:,None]*(la if i%2==0 else mu)*(A@v-v)
    return v
