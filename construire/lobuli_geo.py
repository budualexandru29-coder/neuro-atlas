# Lobulii cerebelului in profunzime: numele de la suprafata (rep_zzz_cerebel.pkl) se propaga prin scoarta, pe scanarea de 0,2 mm, pe drumul cel mai scurt care nu trece prin fisuri sau prin substanta alba.
# Cele doua maluri ale unei fisuri primesc astfel lobulul de care tin, iar hotarul cade in fundul fisurii -> out/cbl_geo.npz (clase) ; folosit de ultim_tal.py
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba','fara_geo']+sys.argv[1:]
from ultim_tal import *
import re,edt as edt_
import ctypes,time
from scipy.ndimage import maximum_filter,minimum_filter,zoom,uniform_filter
if __name__=='__main__':
    t0=time.time();U=np.load(W+'ex/u200.npy',mmap_mode='r');OO=np.array([-98.05,-134.05,-72.05]);lo=np.round((np.array([-60,-98,-70.])-OO)/.2).astype(int);hi=np.round((np.array([60,-26,2.])-OO)/.2).astype(int);o=OO+lo*.2
    I=np.asarray(U[lo[2]:hi[2],lo[1]:hi[1],lo[0]:hi[0]]);n=I.shape;print(n)
    def _in(k): m=taietura(CP,CF,2,0,1,o[2]+.2*k,n[2],n[1],o[0],o[1],.2);return np.zeros(n[1:],bool) if m is None else m
    def _f(a): return gf(a,.6,mode='nearest')
    with Pool(4) as p: M=np.stack(p.map(_in,range(n[0]),chunksize=8))
    print('interior',M.sum()*.008,round(time.time()-t0))
    b=I[::5,::5,::5].astype(np.float32);b=gf(b,.6);b[b>240]=0;s=gf(maximum_filter(b,9),4);s=zoom(s,[n[i]/s.shape[i] for i in range(3)],order=1);s=s[:n[0],:n[1],:n[2]];s=np.pad(s,[(0,n[i]-s.shape[i]) for i in range(3)],'edge')
    J=gf(I.astype(np.float32),.55);r=J/np.maximum(s,60);inch=minimum_filter(maximum_filter(J,5),5)
    cw=np.load(W+'ex/cb_wm.npy',mmap_mode='r');co=np.load(W+'ex/cb_org.npy');A2=np.load(W+'ex/A200.npy')[:3,3]+.2*co[::-1];j0=np.round((o-A2)/.2).astype(int);WA=np.zeros(n,bool);s0=[max(0,-j) for j in j0[::-1]];q0=[max(0,j) for j in j0[::-1]];e=[min(n[i]-s0[i],cw.shape[i]-q0[i]) for i in range(3)];WA[tuple(slice(a,a+k) for a,k in zip(s0,e))]=np.asarray(cw[tuple(slice(a,a+k) for a,k in zip(q0,e))])>(.5 if cw.dtype.kind=='f' else 0)
    dW=distW=edt_.edt(np.ascontiguousarray(WA),parallel=4)*.2;dG=edt_.edt(np.ascontiguousarray(~WA),parallel=4)*.2
    bh=np.clip(((inch-J)/np.maximum(s,60)-.012)/.04,0,1);csf=np.clip((.55-r)/.15,0,1);bh[dG<.28]=0;csf[dG<.28]=0;c=1+40*np.maximum(bh,csf);c[WA]=2;c=c.astype(np.uint8);print('lumina scoartei',np.percentile(r[M],[5,25,50,75,95]).round(2),'alba',WA.sum()*.008,round(time.time()-t0))
    c[~M]=0;c[dW>.62]=0
    KL={};cls=np.zeros(1300,np.uint8);nume=[]
    for q in LOB:
        i=ID[q];b_=re.sub(r'-[sdv]$','',i) if not i.startswith(('lobulus-ix','lobulus-x-')) else i;b_='lobuli-v' if False else b_
        if b_ not in KL: KL[b_]=len(KL)+1;nume.append(b_)
        cls[q]=KL[b_]
    print(nume);g=CL!=ALBC;P=CP[g];q=CL[g].copy()
    # la mijloc, santul dintre crus II si VIIB urca pana la z=-38 (x=0): citit pe planurile sagitale
    zb=np.interp(abs(P[:,0]),[0,1.5,3],[-38,-40.3,-43.2]);t=(q==LB('VIIA, crus II','v'))&(abs(P[:,0])<3)&(P[:,2]<zb)&(P[:,1]>-83);print('crus II -> VIIB',t.sum());q[t]=LB('VIIB','v')
    lab=np.zeros(n,np.uint8);v=np.round((P-o)/.2).astype(int)[:,::-1];pr=np.full(n,99,np.uint8)
    for d in sorted([(a,b1,c1) for a in range(-3,4) for b1 in range(-3,4) for c1 in range(-3,4)],key=lambda d:sum(x*x for x in d)):
        w=v+d;ok=((w>=0)&(w<n)).all(1);w=w[ok];z=tuple(w.T);t=(c[z]>0)&(c[z]<6)&(lab[z]==0);z=tuple(w[t].T);lab[z]=cls[q[ok][t]]
    print('surse',(lab>0).sum(),round(time.time()-t0));L=ctypes.CDLL(W+'c/geo.so');dist=np.empty(n,np.uint32);c=np.ascontiguousarray(c);p=lambda a,t:a.ctypes.data_as(ctypes.POINTER(t))
    L.geo(p(c,ctypes.c_uint8),p(lab,ctypes.c_uint8),p(dist,ctypes.c_uint32),*[int(x) for x in n]);print('propagat',round(time.time()-t0),[(nume[i-1],int((lab==i).sum()*.008)) for i in range(1,len(nume)+1)])
    ix=edt(lab==0,return_distances=False,return_indices=True) if False else None
    np.savez_compressed(W+'out/cbl_geo.npz',lab=lab,o=o,nume=np.array(nume));print(round(time.time()-t0))
