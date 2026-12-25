# Suprafata piala pe emisfere: camp neted din masca, santuri deschise ~0,8 mm, netezire puternica pe suprafata (fara pierdere de volum)
import numpy as np,sys,time,fast_simplification as fs,edt as edt_
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.ndimage import gaussian_filter as gf,map_coordinates as mc,binary_dilation as dil
from skimage.measure import marching_cubes
X='/home/user/w/ex/';t0=time.time();say=lambda *a:print(round(time.time()-t0),*a,flush=True)
C=np.load(X+'crop.npy');B=np.load(X+'A400.npy');O=B[:3,3]+.4*C[::-1,0]
def lapl(n,f):
    e=np.vstack([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]);e=np.vstack([e,e[:,::-1]]);A=sp.csr_matrix((np.ones(len(e),np.float32),(e[:,0],e[:,1])),(n,n));A.data[:]=1;return sp.diags((1/np.maximum(np.asarray(A.sum(1)).ravel(),1)).astype(np.float32))@A
def taubin(v,f,n,l=.6,m=-.62):
    A=lapl(len(v),f);v=v.astype(np.float32)
    for _ in range(n):
        for k in(l,m): v=v+k*(A@v-v)
    return v
if __name__=='__main__':
    H=sys.argv[1];q=dict(L=1,R=2)[H];n1=int(sys.argv[2]) if len(sys.argv)>2 else 30
    b=np.load(X+'br.npy',mmap_mode='r');sk=np.load(X+'sk.npy',mmap_mode='r');b=np.asarray(b)==q;xs=np.where(b.any((0,1)))[0];x0=max(xs[0]-3,0);x1=xs[-1]+4;b=b[:,:,x0:x1];s=np.asarray(sk[:,:,x0:x1])
    b=np.pad(b,3);s=np.pad(s,3)
    # punti si fire subtiri intre maluri (sub 2,6 mm) si gropite de vase: deschidere, apoi inchidere care respecta santurile mari
    from scipy.ndimage import label
    ed=lambda m:edt_.edt(np.ascontiguousarray(m),parallel=3)*.4
    core=ed(ed(b)<=1.3)>1.3;core&=b;c_,k_=label(b&~core);z_=np.bincount(c_.ravel());big=(z_>4000)[c_]&(c_>0)&(ed(b)>.7);b=core|big;l_,_=label(b);z_=np.bincount(l_.ravel());z_[0]=0;b=l_==z_.argmax();say('deschis')
    fill=(ed(ed(~b)<=1.)>1.)&~b;fill&=~(ed(~s)<.5);s=s|(~b&False);b|=fill
    l_,_=label(~b);z_=np.bincount(l_.ravel());b|=(z_<3000)[l_]&(l_>0);say('inchis',int(fill.sum()))
    # gropi si tuneluri scurte la suprafata (vase, pia): spatiul din primii 3,5 mm care nu face parte dintr-un sant
    r=6/.4;pad=np.pad(b,20);dd=edt_.edt(~pad,parallel=3)<=r;hull=(edt_.edt(dd,parallel=3)>r)|pad;dp=(edt_.edt(hull,parallel=3)*.4)[20:-20,20:-20,20:-20];del dd,hull,pad
    sh=~b&(dp>0)&(dp<3.5);l_,k_=label(sh,np.ones((3,3,3)));z_=np.bincount(l_.ravel());from scipy.ndimage import find_objects
    bad=np.zeros(k_+1,bool)
    for i,o_ in enumerate(find_objects(l_),1): bad[i]=max(q_.stop-q_.start for q_ in o_)*.4<9 and z_[i]>0
    dn=gf(sh.astype(np.float32),4.);dn/=np.maximum(gf(((dp>0)&(dp<3.5)).astype(np.float32),4.),.05);f_=bad[l_]|(sh&(dn<.17)&(dp>.2));g_=ed(~f_)<=.5;b|=f_|(g_&(dp<3.5)&(dp>0)&s);s&=~(ed(~f_)<=.9);say('gropi umplute',int(bad.sum()),int(f_.sum()))
    w=gf(b.astype(np.float32),.85);w=np.minimum(w,1-.75*np.clip(gf(s.astype(np.float32),.8)*1.5,0,1)) # santul ramane deschis si unde bariera are un singur voxel
    # gropite si siruri de gauri aparute dupa netezire: cavitati sub 2,4 mm latime si sub 6 mm lungime care ajung la suprafata
    dps=dp
    from scipy.ndimage import find_objects
    for tur in range(2):
        V=w>.5;inch=(ed(ed(~V)<=1.2)>1.2)&~V&(dps<4.);l_,k_=label(inch,np.ones((3,3,3)));z_=np.bincount(l_.ravel());bad=np.zeros(k_+1,bool)
        for i,o_ in enumerate(find_objects(l_),1): bad[i]=max(q_.stop-q_.start for q_ in o_)*.4<6 and z_[i]>1 and dps[o_][l_[o_]==i].min()<1.6
        P=bad[l_]|(inch&(dps<=.8)&bad[l_]);w=np.maximum(w,np.clip(gf((ed(~P)<=.45).astype(np.float32),.7)*1.5,0,1));say('gauri inchise',int(bad.sum()),int(P.sum()))
    v,t,_,_=marching_cubes(w,.5);nc,cc=connected_components(sp.csr_matrix((np.ones(len(t)*2),(np.r_[t[:,0],t[:,1]],np.r_[t[:,1],t[:,2]])),(len(v),)*2),directed=False);z=np.bincount(cc);k=cc==z.argmax();ix=np.cumsum(k)-1;t=ix[t[k[t[:,0]]]];v=v[k]
    e=len(v)-len(t)/2;say(H,'mc',len(v),'componente',nc,'manere',int(1-e/2))
    v=taubin(v,t,n1);say('netezit')
    r=9/.4;pad=np.pad(b,30);dd=edt_.edt(~pad,parallel=4)<=r;hull=(edt_.edt(dd,parallel=4)>r)|pad;dep=(edt_.edt(hull,parallel=4)*.4).astype(np.float32)[30:-30,30:-30,30:-30]
    vs,ts=v,t.astype(np.int32)
    for ag in(5,7,8):
        if len(ts)>350000: vs,ts=fs.simplify(vs,ts,target_count=340000,agg=ag)
    vs=taubin(vs,ts,4)
    # normale din triunghiuri, netezite o data
    p=vs[:,::-1]*.4+O+[(x0-3)*.4,-1.2,-1.2];fn=np.cross(p[ts[:,1]]-p[ts[:,0]],p[ts[:,2]]-p[ts[:,0]]);n=np.zeros_like(p)
    for k in range(3): np.add.at(n,ts[:,k],fn)
    g=np.stack([mc(w,(vs+o).T,order=1)-mc(w,(vs-o).T,order=1) for o in np.eye(3)[::-1]*1.],1);s_=-np.sign((g*n).sum(1).sum());n*=s_
    if s_<0: ts=ts[:,::-1]
    A=lapl(len(p),ts);n/=np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-9);n=.5*n+.5*(A@n);n/=np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-9)
    d=mc(dep,(vs+n[:,::-1]*.5).T,order=1);say(len(p),len(ts),'arie cm2',np.linalg.norm(fn,axis=1).sum()/200,'adancime',np.quantile(d,[.05,.5,.95]).round(1))
    np.savez(X+f'pial_{H}.npz',v=p.astype(np.float32),f=ts.astype(np.int32),n=n.astype(np.float32),d=d.astype(np.float32))
