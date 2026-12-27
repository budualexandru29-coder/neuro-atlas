# Umflatura lombara a maduvei. Forma sectiunii ramane cea din PAM50, dar sablonul are sub T10 doar 34-40 mm2; aria se aduce la valoarea masurata la fiecare nivel:
#   T10-T12 (vertebre, pe felia PAM50): Joo 2025, Korean J Radiol 26:146 (28 persoane, 3T); segmentele L4-S3: Frostell 2016, Front Neurol 7:238 (diametre pe segmente).
# phi(v): maduva se mareste radial in jurul axului ei; spatiul dintre maduva si sacul dural se comprima, sacul ramane pe loc.
import sys,json,os,shutil;sys.path.insert(0,'/home/user/w/scripts')
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter1d
W='/home/user/w/';BZ=W+'out/maduva-sectiuni_pam50.json'
if not os.path.exists(BZ): shutil.copy(W+'site/data/maduva-sectiuni.json',BZ)
NIV=json.load(open(BZ));YN=np.array([r['y'] for r in NIV]);ZN=np.array([r['z'] for r in NIV],float)
def poli(c): c=np.array(c,float).reshape(-1,2);return c
def aria(c): x,y=poli(c).T;return abs((x*np.roll(y,-1)-np.roll(x,-1)*y).sum())/1e4
AN=np.array([aria(r['c']) for r in NIV])
_z,_a=zip(*[(44,1.9),(56,4.),(68,10.),(80,18.),(92,29.),(104,41.),(116,51.),(126,55.5),(137,58.5),(150,59.),(164,57.5),(180,54.),(200,50.6),(230,45.5),(261,41.2),(316,37.4)])
AT=PchipInterpolator(_z,_a) # aria tinta (mm2) pe felia PAM50
KN=np.where(ZN<=316,np.sqrt(AT(np.clip(ZN,44,316))/AN),np.sqrt(37.4/np.interp(316,ZN[::-1],AN[::-1])));KN=np.where(ZN>316,1+(KN-1)*np.clip((400-ZN)/84,0,1),KN);KN=gaussian_filter1d(KN,1.2,mode='nearest')
_o=np.argsort(YN);K=lambda y:np.interp(y,YN[_o],KN[_o])*np.clip((y-YN.min()+12)/12,0,1)+1-np.clip((y-YN.min()+12)/12,0,1) # sub con (filum terminale) revine la 1
AX=np.array(json.load(open(W+'site/data/atlas.json'))['meta']['ax'],float);z0=lambda y:np.interp(y,AX[:,0],gaussian_filter1d(AX[:,1],1.));_g=np.arange(AX[0,0],AX[-1,0],.5);_t=np.gradient(z0(_g),_g)
def local(v): # inaltimea pe ax, lateral, anterior, restul de-a lungul axului
    y=v[:,1].copy()
    for _ in range(6):
        s=np.interp(y,_g,_t);t=np.c_[np.zeros(len(v)),np.ones(len(v)),s]/np.sqrt(1+s*s)[:,None];p=np.c_[np.zeros(len(v)),y,z0(y)];q=((v-p)*t).sum(1);y=y+q*t[:,1]
    s=np.interp(y,_g,_t);t=np.c_[np.zeros(len(v)),np.ones(len(v)),s]/np.sqrt(1+s*s)[:,None];n=np.c_[np.zeros(len(v)),-t[:,2],t[:,1]];p=np.c_[np.zeros(len(v)),y,z0(y)];d=v-p
    return y,d[:,0],(d*n).sum(1),(d*t).sum(1),p,n,t
TH=np.linspace(-np.pi,np.pi,121)
def polar(sx,sy,maxim): # raza (prima sau ultima intersectie) a unor segmente [n,2] fata de origine, pe directiile TH
    o=np.full(len(TH),np.nan)
    for i,th in enumerate(TH):
        c,s=np.cos(th),np.sin(th);a=sx*np.array(1.)*(-s)+sy*c;m=a[:,0]*a[:,1]<=0
        if not m.any(): continue
        w=a[m,0]/(a[m,0]-a[m,1]+1e-12);r=(sx[m,0]+w*(sx[m,1]-sx[m,0]))*c+(sy[m,0]+w*(sy[m,1]-sy[m,0]))*s;r=r[r>.05]
        if len(r): o[i]=r.max() if maxim else r.min()
    k=np.isfinite(o)
    return np.interp(TH,TH[k],o[k],period=2*np.pi) if k.any() else o
DURA=None # forma de plecare a sacului (o pune grosimi.py)
def tabel():
    import citire
    RC=[]
    for r in NIV: c=poli(r['c'])/100;c=np.r_[c,(c*[-1,1])[::-1]];d=np.roll(c,-1,0);RC.append(polar(np.c_[c[:,0],d[:,0]],np.c_[c[:,1],d[:,1]],True))
    v,f=DURA or citire.ia(next(s for s in citire.S if s['id']=='dura-mater-spinalis'));y,x,a,_,_,_,_=local(v);YD=np.arange(1090,1262,4.);RD=[]
    for h in YD:
        d=y[f]-h;S=[]
        for i,j in((0,1),(1,2),(2,0)):
            m=d[:,i]*d[:,j]<0;w=np.where(m,d[:,i]/(d[:,i]-d[:,j]+1e-12),np.nan)[:,None];S.append(np.c_[x[f[:,i]],a[f[:,i]]]+w*(np.c_[x[f[:,j]],a[f[:,j]]]-np.c_[x[f[:,i]],a[f[:,i]]]))
        S=np.stack(S,1);m=np.isfinite(S[:,:,0]).sum(1)==2;S=S[m];S=S[np.isfinite(S[:,:,0])].reshape(-1,2,2);RD.append(polar(S[:,:,0],S[:,:,1],False))
    from scipy.ndimage import median_filter,maximum_filter1d
    RC=np.array(RC);RC=np.c_[RC[:,:-1]];RC=gaussian_filter1d(maximum_filter1d(RC,15,axis=1,mode='wrap'),2.,axis=1,mode='wrap');RC=np.c_[RC,RC[:,0]] # fisura anterioara se umple
    RD=median_filter(np.array(RD),(7,1),mode='nearest') # tecile radacinilor nu se citesc drept perete al sacului
    kd=np.array([[np.interp(h,YN[_o],RC[_o,i]*KN[_o]) for i in range(len(TH))] for h in YD])+1.;kd[YD<1112]=0;R2=np.maximum(RD,kd);d=R2-RD;d=np.c_[d[:,:-1]];d=gaussian_filter1d(gaussian_filter1d(maximum_filter1d(d,7,axis=1,mode='wrap'),3.,axis=1,mode='wrap'),1.2,axis=0,mode='nearest');d=np.c_[d,d[:,0]]
    return RC,YD,RD,d
def bil(T,Y,y,th): # tabel [Y crescator, TH] citit biliniar
    i=np.clip(np.interp(y,Y,np.arange(len(Y))),0,len(Y)-1.001);j=np.interp(th,TH,np.arange(len(TH))).clip(0,len(TH)-1.001);a,b=i.astype(int),j.astype(int);u,w=i-a,j-b
    return (T[a,b]*(1-w)+T[a,b+1]*w)*(1-u)+(T[a+1,b]*(1-w)+T[a+1,b+1]*w)*u
_TB=None
def phi(v):
    global _TB
    if _TB is None: _TB=tabel()
    RC,YD,RD,DL=_TB;v=np.asarray(v,float);o=v.copy();m=(v[:,1]>1085)&(v[:,1]<1330)&(np.abs(v[:,0])<16)&(np.abs(v[:,2]-z0(v[:,1]))<16)
    if not m.any(): return o
    y,x,a,q,p,n,t=local(v[m]);r=np.hypot(x,a);th=np.arctan2(a,x);k=K(y);rc=bil(RC[_o],YN[_o],y,th);rd=bil(RD,YD,y,th);d=bil(DL,YD,y,th)*((y>YD[0])&(y<YD[-1]));rd=np.maximum(rd,rc*k+.15-d)
    s=np.where(r<=rc,k*r,np.where(r<rd,k*rc+(r-rc)*(rd+d-k*rc)/np.maximum(rd-rc,1e-6),r+d*np.clip(1-(r-rd)/3,0,1)));f=s/np.maximum(r,1e-9);o[m]=p+q[:,None]*t+(a*f)[:,None]*n;o[m,0]=x*f;return o
def niveluri(): # contururile pentru sectiunea maduvei
    import copy;J=copy.deepcopy(NIV);sc=lambda c,k:[int(round(a*k)) for a in c]
    for r in J:
        k=float(K(np.array([r['y']]))[0])
        if abs(k-1)<.004: continue
        for q in('c','g','i','sp','cc'): r[q]=sc(r[q],k)
        r['gz']=[sc(c,k) for c in r['gz']];r['t']={a:[sc(c,k) for c in b] for a,b in r['t'].items()};r['lin']=[sc(c,k) for c in r['lin']];r['lit']=[[l[0],*sc(l[1:],k)] for l in r['lit']];r['w']=[sc(c,k) for c in r['w'][:-1]]+[r['w'][-1]]
    return J
