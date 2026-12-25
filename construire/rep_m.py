# Maduva: o singura suprafata continua, taiata in segmente cu varfuri si normale comune, lipita de bulb -> out/rep_m.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts')
s_=open('/home/user/w/scripts/b_cord.py').read();exec(s_[:s_.index('for i in range(0,36,2)')])
sys.argv=['x','nimic']
from ex_cx import split
unit=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9)
cd=cd>.5;zq=np.arange(cd.shape[2])[cd.any((0,1))]
# sectiunea fiecarui nivel in coordonate polare, netezita in lungul maduvei
TH=np.linspace(0,2*np.pi,48,endpoint=False);RR=[];ZZ=[]
g=gaussian_filter(cd.astype(np.float32),(1.2,1.2,3))
for k in zq[::3]:
    m=g[:,:,k];c0=np.argwhere(cd[:,:,k]).mean(0) if cd[:,:,k].any() else None
    if c0 is None: continue
    rs=np.arange(0,22,.1);r=[]
    for th in TH: q=map_coordinates(m,[c0[0]+rs*np.cos(th),c0[1]+rs*np.sin(th)],order=1);j=np.argmax(q<.5);r.append(rs[j]*abs(A[0,0]))
    RR.append(r);ZZ.append(ap(A,np.array([[c0[0],c0[1],k]]))[0])
RR=np.array(RR);ZZ=np.array(ZZ);RR=(RR+RR[:,(24-np.arange(48))%48])/2 # simetric stanga-dreapta
RR=gaussian_filter(RR,(3,1),mode=['nearest','wrap']);print('sectiuni',len(RR),RR.mean(1)[[0,len(RR)//2,-1]].round(2))
S,_=L('template/PAM50_spinal_levels.nii.gz');S=np.round(S)
seg=[f'C{i}' for i in range(1,9)]+[f'T{i}' for i in range(1,13)]+[f'L{i}' for i in range(1,6)]+[f'S{i}' for i in range(1,6)]
lim=[]
for i in range(1,31): k=np.where((S==i).any((0,1)))[0];lim.append((ap(A,[[0,0,k.min()]])[0][2],ap(A,[[0,0,k.max()+1]])[0][2]))
lim=np.array(lim);b_=(lim[:-1,0]+lim[1:,1])/2 # hotarele dintre segmente
o=np.argsort(ZZ[:,2]);ZZ,RR=ZZ[o],RR[o];zt=np.concatenate([np.linspace(lim[-1,0],-440,40),np.arange(-438,lim[0,1]+.1,1.6)]);R2=np.stack([np.interp(zt,ZZ[:,2],RR[:,j]) for j in range(48)],1)
con=np.clip((zt-lim[-1,0])/9,0,1)**.6;R2=R2*np.maximum(con,.12)[:,None]
bs_=np.load(W+'out/bs_jos.npz')['v'];q_=bs_[np.abs(bs_[:,1]-1561.5)<.7];cc=(q_.max(0)+q_.min(0))/2;an=np.arctan2(-(q_[:,2]-cc[2])*-1,-(q_[:,0]-cc[0]));ra=np.hypot(q_[:,0]-cc[0],q_[:,2]-cc[2]);RB=np.array([ra[np.abs((an-t+np.pi)%(2*np.pi)-np.pi)<.16].mean() for t in TH]);RB=gaussian_filter(RB,1.2,mode='wrap');print('sectiune bulb',cc.round(1),RB.round(1)[::6])
cb=cc;yb=1561.5;P=[]
for z_,r in zip(zt,R2):
    y=float(z2y(z_));u=np.clip((y-1530)/(yb-1530),0,1);u=u*u*(3-2*u);r=r*(1-u)+(RB+.03)*u;sl=float(cen(y,1));n=np.sqrt(1+sl*sl);d=r*np.sin(TH);zc=float(cen(y))*(1-u)+cb[2]*u;P.append(np.c_[-r*np.cos(TH)+cb[0]*u,y-d*sl/n*(1-u),zc+d/n])
yt=[p[:,1].mean() for p in P];e=P[-1];dy=yb-yt[-1]
if dy>0:
    for q in np.linspace(0,1,max(3,int(dy/1.5)))[1:]: P.append(e+[0,dy*q,0])
    e=P[-1]
P.append(e*[1,1,1]+[0,1.2,0]);zv=np.r_[zt,np.full(len(P)-len(zt),zt[-1])]
P=np.array(P);P=gaussian_filter(P,(1.2,0,0),mode='nearest');P[-1]=P[-1].mean(0)+(P[-1]-P[-1].mean(0))*.9;m,k=P.shape[:2];v=np.r_[P.reshape(-1,3),[P[0].mean(0)-[0,1.2,0],P[-1].mean(0)]]
i=np.arange(m-1)[:,None]*k;j=np.arange(k)[None];j2=(j+1)%k;f=np.r_[np.stack([i+j,i+j2,i+k+j2],-1).reshape(-1,3),np.stack([i+j,i+k+j2,i+k+j],-1).reshape(-1,3),np.c_[np.full(k,m*k),j2[0],j[0]],np.c_[np.full(k,m*k+1),(m-1)*k+j[0],(m-1)*k+j2[0]]];f=orient(v,f);n=vnorm(v,f)
zz_=np.r_[np.repeat(zv,k),zv[0],zv[-1]];Sc=np.full((len(v),30),-1e3,np.float32);hi=np.r_[1e3,b_];lo=np.r_[b_,-1e3]
for i in range(30): Sc[:,i]=np.minimum(zz_-lo[i],hi[i]-zz_)
lab=Sc.argmax(1);V2,F2,L2=split(v,f,n,Sc,lab);F={}
for i,nm_ in enumerate(seg):
    u,ix=np.unique(F2[L2==i],return_inverse=True);l={'C':'cervicale','T':'thoracicum','L':'lumbale','S':'sacrale'}[nm_[0]];F[(f'Segmentum medullae spinalis {l} {nm_}','m')]=dict(v=V2[u,:3],f=ix.reshape(-1,3),n=unit(V2[u,3:6]))
print({k[0][-2:]:(len(x['f']),x['v'][:,1].min().round(),x['v'][:,1].max().round()) for k,x in F.items()});pickle.dump(F,open(W+'out/rep_m.pkl','wb'))
