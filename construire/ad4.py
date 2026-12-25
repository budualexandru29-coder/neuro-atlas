# Coada nucleului caudat: banda cenusie subtire care coboara pe peretele atriului si merge inainte in tavanul cornului temporal, pana la amigdala. Drumul este cel mai luminos traseu din scanarea la 0,2 mm lipit de ventricul, prin repere citite pe felii -> ex/ad4_{s,d}.npz (masca la 0,2 mm, in cadrul lui ad2)
import sys;sd=sys.argv[1];sys.argv=['x','n']
from ad1 import *
from skimage.graph import route_through_array
from scipy.ndimage import gaussian_filter as gf,distance_transform_edt as edt,label,binary_fill_holes
REP=dict(d=[(22.2,-30,16.8),(25.1,-33,13.2),(31.6,-33,3),(33.2,-30,-.4),(34.8,-27,-3.8),(36.2,-24,-9),(33.3,-16,-8.9),(31.9,-12,-10.4)],
         s=[(-20.5,-31,18.5),(-23.5,-34,11.5),(-33,-34,-2),(-35.3,-31,-5.5),(-36.7,-28,-7.6),(-38,-24,-8.7)])[sd]
u,o=scan(sd);z=np.load(X+f'ad2_{sd}.npz');L=z['L'];h=.2;a1=np.load(X+f'ad1_{sd}.npz')['L'].repeat(2,0).repeat(2,1).repeat(2,2)[:L.shape[0],:L.shape[1],:L.shape[2]]
ix=lambda p:np.round((np.array(p)-o)/h).astype(int)
cd=np.argwhere(L==1);cd=cd[np.argsort(cd[:,1])[:400]].mean(0);cap=(o+h*cd[::-1]);T_=[tuple(cap)]+REP
T_=np.array(T_);lo=np.maximum(ix(T_.min(0)-6),0);hi=np.minimum(ix(T_.max(0)+6),np.array(L.shape)[::-1]);q=tuple(slice(lo[k],hi[k]) for k in(2,1,0));oo=o+h*lo
V=gf(u[q].astype(np.float32),.8);A=a1[q];Lq=L[q];alba=np.median(V[A==1]);gri=np.median(V[Lq==1]) if (Lq==1).any() else np.median(V[A==3]);g=(V-alba)/(gri-alba)
csf=V<alba*.75;dv=edt(~csf)*h;rau=np.isin(Lq,(4,5));e=np.clip(g,0,1.2);cost=1/(.06+e**1.5);cost[dv>2.5]*=4;cost[dv>4]*=6;cost[dv<.7]*=2.5;cost[csf]=60;cost[rau]=300
P=[]
fin=lambda p:tuple(np.clip(np.round((np.array(p)-oo)/h).astype(int),1,np.array(V.shape)[::-1]-2)[::-1])
def prinde(p): # reperul se aseaza pe cel mai bun punct din 1,6 mm
    c=np.array(fin(p));s=tuple(slice(max(k-8,0),k+9) for k in c);w=cost[s]+sum((G_-c[k])**2 for k,G_ in enumerate(np.mgrid[s]))*.03;return tuple(np.array(np.unravel_index(w.argmin(),w.shape))+[k.start for k in s])
N=[fin(T_[0])]+[prinde(p) for p in REP]
for a,b in zip(N,N[1:]): r,c=route_through_array(cost,a,b,fully_connected=True,geometric=True);P+=r
P=np.array(P,float);from scipy.ndimage import gaussian_filter1d as g1;P=g1(P,3,axis=0,mode='nearest');s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]*h
M=np.ones(V.shape,bool);I=np.round(P).astype(int);M[tuple(I.T)]=False;d,j=edt(M,return_indices=True);d*=h
S1=np.zeros(V.shape,np.float32);S1[tuple(I.T)]=s;sl=S1[tuple(j)]/s[-1];rmin=.75-.25*sl;rmax=2.1-.7*sl
B=(d<rmin)|((d<rmax)&(g>.38)&~rau&(dv<4));B&=~((Lq>1)|csf&(d>.35));B=gf(B.astype(np.float32),1.2)>.5;B|=d<.55;l,_=label(B);c=np.bincount(l.ravel());c[0]=0;B=l==c.argmax()
F=np.zeros(L.shape,bool);F[q]=B;np.savez_compressed(X+f'ad4_{sd}.npz',m=F,p=oo+h*P[:,::-1]);print('lungime mm',round(s[-1],1),'volum',round(B.sum()*h**3,1),'g pe traseu',np.round(np.percentile(g[tuple(I.T)],[10,50,90]),2),'g mediu',round(float(g[B].mean()),2),'dist ventricul',np.round(np.percentile(dv[tuple(I.T)],[50,90]),1),cap.round(1))
