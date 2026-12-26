# Fata din fata a amigdalei: linia alba intunecata care o desparte de scoarta polului temporal si de limenul insulei, cautata pe scanare ca o suprafata neteda y = f(x, z), cu programare dinamica.
# Deasupra ultimei sectiuni in care linia se vede, suprafata continua drept in sus lateral; medial urca pana la pie, fiindca acolo amigdala ajunge la suprafata (girul semilunar). Scrie out/amigdala_fata.npz (x, z, y pentru fiecare parte, mm MNI).      python3 amigdala_fata.py
import sys,pickle,numpy as np;sys.path.insert(0,'/home/user/w/scripts')
from scipy.interpolate import RBFInterpolator as RBF
from scipy.ndimage import gaussian_filter as gf,grey_closing as gcl,grey_dilation
W='/home/user/w/';G=np.load(W+'ex/g5.npy',mmap_mode='r');O=(-72,-107.5,-69);i=lambda v,k:int(round((v-O[k])*2));OUT={}
Y0,Y1,Z0,Z1=-8.,5.,-30.,-9.
def fata(x0,x1,ancore,lam=3.,mu=.8,niu=1.5):
    s=np.s_[i(Z0,2)-6:i(Z1,2)+7,i(Y0,1)-6:i(Y1,1)+7,i(x0,0)-6:i(x1,0)+7];g=gf(np.asarray(G[s],np.float32),(.8,.5,.8));bh=np.clip(gcl(g,(1,7,1))-g,0,45)[6:-6,6:-6,6:-6];g=g[6:-6,6:-6,6:-6]
    bh=gf(bh,(1.2,.3,1.2));C=-bh.transpose(0,2,1);nz,nx,ny=C.shape;yy=Y0+.5*np.arange(ny);zz=Z0+.5*np.arange(nz);xs=x0+.5*np.arange(nx)
    # de pornire: suprafata neteda prin punctele citite pe sectiunile axiale (x, y, z)
    a=np.array(ancore);X,Z=np.meshgrid(xs,zz);P=RBF(a[:,[0,2]]*[1,1.3],a[:,1],smoothing=1.,kernel='thin_plate_spline',degree=1)(np.c_[X.ravel(),1.3*Z.ravel()]).reshape(X.shape).clip(Y0,Y1);S=P.copy()
    d2=(yy[:,None]-yy[None])**2
    for it in range(12):
        N=S.copy()
        for k in range(nz):
            v=S[max(0,k-1)]*.5+S[min(nz-1,k+1)]*.5;E=C[k]+mu*4*(yy[None]-v[:,None])**2+niu*np.minimum((yy[None]-P[k][:,None])**2,9);D=E[0].copy();B=np.zeros((nx,ny),int)
            for j in range(1,nx): T=D[None]+lam*4*d2;B[j]=T.argmin(1);D=T.min(1)+E[j]
            q=D.argmin()
            for j in range(nx-1,-1,-1): N[k,j]=yy[q];q=B[j,q]
        S=.5*S+.5*N
    r=gf(S,(1.5,1.5));print(x0,x1,'abaterea de la ancore',[(round(float(r[int((b[2]-Z0)*2),int((b[0]-x0)*2)]),1),b[1]) for b in a]);return xs,zz,r
ST={-27:[(-36.5,-2),(-34.6,-.9),(-32.4,-.3),(-29.2,.4),(-26.5,.3),(-23.8,0),(-21.3,-.9),(-20,-2.2)],-25:[(-36,-2),(-34,-1.2),(-31.3,-.4),(-28.1,.2),(-24.9,.2),(-21,-.6),(-18.6,-2.4)],-23:[(-36,-3),(-34,-2),(-31.4,-1.1),(-28.4,-.3),(-26.5,.1),(-22,0)],
 -21:[(-35.4,-4),(-33.5,-2.8),(-30.8,-2.1),(-28.4,-1.2),(-26,-.5),(-23.8,-.9)],-19:[(-34,-4.7),(-30.8,-3.1),(-28.4,-2.4),(-26,-1.8),(-22.7,-2.3)],-17:[(-33,-5.5),(-29.2,-4.3),(-26.8,-3.4)]}
DR={-27:[(20.8,-4.7),(22.4,-2.2),(24.5,0),(27.8,.05),(31,-.1),(32.4,-.5)],-25:[(20.2,-4.7),(21.6,-2),(23.5,.1),(25.6,.75),(28.3,.6),(31,.4),(33.7,0)],-23:[(18.6,-3),(20.8,-1.1),(23.5,.3),(25.6,.7),(28.9,.5),(32.6,0)],
 -21:[(17.2,-2.5),(19.7,-.9),(21.8,-.1),(25.1,0),(27.8,-.5),(31,-.6),(33.2,-.9)],-19:[(17,-3.4),(21.3,-1),(23.5,-.8),(26.7,-1.1),(29.4,-1.2),(31.6,-2)],-17:[(22.4,-2.5),(25.6,-2.6),(28.9,-3)]}
for s_,x0,x1,A in(('s',-38.,-19.,ST),('d',18.,35.,DR)): X,Z_,r=fata(x0,x1,[(x,y,z) for z,l in A.items() for x,y in l]);k=int(((-17.5 if s_=='s' else -17.)-Z_[0])*2);r[k:]=r[k];r=gf(r+1.1*np.maximum(Z_+19.8,0)[:,None]*np.clip((27.5-np.abs(X))/4,0,1)[None],(1.5,1));OUT.update({'x'+s_:X,'z'+s_:Z_,'y'+s_:r.astype(np.float32)})
# cat trece in fata acestei linii forma 3D a amigdalei (f): cu ea se strang spre linie, pe 4 mm, toti nucleii deodata, ca peretii comuni sa ramana comuni
sys.argv=['x','proba'];from common import ap,Ti
M=pickle.load(open(W+'out/rep_zw_nuclei.pkl','rb'))
for s_,sd in(('s','l'),('d','r')):
    m=M[('Corpus amygdaloideum',sd)];v=ap(Ti,np.asarray(m['v'],float));t=v[np.asarray(m['f'])];p=np.concatenate([v,*[t@np.array(w) for w in((1/3,1/3,1/3),(.6,.2,.2),(.2,.6,.2),(.2,.2,.6))]]);X,Z_,y=OUT['x'+s_],OUT['z'+s_],OUT['y'+s_]
    a=np.round((p[:,0]-X[0])*2).astype(int);b=np.round((p[:,2]-Z_[0])*2).astype(int);k=(a>=0)&(a<len(X))&(b>=0)&(b<len(Z_));e=np.full(y.shape,-99.);np.maximum.at(e,(b[k],a[k]),p[k,1]);e=grey_dilation(e,(3,3));ok=e>-50;d=np.where(ok,e-y,0);w=gf(ok.astype(float),1.5);d=np.where(w>.02,gf(d,1.5)/np.maximum(w,.02),0);OUT['f'+s_]=np.maximum(d,0).astype(np.float32);print(s_,'trece peste linie: mediana',np.median(d[ok]).round(1),'cel mult',d[ok].max().round(1))
np.savez(W+'out/amigdala_fata.npz',**OUT)
