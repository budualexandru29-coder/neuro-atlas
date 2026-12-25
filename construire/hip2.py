# Hipofiza: forma exterioara vine din modelul BodyParts3D, dar acolo cei doi lobi erau taiati cu un plan oblic. Aici lobul posterior este continuarea infundibulului, iar cel anterior il cuprinde din fata si de jur imprejur (partea tuberala).
# Tija este indreptata spre infundibulul vazut pe scanare. Impartirea dintre lobi este dupa anatomia descriptiva, nu dupa o segmentare -> out/hip_hipofiza.pkl
import sys;sys.argv=['x','n']
from ad3 import *
from ad1 import umple
from scipy.ndimage import gaussian_filter as gf,distance_transform_edt
h=.15;o=np.array([-8.,-9.,-39.]);n=np.array([107,140,170]);zz,yy,xx=[a.astype(np.float32) for a in np.meshgrid(*[o[k]+h*np.arange(n[k]) for k in(2,1,0)],indexing='ij')]
M=np.zeros(n[::-1],bool)
for i in('adenohypophysis','neurohypophysis'): q=ia(next(s for s in S if s['id']==i))[:2];M|=umple(ap(Ti,q[0]),q[1],o,n,h)
M=gf(M.astype(np.float32),2)>.5;m=M&(zz<-28);c=np.array([0,yy[m].mean(),zz[m].mean()]);print('glanda',c.round(1),round(m.sum()*h**3))
sf=lambda d,r:r-d
C=np.array([[0,0.,-17.],[0,1.3,-18.6],[0,2.6,-21],[0,2.8,-23.5],[0,2.1,-26.5],[0,.2,-30]]);t=np.linspace(0,1,60);T5=np.linspace(0,1,len(C));from scipy.interpolate import CubicSpline;Q=CubicSpline(T5,C)(t);rn=np.interp(t,[0,.12,.35,.8,1],[1.5,1.15,.85,.9,1.3]);ra=np.interp(t,[0,.2,.4,.8,1],[-.6,.55,.7,.95,1.4])
fn=np.full(M.shape,-9.,np.float32);fa=fn.copy()
for q,a,b in zip(Q,rn,ra):
    d=np.sqrt((xx-q[0])**2+(yy-q[1])**2+(zz-q[2])**2);fn=np.maximum(fn,a-d);fa=np.maximum(fa,a+b-d)
gl=np.where(M,distance_transform_edt(M),-distance_transform_edt(~M))*h;gl=gf(gl.astype(np.float32),2);gl=np.minimum(gl,-26.6-zz+.6*0);sm=lambda a,b,k:np.log(np.exp(k*a)+np.exp(k*b))/k
e=1-np.sqrt((xx/4.6)**2+((yy+2.6)/3.1)**2+((zz+31.4)/3.4)**2);lp=e*3.2 # lobul posterior
tot=sm(np.clip(gl,-6,6),np.clip(np.maximum(fa,fn),-6,6),3.);ne=np.minimum(sm(np.clip(np.minimum(lp,gl+.0),-6,6),np.clip(fn,-6,6),3.),tot);ad=np.minimum(tot,-ne-.02);ad=np.minimum(ad,-20.6-zz)
from scipy.ndimage import label
l,_=label(ad>0);k=np.bincount(l.ravel());k[0]=0;ad=np.where((l==k.argmax())|(ad<=0),ad,-.1)
R={'neurohypophysis':supraf(gf(ne,1.),o,.12,h,5),'adenohypophysis':supraf(gf(ad,1.),o,.14,h,5)};
for i,r in R.items(): print(i,len(r['f']),round(((ne if i[0]=='n' else ad)>0).sum()*h**3),r['v'].min(0).round(1),r['v'].max(0).round(1))
# Chiasma optica, segmentata din scanare; capatul medial al tractului optic este mutat pe tractul vazut acolo
from ad1 import X
from scipy.ndimage import map_coordinates as mc
OX=np.array([-98.05,-134.05,-72.05]);H=.2;lo=np.array([-12.,-4.,-28.]);nn=np.array([120,66,75]);i0=np.round((lo-OX)/H).astype(int);oc=OX+H*i0;U=np.asarray(np.load(X+'u200.npy',mmap_mode='r')[i0[2]:i0[2]+nn[2],i0[1]:i0[1]+nn[1],i0[0]:i0[0]+nn[0]]).astype(np.float32)
Z,Y,XX=[a.astype(np.float32) for a in np.meshgrid(*[oc[k]+H*np.arange(nn[k]) for k in(2,1,0)],indexing='ij')];V=gf(U,.8);gri=166.;ax=np.abs(XX)
lin=lambda y,P:np.interp(y,[p[0] for p in P],[p[1] for p in P]) # linia mijlocie a benzii: z in functie de y; latimea x
zc=lin(Y,[(-4,-15.7),(-3,-16.),(0,-17.6),(2,-18.4),(4,-20),(6,-21.6),(8.6,-24)]);xi=lin(Y,[(-4,7.4),(-2,7.),(0,6.),(1.6,4.),(2.8,0),(9,0)]);xe=lin(Y,[(-4,12),(0,11),(3,9.2),(6,8.2),(8.6,8.4)]);zona=(np.abs(Z-zc)<2.6)&(ax>xi-.3)&(ax<xe+.6)&(Y<8.4)
m=zona&(V>.45*gri)&(V<.93*gri);m=gf(m.astype(np.float32),1.4)>.5;l,_=label(m);k=np.bincount(l.ravel());k[0]=0;m=l==k.argmax();m=distance_transform_edt(distance_transform_edt(~m)<=4)>4;print('chiasma mm3',round(m.sum()*H**3),'x',XX[m].min(),XX[m].max(),'y',Y[m].min(),Y[m].max(),'z',Z[m].min(),Z[m].max())
r=supraf(gf(np.pad(m,3).astype(np.float32),1.6)-.5,oc-3*H,.16,H,5);R['chiasma-opticum']=r
for sd,sg in(('s',-1),('d',1)):
    P,Fc=ia(next(s for s in S if s['id']=='tractus-opticus-'+sd))[:2];p=ap(Ti,np.asarray(P,float));w=np.clip((p[:,1]+7.5)/4.5,0,1);w=w*w*(3-2*w);p[:,0]+=sg*4.2*w;p[:,2]+=.7*w;R['tractus-opticus-'+sd]=dict(v=p,f=np.asarray(Fc,np.int64),n=None)
pickle.dump(R,open(W+'out/hip_hipofiza.pkl','wb'))
