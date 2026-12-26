# Coliculii inferiori, substanta cenusie centrala si comisura posterioara, retrase pe scanarea la 0,2 mm. Formele vechi veneau dintr-un atlas de probabilitate: doua bile asezate prea in fata, un elipsoid
# deplasat fata de apeduct si un cerc peste recesul pineal. Contururi pe plane orizontale (coordonate ale scanarii), unite prin distanta cu semn. -> out/rep_zzzzzz_z_tectum.pkl      python3 tectum.py
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *;from scipy.ndimage import gaussian_filter as gf,distance_transform_edt as edt,map_coordinates as mc,label;from skimage.draw import polygon2mask;from skimage.measure import marching_cubes;from rep_zw_nuclei import rar,corp;from rep_n import umple
SF=-9.;H=.2;o=np.array([-12.,-44,-22]);n=np.array([125,125,115])
SCG={-18.:[(0,-32.4),(1.5,-32.9),(2.8,-33.9),(3.7,-35),(3.2,-35.8),(1.8,-35.4),(0,-34.4),(-1.8,-35.5),(-3.1,-35.9),(-3.7,-35),(-2.9,-33.9),(-1.5,-32.9)],
-17.:[(0,-31.7),(1.5,-32.4),(2.9,-33.6),(3.9,-35),(3.4,-36),(2,-35.3),(.1,-34.1),(-2,-35.4),(-3.3,-36.1),(-4,-35.1),(-3,-33.5),(-1.5,-32.4)],
-15.:[(.2,-30.3),(1.3,-31),(2.5,-32.2),(3.4,-33.7),(3.7,-35.2),(3.2,-36.2),(2.2,-35.7),(1.2,-34.3),(.2,-33.1),(-.9,-34.3),(-2.1,-35.7),(-3.2,-36.3),(-3.9,-35.2),(-3.5,-33.7),(-2.4,-32.2),(-1,-31)],
-13.:[(.1,-29.5),(1.7,-30.2),(3,-31.6),(3.7,-33),(3.7,-34.6),(3,-36),(1.9,-36.8),(.2,-37.1),(-1.8,-36.9),(-3.2,-36),(-3.9,-34.6),(-3.9,-33),(-3.2,-31.6),(-1.7,-30.2)],
-11.:[(.2,-28.3),(1.8,-29),(3,-30.5),(3.7,-32.2),(3.7,-34.2),(3,-36),(1.8,-37.1),(.2,-37.6),(-1.4,-37.1),(-2.7,-36),(-3.4,-34.2),(-3.5,-32.2),(-2.8,-30.5),(-1.5,-29)],
-9.:[(.2,-26.7),(1.7,-27.5),(3.2,-29.2),(4.1,-31.2),(4,-33.4),(3.3,-35.2),(2.1,-36.5),(.3,-37),(-1.4,-36.5),(-2.7,-35.2),(-3.5,-33.4),(-3.7,-31.2),(-2.9,-29.2),(-1.4,-27.5)],
-8.:[(.2,-25.6),(1.6,-26.4),(3.2,-28),(4.2,-29.8),(4.4,-31.5),(3.8,-33.3),(2.6,-34.9),(1.2,-35.6),(.3,-35.8),(-.8,-35.5),(-2.2,-34.8),(-3.4,-33.3),(-4,-31.5),(-3.9,-29.8),(-2.9,-28),(-1.3,-26.4)],
-7.:[(.1,-24.4),(1.5,-25),(3.2,-26.4),(4.4,-28.2),(4.7,-29.8),(4.2,-31.8),(3,-33.6),(1.6,-34.6),(.2,-35),(-1.3,-34.5),(-2.8,-33.4),(-4,-31.8),(-4.4,-29.8),(-4.1,-28.2),(-3,-26.4),(-1.3,-25)],
-6.:[(.1,-23.6),(1.3,-24),(3,-24.9),(4.2,-26.5),(4.6,-28.3),(4.1,-30.2),(3,-31.9),(1.5,-33.1),(.2,-33.5),(-1.2,-33),(-2.7,-31.9),(-3.9,-30.2),(-4.3,-28.3),(-3.9,-26.5),(-2.7,-24.9),(-1.1,-24)],
-5.:[(.1,-24.8),(1.8,-24.6),(3,-25.6),(4,-27.3),(4.1,-29),(3.4,-30.8),(2.2,-32),(.2,-32.4),(-1.7,-32),(-2.9,-30.8),(-3.6,-29),(-3.5,-27.3),(-2.6,-25.6),(-1.6,-24.6)],
-4.:[(.1,-25.8),(2,-25.3),(3.2,-26),(3.6,-27.2),(2.8,-28.6),(1.4,-29.6),(.2,-30),(-1,-29.6),(-2.4,-28.6),(-3.2,-27.2),(-2.9,-26),(-1.7,-25.3)]}
CI={'l':{-15.:[(-7.4,-34.6),(-6.8,-33.7),(-5.6,-33.8),(-4.9,-35),(-4.6,-36.6),(-5,-37.8),(-5.9,-38),(-6.8,-37.3),(-7.3,-36)],
-13.:[(-7.9,-34),(-7.2,-32.9),(-5.8,-32.8),(-4.6,-33.8),(-4.1,-35.6),(-3.4,-36.9),(-3.7,-38.1),(-4.8,-39.1),(-5.7,-39.3),(-6.6,-38.3),(-7.2,-36.6)],
-11.:[(-7.2,-34.4),(-6.8,-33.1),(-5.6,-32.7),(-4.4,-33.6),(-3.8,-35.3),(-2.9,-36.9),(-1.9,-38),(-2.3,-39.1),(-4.3,-39.8),(-5.8,-39.2),(-6.6,-37.8),(-6.9,-36)],
-9.:[(-6.8,-35.6),(-6,-34.4),(-4.7,-34.6),(-3.7,-35.8),(-2.6,-37.3),(-1.6,-38.2),(-2.6,-39),(-4.5,-39.4),(-5.8,-38.6),(-6.5,-37.3)]},
'r':{-15.:[(7.5,-34.6),(6.9,-33.7),(5.7,-33.8),(4.9,-35),(4.6,-36.5),(5,-37.8),(5.9,-38),(6.7,-37.4),(7.3,-36)],
-13.:[(7.9,-34),(7.2,-33),(5.8,-32.9),(4.5,-33.9),(4,-35.6),(3.4,-37),(3.9,-38.3),(4.9,-39.2),(5.8,-39.4),(6.7,-38.4),(7.4,-36.5)],
-11.:[(7.7,-34.2),(7.2,-32.9),(5.9,-32.6),(4.6,-33.5),(4.1,-35.3),(3.2,-36.9),(2.1,-38),(2.6,-39.1),(5.2,-40),(6.5,-39.1),(7.1,-37.6),(7.5,-36)],
-9.:[(7.2,-35.4),(6.3,-34.3),(5,-34.5),(4.1,-35.7),(2.9,-37.2),(1.7,-38.2),(2.8,-38.8),(4.9,-39),(6.1,-38.1),(6.9,-36.8)]}}
CP={-3.7:[(-1.6,-24.4),(0,-24.4),(1.8,-24.4),(2,-25.2),(.8,-25.9),(-.6,-25.9),(-1.8,-25.2)],
-3.:[(-3.8,-23.8),(-2,-24.25),(0,-24.3),(1.9,-24.25),(3.9,-23.9),(4,-24.4),(2.5,-25.3),(1.4,-25.8),(-1,-25.8),(-2.3,-25.2),(-4,-24.3)],
-2.:[(-3.5,-23.7),(-2,-23.85),(0,-23.9),(2.2,-23.85),(3.9,-23.9),(3.9,-24.5),(2.2,-24.9),(0,-25),(-2,-24.9),(-3.5,-24.3)],
-1.4:[(-2.5,-23.7),(0,-23.75),(2.6,-23.8),(2.6,-24.6),(0,-24.8),(-2.4,-24.6)],
-1.:[(-2.1,-23.9),(0,-23.95),(2.3,-24),(2.4,-25.3),(0,-25.5),(-2,-25.3)]}
G=np.stack(np.meshgrid(*[np.arange(k)*H+c for k,c in zip(n[::-1],o[::-1])],indexing='ij'))
def zona(p,sus,jos,m_=1.6): # planele se unesc prin distanta cu semn; capetele se inchid rotunjit dincolo de primul si ultimul plan
    zs=sorted(p);D=[]
    for z in zs:
        q=(np.array(p[z])-o[:2])/H;m=polygon2mask((n[1]*4,n[0]*4),(q[:,::-1]+.5)*4-.5);d=(edt(m)-edt(~m))*H/4;D.append(d.reshape(n[1],4,n[0],4).mean((1,3)))
    zz=o[2]+H*np.arange(n[2]);R=np.empty((n[2],n[1],n[0]),np.float32)
    for i,z in enumerate(zz):
        k=np.clip(np.searchsorted(zs,z)-1,0,len(zs)-2);t=(z-zs[k])/(zs[k+1]-zs[k])
        if t<0 or t>1: # capat: conturul se strange ca o calota
            e=(zs[0]-z)/jos if t<0 else (z-zs[-1])/sus;b=D[0] if t<0 else D[-1];R[i]=b-b.max()*(1-np.sqrt(max(0,1-min(e,1)**2)))-max(0,e-1)*2
        else: R[i]=D[k]*(1-t)+D[k+1]*t
    return gf(R,m_)
q=np.load(W+'ex/rel2.npz');DB=mc(q['D'].astype(np.float32),[(G[j]-q['o'][2-j])/H for j in range(3)],order=1,mode='nearest') # distanta de la suprafata trunchiului, inauntru
pag=zona(SCG,.9,.7);cs={sd:umple(ap(Ti,np.asarray(r['v'],float)),r['f'],o,n+n%2,H)[:n[2],:n[1],:n[0]] for (la,sd),r in pickle.load(open(W+'out/rep_zw_nuclei.pkl','rb')).items() if la=='Colliculus superior'}
F={('Substantia grisea centralis','m'):pag,('Commissura posterior','m'):zona(CP,.25,.35,.7)}
for sd in 'lr': c=zona(CI[sd],1.2,1.3);c=np.minimum(c,-pag-.15);c=np.minimum(c,edt(~cs[sd])*H-.25);c=np.minimum(c,DB-SF);F['Colliculus inferior',sd]=gf(c,.7)
vechi={}
import glob
for p in sorted(glob.glob(W+'out/rep_*.pkl')):
    if 'z_tectum' in p: continue
    D_=pickle.load(open(p,'rb'))
    if isinstance(D_,dict): vechi.update({k:r for k,r in D_.items() if k in F})
R={}
for (la,sd),phi in F.items():
    l,_=label(phi>0);b=np.bincount(l.ravel());b[0]=0;phi=np.where((l==b.argmax())|(phi<=0),phi,-.2);v,t,_,_=marching_cubes(np.pad(phi,1,constant_values=-1).astype(np.float32),0.);v=(v[:,::-1]-1)*H+o;v,t=rar(v,t.astype(np.int64),{'Substantia grisea centralis':5000,'Commissura posterior':1600}.get(la,2600));w,f,nn=corp(v,t);r=vechi.get((la,sd),{});R[la,sd]=dict(v=w.astype(np.float32),f=f,n=nn.astype(np.float32),vol=float((phi>0).sum()*H**3),src='E',fid='S');print(la,sd,'mm3',r.get('vol'),'->',round((phi>0).sum()*H**3,1),'fete',len(f),v.min(0).round(1),v.max(0).round(1))
pickle.dump(R,open(W+'out/rep_zzzzzz_z_tectum.pkl','wb'))
