# Habenula (partea mediala, luminoasa, si cea laterala, mai inchisa), retrasa pe scanarea la 0,2 mm: forma veche, dintr-un atlas de probabilitate, iesea in dreapta in ventriculul III si in stanga ajungea
# in glanda pineala. Stria medulara a talamusului: un manunchi subtire lipit de muchia mediala a talamusului, urmarit pe plane frontale (forma veche iesea in dreapta in ventricul). Contururi pe plane orizontale, unite prin distanta cu semn, taiate la marginea tesutului. -> out/rep_zzzzzz_z_habenula.pkl      python3 habenula.py
import sys,types;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *;from scipy.ndimage import gaussian_filter as gf,distance_transform_edt as edt,map_coordinates as mc,label;from skimage.measure import marching_cubes;from rep_zw_nuclei import rar,corp
from skimage.draw import polygon2mask
exec(re.search(r'def zona\(.*?return gf\(R,m_\)\n',open(W+'scripts/tectum.py').read(),re.S)[0]) if (re:=__import__('re')) else None
H=.2;o=np.array([-8.,-29,-3]);n=np.array([82,52,46])
HB={'l':{.4:[(-.3,-25.5),(-1.2,-24.4),(-2.2,-23.7),(-3.4,-23.7),(-4.2,-24.3),(-4.3,-25.5)],
1.:[(-1.1,-24.9),(-1.6,-23.6),(-2.5,-22.9),(-3.6,-22.9),(-4.6,-23.2),(-4.9,-24),(-4.6,-25.4),(-3.4,-25.4)],
1.6:[(-1.3,-24.6),(-1.5,-23.2),(-2.2,-22.4),(-3.3,-22.8),(-4.2,-23.2),(-4.8,-24),(-4.7,-25.3),(-3.6,-25.5),(-2.4,-25.1)],
2.2:[(-1.3,-24.7),(-1.4,-23.3),(-2.1,-22.2),(-3.2,-22.9),(-4,-23.2),(-4.5,-24),(-4.7,-25.1),(-3.5,-25.4),(-2.4,-25.1)],
3.:[(-1.1,-24.2),(-1.2,-22.8),(-1.8,-21.9),(-2.7,-22.5),(-3.4,-23),(-3.9,-24),(-4.4,-25),(-3.7,-25.5),(-2.4,-24.9)],
4.:[(-.9,-23.3),(-.9,-22),(-1.4,-21.6),(-2.4,-22.5),(-3.1,-23.2),(-3.9,-24.4),(-3.3,-25.1),(-2,-24.2)]},
'r':{.4:[(1.6,-25.5),(2.1,-24.6),(3,-23.7),(3.7,-23.7),(4.5,-24),(5,-24.6),(4.9,-25.6),(3.2,-25.6)],
1.:[(2.2,-24.7),(2.8,-23.6),(3.6,-23),(4.4,-23),(5.1,-23.3),(5.4,-24.2),(5.1,-25.7),(4,-25.6),(3,-25.2)],
1.6:[(2.5,-24.7),(2.8,-23.3),(3.4,-22.5),(4.2,-22.9),(5.1,-23.2),(5.5,-24.2),(5.2,-25.6),(4.2,-25.6),(3.2,-25.1)],
2.2:[(2.5,-24.6),(2.7,-23),(3.3,-22.3),(4.1,-22.9),(4.8,-23.3),(5.4,-24.3),(5.2,-25.6),(4,-25.3),(3.1,-24.9)],
3.:[(2.5,-24.2),(2.5,-22.9),(3,-22),(3.8,-22.7),(4.6,-23),(5.2,-24),(5.3,-25.3),(4.1,-25.1),(3.2,-24.6)],
4.:[(2.4,-23.5),(2.3,-22.2),(2.9,-21.7),(3.7,-22.5),(4.3,-22.9),(4.9,-23.8),(5.1,-24.9),(4.2,-24.6),(3.2,-24)]}}
G=np.meshgrid(*[np.arange(k)*H+c for k,c in zip(n[::-1],o[::-1])],indexing='ij');U=np.load(W+'ex/u200.npy',mmap_mode='r');u=mc(np.asarray(U[330:420,500:620,430:560]).astype(np.float32),[(G[0]+72.05)/.2-330,(G[1]+134.05)/.2-500,(G[2]+98.05)/.2-430],order=1)
tes=gf(u,.6)>112;d=gf((edt(tes)-edt(~tes)).astype(np.float32)*H,.7);R={}
for sd in 'lr':
    phi=gf(np.minimum(zona(HB[sd],.6,.5,1.),d),.6);l,_=label(phi>0);b=np.bincount(l.ravel());b[0]=0;phi=np.where((l==b.argmax())|(phi<=0),phi,-.2)
    v,t,_,_=marching_cubes(np.pad(phi,1,constant_values=-1).astype(np.float32),0.);v=(v[:,::-1]-1)*H+o;v,t=rar(v,t.astype(np.int64),2200);w,f,nn=corp(v,t);vol=float((phi>0).sum()*H**3)
    R['Habenula',sd]=dict(v=w.astype(np.float32),f=f,n=nn.astype(np.float32),vol=vol,src='E',fid='S');print(sd,'mm3',round(vol,1),len(f),v.min(0).round(1),v.max(0).round(1))
ST={'l':[(-2.4,-23.4,4.6),(-2.,-22.5,5.8),(-.95,-21,7.2),(-.75,-19,8.7),(-.65,-17,9.5),(-.75,-15,10.1),(-.9,-12,10.5),(-1.25,-9,10.9),(-1.15,-6,9.7),(-1.35,-4,7.5),(-1.75,-2.2,4.6),(-2.,-1.4,3.3)],
'r':[(3.7,-23.4,4.6),(3.2,-22.5,5.8),(1.75,-21,7.2),(1.1,-19,8.8),(.85,-17,9.5),(.55,-15,10.1),(.45,-12,10.5),(.5,-9,10.9),(.5,-6,9.7),(.75,-4,7.6),(1.7,-2.2,4.4),(2.1,-1.4,3.2)]}
from scipy.interpolate import make_interp_spline;from scipy.spatial import cKDTree
o=np.array([-5.,-28,0]);n=np.array([57,142,72]);G=np.meshgrid(*[np.arange(k)*H+c for k,c in zip(n[::-1],o[::-1])],indexing='ij');u=mc(np.asarray(U[355:440,520:680,455:530]).astype(np.float32),[(G[0]+72.05)/.2-355,(G[1]+134.05)/.2-520,(G[2]+98.05)/.2-455],order=1);tes=gf(u,.5)>108;d=gf((edt(tes)-edt(~tes)).astype(np.float32)*H,.6);P=np.c_[G[2].ravel(),G[1].ravel(),G[0].ravel()]
for sd in 'lr':
    c=np.array(ST[sd]);t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(c,axis=0),axis=1))];c=make_interp_spline(t,c,2)(np.linspace(0,t[-1],600));k=np.array([1/.62,1/.95,1/.95]);r=cKDTree(c*k).query(P*k)[0].reshape(G[0].shape);phi=np.minimum(((1-r)*.75).astype(np.float32),d+.05)
    phi=gf(phi,.7);l,_=label(phi>0);b=np.bincount(l.ravel());b[0]=0;phi=np.where((l==b.argmax())|(phi<=0),phi,-.2)
    v,t,_,_=marching_cubes(np.pad(phi,1,constant_values=-1).astype(np.float32),0.);v=(v[:,::-1]-1)*H+o;v,t=rar(v,t.astype(np.int64),2400);w,f,nn=corp(v,t);vol=float((phi>0).sum()*H**3)
    R['Stria medullaris thalami',sd]=dict(v=w.astype(np.float32),f=f,n=nn.astype(np.float32),vol=vol,src='E',fid='S');print('stria',sd,'mm3',round(vol,1),len(f),v.min(0).round(1),v.max(0).round(1))
pickle.dump(R,open(W+'out/rep_zzzzzz_z_habenula.pkl','wb'))
