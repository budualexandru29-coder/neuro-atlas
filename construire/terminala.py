# Stria terminala, urmarita pe scanarea la 0,2 mm prin santul dintre nucleul caudat si talamus (langa vena talamostriata), apoi in tavanul cornului temporal, medial de coada nucleului caudat, pana la amigdala.
# Forma veche mergea pe mijlocul fetei superioare a talamusului si, la capatul de jos, prin corpul geniculat lateral. Nucleul patului striei terminale: forma veche iesea in ventriculul lateral; taiata la marginea tesutului
# si fara comisura anterioara, nucleul caudat si coloana fornixului. -> out/rep_zzzzzz_z_terminala.pkl      python3 terminala.py [volumul de etichete]
import sys,json,re,glob;V_=sys.argv[1] if len(sys.argv)>1 else '/tmp/acord_vol.npy';sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *;from scipy.ndimage import gaussian_filter as gf,distance_transform_edt as edt,map_coordinates as mc,label,binary_opening as bo;from skimage.measure import marching_cubes;from rep_zw_nuclei import rar,corp;from rep_n import umple;from neted_plasa import neted
from scipy.interpolate import make_interp_spline;from scipy.spatial import cKDTree
H=.2;U=np.load(W+'ex/u200.npy',mmap_mode='r');OU=np.array([-98.05,-134.05,-72.05]);AT=json.load(open(W+'site/data/atlas.json'));AT=AT if isinstance(AT,list) else AT.get('str',AT.get('structuri'));NR={a['id']:i+1 for i,a in enumerate(AT)};LV=np.load(V_,mmap_mode='r');OL=np.array([-72,-107.5,-69])
def grila(a,b):
    global o,n;o=np.array(a,float);n=np.ceil((np.array(b)-o)/H).astype(int)+1;G=np.meshgrid(*[np.arange(k)*H+c for k,c in zip(n[::-1],o[::-1])],indexing='ij');s=[slice(int((o[j]-OU[j])/H)-2,int((o[j]-OU[j])/H)+n[j]+3) for j in(2,1,0)]
    u=mc(np.asarray(U[tuple(s)]).astype(np.float32),[(G[k]-OU[2-k])/H-s[k].start for k in range(3)],order=1);return G,u
sd_=lambda m:((edt(m)-edt(~m))*H).astype(np.float32)
def et_(G,rx): # distanta cu semn (mm) fata de etichetele rx
    s=[slice(max(int((o[j]-OL[j])/.5)-4,0),int((o[j]-OL[j])/.5+n[j]*H/.5)+6) for j in(2,1,0)];q=np.isin(np.asarray(LV[tuple(s)]),[v for k,v in NR.items() if re.search(rx,k)]);d=((edt(q)-edt(~q))*.5).astype(np.float32);return mc(gf(d,.7),[(G[k]-OL[2-k])/.5-s[k].start for k in range(3)],order=1,mode='nearest')
def forma(la,sd,phi,nf):
    l,_=label(phi>0);b=np.bincount(l.ravel());b[0]=0;print('  bucati',sorted(b[b>0].tolist())[::-1][:4]);phi=np.where((l==b.argmax())|(phi<=0),phi,-.2);v,t,_,_=marching_cubes(np.pad(phi,1,constant_values=-1).astype(np.float32),0.);v=(v[:,::-1]-1)*H+o;t=t.astype(np.int64);v=neted(v,t,60);v,t=rar(v,t,nf);w,f,nn=corp(v,t);vol=float((phi>0).sum()*H**3)
    R[la,sd]=dict(v=w.astype(np.float32),f=f,n=nn.astype(np.float32),vol=vol,src='E',fid='S');print(la,sd,'mm3',round(vol,1),len(f),v.min(0).round(1),v.max(0).round(1))
import re
ST={'l':[(-6.,3.2,-.3),(-6.3,3.1,2.2),(-7.3,3.,5.2),(-8.4,2.6,8.2),(-9.1,1.5,10.6),(-9.3,0,12.3),(-9.4,-3,14.4),(-10.3,-6,17.2),(-11.7,-10,20.4),(-13.2,-14,21.6),(-14.,-18,21.7),(-15.,-22,20.8),(-16.3,-26,19),(-17.6,-30,16.1),(-20.,-31.9,13),(-22.8,-33.9,9),(-25.7,-35.1,5),(-29,-35.2,1),(-31.7,-33.2,-3),(-34.1,-29.5,-6.9),(-35.6,-27,-8.6),(-36.9,-24,-9.2),(-37.4,-20,-9.7),(-36.5,-16,-11.6),(-35.2,-13,-12.9),(-32.8,-10,-14.4),(-29.5,-7.8,-14.6),(-26.5,-6.3,-14.)],
'r':[(5.2,3.2,-.3),(5.6,3.1,1.6),(7.,3.,4.5),(8.3,2.6,7.4),(8.9,1.5,10.),(9.6,0,12.1),(10.,-3,15.2),(10.7,-6,18.4),(12.2,-10,21.1),(13.1,-14,21.7),(14.,-18,21.5),(16.2,-22,20.2),(18.8,-26,17.2),(20.,-30,13.9),(21.7,-30.8,13),(24.3,-32.8,9),(27.2,-33.2,5),(30.2,-31.6,1),(32.7,-28,-3),(34.,-25,-7.2),(34.3,-22.5,-9.4),(34.2,-20,-10.6),(33.2,-16,-12.1),(32.,-13,-13.7),(30.6,-10,-14.8),(28.8,-7.8,-14.8),(26.8,-6,-14.)]}
Z_=pickle.load(open(W+'out/rep_zw_nuclei.pkl','rb')) if 0 else {}
R={}
for sd in 'lr':
    c=np.array(ST[sd]);x0,x1=(-39.5,-3.5) if sd=='l' else (3.,37.);G,u=grila((x0,-37.5,-17.5),(x1,5.5,24.5));s_=gf(u,.5);tes=sd_(s_>105)
    t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(c,axis=0),axis=1))];c=make_interp_spline(t,c,3)(np.linspace(0,t[-1],1500));c=np.c_[[gf(c[:,k],14,mode='nearest') for k in range(3)]].T
    d=np.full(G[0].shape,9,np.float32);ap_=np.zeros(G[0].shape,bool);i=np.round((c-o)/H).astype(int);ap_[i[:,2],i[:,1],i[:,0]]=1;ap_=edt(~ap_)*H<2;d[ap_]=cKDTree(c).query(np.c_[G[2][ap_],G[1][ap_],G[0][ap_]])[0]
    phi=np.minimum(.95-d,tes-.1);phi=np.minimum(phi,-et_(G,'^nucleus-caudatus.*-'+('s' if sd=='l' else 'd')+'$')+.25);forma('Stria terminalis',sd,gf(phi,.8),4200)
    # cat din fir e in tesut
    q=mc(tes,((c-o)/H)[:,::-1].T,order=1);print('  axul firului: in lichid',int((q<0).sum()),'din',len(q),'puncte; cel mai mic',q.min().round(2))
import glob
def veche(la,sd):
    r=None
    for p in sorted(glob.glob(W+'out/rep_*.pkl')):
        if 'z_terminala' in p: continue
        q=pickle.load(open(p,'rb'));r=q.get((la,sd),r) if isinstance(q,dict) else r
    return r
for sd in 'lr':
    la='Nucleus interstitialis striae terminalis';r=veche(la,sd);v=ap(Ti,np.asarray(r['v'],float));a,b=v.min(0)-1.5,v.max(0)+1.5;b[1]=min(b[1],8);G,u=grila(a,b);M=umple(v,r['f'],o,n,H);tes=sd_(gf(u,.5)>105);k='s' if sd=='l' else 'd'
    phi=np.minimum(sd_(M),tes);print(la,sd,'veche',round(M.sum()*H**3,1),'in tesut',round((phi>0).sum()*H**3,1))
    phi=np.minimum(phi,-et_(G,'^(nucleus-caudatus.*-'+k+'|commissura-anterior.*|columna-fornicis-'+k+')$'));phi=np.minimum(np.minimum(phi,6.4-G[1]),9.7-G[0]-.5*(np.abs(G[2])-9.2)**2*(G[0]>6));q=sd_(edt(edt(~(edt(phi>0)*H>.55))*H<.6)>0);phi=gf(np.minimum(phi,q),.8);forma(la,sd,phi,3000)
pickle.dump(R,open(W+'out/rep_zzzzzz_z_terminala.pkl','wb'))
