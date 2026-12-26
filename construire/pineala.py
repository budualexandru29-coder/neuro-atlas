# Glanda pineala, retrasata pe scanarea la 0,2 mm: forma veche era cu 0,5-1 mm mai ingusta la baza si acoperea recesul pineal. Tesutul luminos legat al glandei, cu chisturile dinauntru umplute,
# despartit de tect prin lichid. -> out/rep_zzzzzz_z_pineala.pkl      python3 pineala.py VOL (volumul de nume, pentru locul glandei)
import sys;V_=sys.argv[1] if len(sys.argv)>1 else '/tmp/acord_vol.npy';sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *;import json;from scipy.ndimage import gaussian_filter as gf,distance_transform_edt as edt,map_coordinates as mc,label,binary_fill_holes as fill;from skimage.measure import marching_cubes;from rep_zw_nuclei import rar,corp
H=.2;o=np.array([-8.,-37,-4.5]);n=np.array([82,74,52]);G=np.meshgrid(*[np.arange(k)*H+c for k,c in zip(n[::-1],o[::-1])],indexing='ij')
U=np.load(W+'ex/u200.npy',mmap_mode='r');u=mc(np.asarray(U[320:420,460:660,430:560]).astype(np.float32),[(G[0]+72.05)/.2-320,(G[1]+134.05)/.2-460,(G[2]+98.05)/.2-430],order=1)
S=['']+[s['id'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']];A=np.load(V_,mmap_mode='r')[128:145,140:180,125:165];O=np.array([-72+62.5,-107.5+70,-69+64])
def et_(nume): m=np.isin(A,[S.index(x) for x in nume]);d=(edt(m)-edt(~m))*.5;return mc(d.astype(np.float32),[(G[j]-O[2-j])/.5 for j in range(3)],order=1,mode='nearest')
P=et_(['glandula-pinealis']);C=et_([x for x in S if x.startswith(('colliculus','mesenceph','area-pretect','commissura-post','habenula','thalamus','ventriculus-ter','nucleus','lamina','stria','capsula','fascic'))])
m=(u>125)&(P>-.7)&(C<0)&(G[1]<-25.5);l,_=label(m);b=np.bincount(l.ravel());b[0]=0;m=l==b.argmax();d=edt(~m)*H;m=(edt(d<1.)*H>1.05)&(C<.1)&(G[1]<-25.5);m=np.stack([fill(k) for k in m]);m=edt(~(edt(m)*H>.8))*H<.75
phi=gf((edt(m)-edt(~m)).astype(np.float32)*H,1.1)+.15;l,_=label(phi>0);b=np.bincount(l.ravel());b[0]=0;phi=np.where((l==b.argmax())|(phi<=0),phi,-.2)
v,t,_,_=marching_cubes(np.pad(phi,1,constant_values=-1).astype(np.float32),0.);v=(v[:,::-1]-1)*H+o;v,t=rar(v,t.astype(np.int64),3600);w,f,nn=corp(v,t);vol=float((phi>0).sum()*H**3)
pickle.dump({('Glandula pinealis','m'):dict(v=w.astype(np.float32),f=f,n=nn.astype(np.float32),vol=vol,src='E',fid='S')},open(W+'out/rep_zzzzzz_z_pineala.pkl','wb'));print('mm3',round(vol,1),len(f),v.min(0).round(1),v.max(0).round(1))
