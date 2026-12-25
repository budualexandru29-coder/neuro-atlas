# Sistemul ventricular dintr-o bucata, din acelasi creier scanat: segmentarea la 0,4 mm (aseg) spune care ventricul este, imaginea de 0,2 mm da conturul lichidului. Coarnele temporale, gaurile interventriculare si apeductul lipseau sau erau rupte
# ATLAS=/home/user/neuro-atlas/data/ python3 ventri.py -> out/rep_zu_ventri.pkl si out/ventri.npz (mastile, pentru sectiuni)
from neted import *
import neted
from citire import S as SS,ia
from common import ap,T,Ti
import json
def mare(M,k=1): l,_=label(M,np.ones((3,3,3)));c=np.bincount(l.ravel());c[0]=0;t=np.argsort(-c)[:6];say('  bucati mm3',(c[t]*h**3).round(1).tolist());return l==t[0]
if 'plase' in A_: # numai plasele, din mastile deja facute
    _z=np.load('/tmp/au/vent0.npz');o=np.array([-46.,-92.,-62.]);OUT={'s':_z['Ms'],'d':_z['Md']};M3,M4,AQ=_z['M3'],_z['M4'],_z['Ma']
else:
    exec(open(W+'scripts/ventri_masti.py').read())
VO=[('Ventriculus lateralis','l',OUT['s'],.75,2),('Ventriculus lateralis','r',OUT['d'],.75,2),('Ventriculus tertius','m',M3,.5,2),('Ventriculus quartus','m',M4,.45,2),('Aqueductus mesencephali','m',AQ,.25,1)]
LV=np.zeros(M3.shape,np.uint8);R={};Ni=np.linalg.inv(T[:3,:3])
for k,(la,sd,M,sg,pas) in enumerate(VO):
    M=mare(M);w=tuple(slice(max(a.min()-16,0),a.max()+17) for a in np.nonzero(M));phi=net(M[w],sg,2 if sg>.45 else 1);l,_=label(phi>0);c=np.bincount(l.ravel());c[0]=0;phi=np.where((l>0)&(l!=c.argmax()),-.2,phi);LV[w][(phi>0)&(LV[w]==0)]=k+1
    r=intreg(phi,np.array([w[2].start,w[1].start,w[0].start])*h+o,pas);v=ap(T,r['v']);nn=un(r['n']@Ni);f=r['f'];c=np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]);f=f if (c*nn[f[:,0]]).sum()>0 else f[:,::-1];R[la,sd]=dict(v=v,f=f,n=nn,vol=r['vol'],src='E',fid='S');say(la,sd,'mm3',round(r['vol']),'fete',len(f),r['v'].min(0).round(1),r['v'].max(0).round(1))
np.savez_compressed(W+'out/ventri.npz',L=LV,o=o);pickle.dump(R,open(W+'out/rep_zu_ventri.pkl','wb'))
