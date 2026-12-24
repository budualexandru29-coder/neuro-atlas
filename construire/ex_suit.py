# eticheta SUIT pe grila 2009c de 1 mm -> ex/suit.npz
import sys;sys.path.insert(0,'/home/user/w/scripts')
from common import *
import h5py
from scipy.ndimage import map_coordinates
s=open(W+'scripts/vols.py',encoding='utf8').read();a=s.index('# cerebel');b=s.index("cl=[0]")
_,A=vol('tpl-MNI152NLin2009cAsym_res-01_T1w.nii.gz');S,_=vol('tpl-MNI152NLin2009cAsym_seg-aseg_res-1_dseg.nii.gz')
exec(s[a:b]);v=np.asarray(C)[tuple(j.T)].astype(int);L=np.zeros(S.shape,np.uint8);L[tuple(cb.T)]=v
side={'Left':'l','Right':'r','Vermis':'v'};k=[n.split('_',1)[1]+'|'+side[n.split('_',1)[0]] for n in lab];np.savez(W+'ex/suit.npz',L=L,A=A,k=np.array(k));print(k,np.bincount(L.ravel())[:36])
