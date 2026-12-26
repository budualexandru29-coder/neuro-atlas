# Fimbria hipocampului dupa contururile din contururi.py (cele din dreapta, intre y = -20 si -28, fusesera trase pe substanta alba de deasupra cornului temporal) -> out/rep_zzzzzz_z_fimbria.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *;from contururi import B;from tras import banda,plus,nr;from rep_zw_nuclei import rar,corp;from neted_plasa import neted;from scipy.interpolate import PchipInterpolator;from scipy.spatial import cKDTree
R={}
for s_,sd,sg in(('s','l',-1),('d','r',1)):
    cs={float(y):np.array([[a*sg,b] for t in p.split('|') for a,b in nr(t)]) for y,p in B['fimbria-hippocampi'][s_].items()}
    ys=sorted(cs);I_=PchipInterpolator(ys,np.stack([cs[y] for y in ys]),axis=0);ye=ys[-1];del cs[ye] # capatul din fata se ingusteaza rotund, nu se termina drept
    for d_,k_ in((2.6,1.),(1.7,.93),(.9,.77),(.35,.55),(0,.3)): q_=I_(ye-d_);c_=q_.mean(0);cs[ye-d_]=c_+(q_-c_)*k_
    v,f,vol=banda(cs,cap=.5);f=plus(v,f);v=neted(v,f,30,rampa=(-32.-np.asarray(v)[:,1]<4.)*1.);P=np.asarray(v)[f];a=np.linalg.norm(np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]),axis=1).sum()/2;v,f=rar(v,f,max(1500,min(a*7,42000)));w,f,n=corp(v,f)
    R[('Fimbria hippocampi',sd)]=dict(v=w.astype(np.float32),f=f,n=n.astype(np.float32),vol=vol,src='E',fid='S');print(s_,'mm3',round(vol),'fete',len(f),v.min(0).round(1),v.max(0).round(1))
pickle.dump(R,open(W+'out/rep_zzzzzz_z_fimbria.pkl','wb'))
