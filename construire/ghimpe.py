# Fata lobulilor I-IV din stanga trecea dincolo de cerebel, langa punte: o fasie de 3 mm atarna in lichid, cu varful la (-20,-28,-38,5). Pe scanare cortexul se termina la y = -32. Se taie neted.
# -> out/rep_zzzzzz_zka_ghimpe.pkl     python3 ghimpe.py (dupa cusatura.py)
import sys,pickle,numpy as np;sys.path.insert(0,'/home/user/w/scripts')
from cusatura import taie,fata;from common import ap,Ti
from grosimi import ultima,W
REP='rep_zzzzzz_zka_ghimpe';k=('Lobuli I-IV cerebelli','l');r=dict(ultima(*k,REP));M=ap(Ti,np.asarray(r['v'],float));f=np.asarray(r['f'],np.int64)
phi=np.maximum(np.maximum(-(M[:,1]+32.1),M[:,2]+37.3),np.abs(M[:,0]+20)-3.5);r={a:np.asarray(b) for a,b in r.items() if a in('v','f','n','ao','lim') and b is not None}
lim=r.pop('lim',None);q=taie(r,phi);from scipy.spatial import cKDTree as KD
if lim is not None: q['lim']=np.asarray(lim)[KD(np.asarray(r['v'],float)).query(np.asarray(q['v'],float))[1]]
ar=lambda v,f:np.linalg.norm(np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]),axis=1).sum()/2
print('scos',round(ar(np.asarray(r['v'],float),f)-ar(np.asarray(q['v'],float),q['f']),1),'mm2');q['f']=q['f'].astype(np.int32);pickle.dump({k:q},open(W+'out/'+REP+'.pkl','wb'))
