# Substanta alba ramane la cel putin 1,3 mm sub suprafata scoartei (masca o atingea in cateva locuri). Se ruleaza dupa ex_bs si ex_cx.
import sys;sys.path.insert(0,'/home/user/w/scripts')
from common import *
from ex_cx import adj
import scipy.sparse as sp
from scipy.spatial import cKDTree
B=pickle.load(open(W+'out/b_bs.pkl','rb'));cx=pickle.load(open(W+'out/b_cortex.pkl','rb'))
for r in B:
    if r['key']!='wm': continue
    q=[c for c in cx if c['side']==r['side']];v=np.concatenate([c['v'] for c in q]);n=np.concatenate([c['n'] for c in q]);K=cKDTree(v);a=adj(len(r['v']),r['f'].astype(np.int64));A=sp.diags(1/np.maximum(np.asarray(a.sum(1)).ravel(),1))@a
    for it in range(4):
        d,j=K.query(r['v']);s=((r['v']-v[j])*n[j]).sum(1);u=np.where((d<3)&(s>-1.3)&(s<.8)&((r['n']*n[j]).sum(1)>.2),s+1.3,0);D=-n[j]*u[:,None]
        for k in range(3): D=np.where(u[:,None]>0,.5*D+.5*(A@D),A@D)
        r['v']=r['v']+D;print(r['side'],it,int((u>0).sum()),round(float(u.max()),2))
    x=r['v'];f=r['f'];m=np.zeros_like(x);fn=np.cross(x[f[:,1]]-x[f[:,0]],x[f[:,2]]-x[f[:,0]])
    for k in range(3): np.add.at(m,f[:,k],fn)
    m/=np.maximum(np.linalg.norm(m,axis=1,keepdims=True),1e-9);r['n']=m if (m*r['n']).sum()>0 else -m
pickle.dump(B,open(W+'out/b_bs.pkl','wb'))
