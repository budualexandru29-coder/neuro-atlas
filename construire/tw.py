import sys;sys.path.insert(0,'/home/user/w/scripts')
from common import *
s,d,f=landmarks();print(len(s),len(f));dd=d-s;print(dd.round(1)[:32:2]);print(dd[32:].round(1))
N=Z('N');K=Z('K')
r=warp(s)-d;print('landmark resid mm',np.linalg.norm(r,axis=1).round(1))
for n in('Occipital bone','Sphenoid bone','Temporal bone.l'):
    v=K[n][0];print(n,np.quantile(np.linalg.norm(warp(v)-v,axis=1),[.5,.9,1]).round(1))
v=np.concatenate([K['Occipital bone'][0],K['Sphenoid bone'][0]]);v=v[abs(v[:,0])<4]
for y in range(1560,1612,8):
    q=v[(abs(v[:,1]-y)<4)&(v[:,2]>-20)];print('clivus z la y',y,q[:,2].min().round(1) if len(q) else None)
# jacobian fold test
g=np.stack(np.meshgrid(np.arange(-40,41,4),np.arange(1545,1650,4),np.arange(-60,30,4),indexing='ij'),-1).reshape(-1,3).astype(float)
e=.5;J=np.stack([(warp(g+e*np.eye(3)[i])-warp(g-e*np.eye(3)[i])) for i in range(3)],-1);det=np.linalg.det(J);print('jac',np.quantile(det,[0,.01,.05,.5,.99]).round(2),(det<=0).sum(),len(det))
