import sys;sys.argv=['x','proba'];sys.path.insert(0,'/home/user/w/scripts')
from common import *
from hd_scrie import taietura
from scipy.ndimage import gaussian_filter as gf,map_coordinates as mc
X=W+'ex/';H=.3;o=np.array([-13.,-59.,-14.]);N=np.round((np.array([13.,56.,50.])-o)/H).astype(int)+1
def umple(P,F,o,n,H):
    V=np.zeros(n[::-1],bool)
    for k in range(n[2]):
        z=o[2]+k*H+1e-5;m=taietura(P,F,2,0,1,z,n[0],n[1],o[0],o[1],H)
        if m is not None: V[k]=m
    return V
R={}
for h in 'LR': P=np.load(X+f'fm/bk/pial_{h}.npz');R[h]=umple(P['v'].astype(float),P['f'].astype(np.int64),o,N,H);print(h,R[h].shape,R[h].sum()*H**3)
np.savez_compressed('/home/user/w/ex/fm/cg_old.npz',**R,o=o,H=H)
