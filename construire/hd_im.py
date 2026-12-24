# Sectiuni fine (0,1 mm) din scanarea la 100 um: imaginea normalizata local. Functii folosite de hd_scrie.py
import numpy as np
from scipy.ndimage import map_coordinates,gaussian_filter,distance_transform_edt as edt,zoom
X='/home/user/w/ex/';H='/home/user/w/hd/'
U=np.load(H+'u100.npy',mmap_mode='r');A1=np.load(H+'A100.npy')[:3,3] # z,y,x
C=np.load(X+'crop.npy');O4=np.load(X+'A400.npy')[:3,3]+.4*C[::-1,0]
O5=np.array([-72.,-107.5,-69.])
W4=np.load(X+'W4.npy',mmap_mode='r');G4=np.load(X+'G4.npy',mmap_mode='r');T4=np.load(X+'T.npy',mmap_mode='r')
# cadrul fiecarei axe: (axa orizontala, axa verticala), in x,y,z
AX={'x':(1,2),'y':(0,2),'z':(0,1)};CUT=np.array([[-72.,72.],[-108.,77.],[-70.,83.]])
def cadru(ax,pas=.1):
    a,b=AX[ax];return np.arange(CUT[a,0],CUT[a,1]+1e-6,pas),np.arange(CUT[b,0],CUT[b,1]+1e-6,pas)
def plan(V,O,p,ax,v,ga,gb,order=1): # V[z,y,x] pe grila O+p*i, esantionat pe planul ax=v -> [b,a]
    i='xyz'.index(ax);a,b=AX[ax];t=(v-O[i])/p;k=2-i;n=V.shape[k];lo=int(np.floor(t))-1;lo=min(max(lo,0),n-4);sl=[slice(None)]*3;sl[k]=slice(lo,lo+4);s=np.asarray(V[tuple(sl)]);s=s.astype(np.float32) if order else s
    B,Aa=np.meshgrid((gb-O[b])/p,(ga-O[a])/p,indexing='ij');c=[None]*3;c[k]=np.full(B.shape,t-lo);c[2-a]=Aa;c[2-b]=B;return map_coordinates(s,c,order=order,mode='nearest' if order else 'constant')
def brut(ax,v,ga,gb,gros=1): # medie peste 2*gros+1 straturi de 0,1 mm
    i='xyz'.index(ax);k=2-i;j=int(round((v-A1[i])/.1));sl=[slice(None)]*3;sl[k]=slice(max(j-gros,0),j+gros+1);s=np.asarray(U[tuple(sl)]).astype(np.float32);w=np.array([.5,1.,.5]) if gros==1 else np.ones(s.shape[k]);w=w[:s.shape[k]];s=np.tensordot(w/w.sum(),s,(0,k)).astype(np.float32) # [b,a]
    a,b=AX[ax];ia=np.round((ga-A1[a])/.1).astype(int);ib=np.round((gb-A1[b])/.1).astype(int);o=np.zeros((len(gb),len(ga)),np.float32);oa=(ia>=0)&(ia<s.shape[1]);ob=(ib>=0)&(ib<s.shape[0]);o[np.ix_(ob,oa)]=s[np.ix_(ib[ob],ia[oa])];return o
def norm(M,ax,v,ga,gb):
    q=slice(None,None,4);g=[plan(F,O4,.4,ax,v,ga[q],gb[q]) for F in(W4,G4)];g=[zoom(f,(len(gb)/f.shape[0],len(ga)/f.shape[1]),order=1,grid_mode=False)[:len(gb),:len(ga)] for f in g]
    t4=gaussian_filter((plan(T4,O4,.4,ax,v,ga[q],gb[q],0)==4).astype(np.float32),5);t4=zoom(t4,(len(gb)/t4.shape[0],len(ga)/t4.shape[1]),order=1)[:len(gb),:len(ga)]
    N=(M-g[0])/np.maximum(g[1]-g[0],6);return N*(1-t4)+t4*(M-98)/42
