# previzualizare rapida: proiectie ortografica dintr-un camp de volum
import numpy as np
from scipy.ndimage import gaussian_filter,distance_transform_edt as edt
from PIL import Image
def view(f,ax,sign,L=(.35,.55,.75)):
    """f: camp (z,y,x) in 0..1, prag .5; ax axa privirii; sign +1 = priveste de la capatul mare"""
    a=np.moveaxis(f,ax,0);a=a[::-1] if sign>0 else a
    i=(a>.5).argmax(0);hit=(a>.5).any(0);J,K=np.meshgrid(*[np.arange(n) for n in i.shape],indexing='ij');i0=np.maximum(i-1,0);v1=a[i,J,K];v0=a[i0,J,K];d=i-np.where(v1>v0,(v1-.5)/np.maximum(v1-v0,1e-3),0)
    g=np.gradient(gaussian_filter(np.where(hit,d,np.nan_to_num(d[hit].max() if hit.any() else 0)),.6));n=np.stack([g[1],g[0],np.ones_like(d)],-1);n/=np.linalg.norm(n,axis=-1,keepdims=True)
    amb=gaussian_filter(d,6);occ=np.clip(1-(d-amb)*.09,.25,1.15);occ2=np.clip(1-(d-gaussian_filter(d,2))*.18,.3,1.1)
    l=np.array([-L[0],L[1],L[2]]);l=l/np.linalg.norm(l);s=(.35+.75*np.clip(n@l,0,1))*occ*occ2;s[~hit]=0
    return np.clip(s*200,0,255).astype(np.uint8)[::-1]
if __name__=='__main__':
    X='/home/user/w/ex/';o=np.load(X+'br.npy');fl=gaussian_filter((o==1).astype(np.float32),.8);fr=gaussian_filter((o==2).astype(np.float32),.8)
    # x mic = stanga
    P=[view(fl,2,-1)[:,::-1],view(fr,2,1),view(fl,2,1),view(fr,2,-1)[:,::-1],view(np.maximum(fl,fr),0,1),view(np.maximum(fl,fr),0,-1)[:, ::-1]]
    W=np.zeros((425*2+535,1070),np.uint8);
    for k,a in enumerate(P[:4]): W[(k//2)*425:(k//2)*425+a.shape[0],(k%2)*535:(k%2)*535+a.shape[1]]=a
    for k,a in enumerate(P[4:]): W[850:850+a.shape[0],k*535:k*535+a.shape[1]]=a
    Image.fromarray(W).save(X+'v.png')
