# Santul dintre pedunculul cerebelos superior si foliile mediale ale lobulilor I-IV, pe scanarea la 0,2 mm: linia intunecata este hotarul dintre punte si cerebel.
# Se porneste de la doua randuri de semne citite pe planurile coronale (de o parte si de alta a santului) si se inunda pana la linia cea mai intunecata -> ex/sant_ponto.npz (B = partea puntii, C = partea cerebelului)
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *;from scipy.ndimage import gaussian_filter as gf,distance_transform_edt as edt,label
from scipy.interpolate import griddata
from skimage.segmentation import watershed
H=.2;OU=np.array([-98.05,-134.05,-72.05]);i0=np.round((np.array([-17.,-50,-40])-OU)/H).astype(int);n=np.array([170,115,140]);o=OU+i0*H
U=np.asarray(np.load(W+'ex/u200.npy',mmap_mode='r')[tuple(slice(a,a+b) for a,b in zip(i0[::-1],n[::-1]))]).astype(np.float32);J=gf(U,.6)
# (y, z, x stanga, x dreapta): fundul santului, citit pe planuri
P=np.array([(-32,-16,-10.6,9.6),(-32,-24,-10.8,10),(-32,-28,-13.5,12.5),(-34,-16,-9.4,9),(-34,-20,-9.3,9.1),(-34,-26,-10.2,10.2),(-34,-29,-12,11.5),(-36,-16,-8.8,8.6),(-36,-22,-8.6,8.8),(-36,-26,-8.8,9),(-36,-30,-9.4,9.8),(-38,-16,-7,7.2),(-38,-18,-6.8,7.2),(-38,-22,-6.7,7.4),(-38,-26,-7.2,8),(-38,-30,-8.2,8.7),(-38,-32,-8.8,9.2),
 (-40,-19,-4.7,5.3),(-40,-23,-5.6,6.3),(-40,-27,-7,7.7),(-40,-31,-8.2,8.6),(-40,-16,-4.7,5.),(-42,-22,-3.6,5.1),(-42,-24.3,-5.4,6.6),(-42,-26.5,-7.1,7.9),(-42,-31,-8.5,9.2),(-42,-18,-3.4,4.9),(-44,-23.6,-3.4,4.75),(-44,-26.6,-6,7),(-44,-29.9,-8.2,9),(-44,-18,-3,4.6),(-46,-24.6,-3.8,5.3),(-46,-27.9,-6.6,8.3),(-46,-31,-8.6,9.4),(-46,-18,-3,5)],float)
z,y,x=np.meshgrid(*[np.arange(k)*H+a for k,a in zip(n[::-1],o[::-1])],indexing='ij');yy,zz=y[:,:,0],z[:,:,0]
def foaie(c): # abscisa santului in fiecare punct (y,z)
    a=griddata(P[:,:2],P[:,c],(yy,zz),method='linear');b=griddata(P[:,:2],P[:,c],(yy,zz),method='nearest');return gf(np.where(np.isfinite(a),a,b),4)
sl,sr=foaie(2),foaie(3);TJ=J>70
dist=np.where(x<0,sl[:,:,None]-x,x-sr[:,:,None]) # >0 spre cerebel
M=np.zeros(J.shape,np.int32);M[(dist<-1.)&TJ]=1;M[(dist>1.)&TJ]=2
W_=watershed(-np.minimum(J,130.)*0+np.maximum(120-J,0),M,mask=(J>40)|(M>0))
if __name__=='__main__':
    np.savez_compressed(W+'ex/sant_ponto.npz',B=W_==1,C=W_==2,o=o,H=H,sl=sl,sr=sr)
    from PIL import Image
    im=[]
    for v in(-34,-36,-38,-40,-41,-42,-43,-44,-46):
        k=int(round((v-o[1])/H));a=np.repeat(U[::-1,k,:,None],3,2);w=W_[::-1,k];q=a.copy();q[...,0]=np.where(w==1,q[...,0]*.6+90,q[...,0]);q[...,1]=np.where(w==2,q[...,1]*.6+90,q[...,1]);im.append(np.concatenate([a,q],1).repeat(3,0).repeat(3,1))
    r=[np.concatenate(im[i:i+2],1) for i in(0,2,4,6)];Image.fromarray(np.concatenate(r,0).clip(0,255).astype(np.uint8)).save('/tmp/f/s3.png')
