# Stratul sagital extern, citit pe scanarea de 0,2 mm (linia intunecata din afara ventriculului lateral, de la cornul temporal la cel occipital), ca linii (x, y) pe planuri z, in MNI.
# Intre planuri liniile se interpoleaza, apoi se asaza pe minimul de semnal din vecinatate. foaie(sd) -> puncte, normale spre in afara, puncte de margine
import numpy as np
from scipy.ndimage import gaussian_filter as gf,map_coordinates as mc
W='/home/user/w/'
LIN={'s':{-16:[(-42,-11.5),(-45,-13.5),(-47,-16.5),(-48,-21),(-48.5,-26),(-48,-30),(-46.5,-31.5)],-12:[(-41.5,-13),(-44,-16),(-44,-21),(-43.7,-26),(-44,-31),(-45,-36),(-44,-38.2),(-41,-37.5)],-8:[(-40.6,-18),(-40.9,-20.5),(-41.3,-26.1),(-41.7,-33.4),(-42.9,-39),(-41.7,-43.5),(-38.9,-43.1)],-6:[(-39.6,-21),(-40.3,-27),(-41.4,-35),(-42.2,-42),(-42,-46),(-38.5,-48.6)],
 -4:[(-39,-25),(-39.3,-29.8),(-39.7,-37.1),(-40.9,-44.4),(-41.5,-48.8),(-37.7,-52.4),(-34.2,-55.5),(-33.9,-63.7),(-34.2,-73.4),(-31.6,-80.6),(-27.6,-86.3)],0:[(-38.7,-27),(-39.1,-35),(-39.4,-41.1),(-40,-50.4),(-36.9,-54.4),(-34.8,-57.8),(-34.4,-65.3),(-34.8,-73.4),(-32.4,-80.6),(-27.6,-86.3)],4:[(-38.4,-31),(-38.7,-39.5),(-38.6,-51.6),(-36,-59.7),(-35.2,-66.9),(-34.7,-75),(-31.6,-81.5),(-25.2,-87.9)],
 8:[(-37.7,-34),(-37.9,-41.1),(-36.9,-49.2),(-35.2,-58.9),(-35.2,-70.2),(-33.6,-77.4),(-30,-81.5),(-25.2,-84.7)],12:[(-37.5,-36),(-37.7,-41),(-36.5,-49.8),(-35.5,-58.7),(-34.4,-66.8),(-33.2,-74),(-30,-78.1),(-25.2,-79.7)],16:[(-37,-37),(-37.3,-41),(-35.6,-49.8),(-35.2,-58.7),(-34,-65.2),(-31.6,-73.2),(-29.2,-75.6)],20:[(-35.2,-39),(-35.2,-44.2),(-34.8,-54.7),(-33.6,-61.9),(-31.6,-66.8),(-29.2,-69.2)]},
 'd':{-16:[(39.6,-9),(41.6,-13.9),(43.2,-20.3),(46.5,-27.6),(47.3,-32.4),(44.8,-33.2)],-12:[(37.6,-12.5),(40.8,-20.3),(43.2,-26),(46.5,-31.6),(47.7,-36),(45.6,-37.3),(41.6,-35.2)],-8:[(36.3,-20.2),(39.2,-23.5),(42.8,-29.2),(46,-35.6),(46.5,-38.9),(43.2,-40.9),(38.4,-42.1)],-6:[(38,-22.5),(41,-27),(44,-33),(45.6,-38.5),(44,-43),(40,-47.5),(36,-53)],-4:[(40,-25.5),(41.6,-29.8),(44,-36.3),(44.8,-40.3),(42.4,-45.2),(38.4,-50),(35.2,-54),(34,-60),(33,-67)],
 0:[(39,-29),(40.6,-34),(42.8,-42.3),(40,-49.5),(37.2,-55.8),(36.1,-59.5),(34.9,-65),(32.5,-72),(30,-78),(27,-83)],4:[(38.3,-31.5),(38.8,-34.5),(41.4,-43.4),(38.4,-52.3),(36.8,-60.3),(35.6,-66.8),(34,-74),(31,-80.5),(28,-85)],8:[(38.8,-34),(39.2,-39.5),(39.2,-46),(37.2,-52.4),(36,-58.9),(34.8,-66.9),(32.7,-74.2),(30.5,-80),(28,-85)],
 12:[(36.4,-36.5),(37.4,-44.2),(36.1,-53.1),(34.8,-59.5),(33.5,-66.8),(31.9,-74),(29.5,-80)],16:[(35.6,-38),(36.4,-45),(34.8,-54.7),(34,-61.1),(31.9,-68.4),(29.5,-74.8)],20:[(35.6,-41),(36.6,-48),(36.2,-55.5),(34.4,-60.3),(31.1,-67.6),(29.5,-72.4)]}}
def _r(l,n): l=np.array(l,float);s=np.r_[0,np.cumsum(np.hypot(*np.diff(l,axis=0).T))];t=np.linspace(0,s[-1],n);return np.c_[np.interp(t,s,l[:,0]),np.interp(t,s,l[:,1])]
def foaie(sd,**k): # doua foi: sub z = -5 linia se incheie in lobul temporal, deasupra continua spre polul occipital
    A=[_foaie(sd,[q for q in sorted(LIN[sd]) if q<=-6],**k),_foaie(sd,[q for q in sorted(LIN[sd]) if q>=-4],-5.5,**k)];return np.concatenate([a[0] for a in A]),np.concatenate([a[1] for a in A]),np.concatenate([a[2] for a in A]),np.concatenate([a[3] for a in A]),np.concatenate([a[4] for a in A])
def _foaie(sd,K,jos=None,n=130,h=.5,cauta=1.5):
    Q=np.stack([_r(LIN[sd][k],n) for k in K]);Z=np.arange(K[0] if jos is None else jos,K[-1]+.01,h);P=np.stack([np.stack([np.interp(Z,K,Q[:,i,c]) for c in(0,1)],1) for i in range(n)],1);P=np.stack([gf(P[...,c],(1.5,2.5),mode='nearest') for c in(0,1)],-1) # [z,i,2]
    U=np.load(W+'ex/u200.npy',mmap_mode='r');O=np.array([-98.05,-134.05,-72.05]);k0=int((K[0]-4-O[2])/.2);k1=int((K[-1]+2-O[2])/.2);V=gf(np.asarray(U[k0:k1]).astype(np.float32),(1.5,.8,.8)) if False else np.asarray(U[k0:k1]).astype(np.float32)
    def nr(P): t=np.gradient(P,axis=1);t/=np.maximum(np.linalg.norm(t,axis=2,keepdims=True),1e-6);m=np.stack([t[...,1],-t[...,0]],-1);sx=-1 if sd=='s' else 1;return m*np.sign((m[...,0]*sx).mean())
    for it in range(2):
        N=nr(P);o=np.arange(-cauta,cauta+.01,.15);X=P[:,:,None]+N[:,:,None]*o[None,None,:,None];z=np.broadcast_to(Z[:,None,None],X.shape[:3]);I=mc(V,[(z-O[2])/.2-k0,(X[...,1]-O[1])/.2,(X[...,0]-O[0])/.2],order=1,mode='nearest');I=gf(I,(1.2,2.5,1.2));I=I-gf(I,(0,0,6));c=I/np.maximum(I.std(2,keepdims=True),1e-3)+(o[None,None]/cauta)**2*.9;w=np.exp(-c*3);d=(w*o).sum(2)/w.sum(2);d=gf(d,(2.5,5),mode='nearest');P=P+N*d[...,None]
    N=nr(P);N=np.stack([gf(N[...,c],(2,3),mode='nearest') for c in(0,1)],-1);N/=np.linalg.norm(N,axis=2,keepdims=True);mg=np.zeros(P.shape[:2],bool);mg[-1 if jos is not None else 0]=True;mg[:,0]=mg[:,-1]=True
    return np.c_[P.reshape(-1,2),np.repeat(Z,n)],np.c_[N.reshape(-1,2),np.zeros(P.shape[0]*n)],mg.ravel(),P,Z
if __name__=='__main__':
    import sys
    from PIL import Image,ImageDraw
    U=np.load(W+'ex/u200.npy',mmap_mode='r');OU=np.array([-98.05,-134.05,-72.05]);R=[]
    for sd,(k0,k1) in(('s',(55,125)),('d',(70,175))):
        _,_,_,P,Z=foaie(sd)
        for z in(-14,-6,2,10,16):
            x0=-55 if sd=='s' else 15;h=.1;A=x0+h*np.arange(400);B=-5-h*np.arange(840);g=np.asarray(U[int(round((z-OU[2])/.2))]).astype(np.float32)[np.ix_(np.round((B-OU[1])/.2).astype(int),np.round((A-OU[0])/.2).astype(int))];im=Image.fromarray((np.clip((g-k0)/(k1-k0),0,1)*255).astype(np.uint8)).convert('RGB');d=ImageDraw.Draw(im);p=P[np.argmin(abs(Z-z))];d.line([((a-x0)/h,(-5-b)/h) for a,b in p],fill=(255,60,60),width=1);d.text((3,3),f'{sd} z={z}',fill=(255,255,0));R.append(np.asarray(im))
    Image.fromarray(np.concatenate([np.concatenate(R[:5],1),np.concatenate(R[5:],1)])).save('/tmp/f/st.png')
