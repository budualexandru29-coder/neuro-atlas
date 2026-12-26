import sys;sys.path.insert(0,'/home/user/w/scripts/fata_mediala')
from cg4 import *
from skimage.segmentation import watershed
lat=np.broadcast_to(np.abs(xx)>=5.5,S);g=np.where(dil(WM|CA,iterations=2)&~(G<45),np.maximum(G,175),G);g=np.where(lat,175,g)
w=watershed(-g,np.where(lat&(xx<0),1,np.where(lat&(xx>0),2,0)))
# planul: netezit pe (y,z): x-ul de trecere, mediana
cr=(w==1);xb=X[0]+H*cr.sum(2)-H/2;hol=(np.diff(w.astype(int),axis=2)!=0).sum(2);print('randuri cu mai multe treceri',(hol!=1).mean())
np.savez_compressed('/home/user/w/ex/fm/cg_w.npz',w=w.astype(np.int8));print(np.percentile(xb,[1,25,50,75,99]))
if __name__=='__main__': vezi('/home/user/w/ex/fm/k3.png',[(iL,(255,120,60),1),(iR,(70,170,255),1),(w==1,(255,255,0),1)],[-8,-4,-2,0,2,4,6,8,10,12,16,20,24,28,32,36,40,44],zc,lambda y:zc(y)+30)
