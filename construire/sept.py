# Septul pelucid: tot ce ramane intre peretii mediali ai celor doi ventriculi laterali, intre corpul calos si fornix, pe scanarea la 0,2 mm -> out/tras_se.pkl
import os;os.environ['ATLAS']='/home/user/w/ex/atlas3/' # datele de dinaintea acestei corecturi (commit 8c6e806)
import sys,pickle;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
from ventricule import *
if __name__=='__main__':
    R=pickle.load(open(W+'out/tras_nc.pkl','rb'));Q=pickle.load(open(W+'out/tras.pkl','rb'));U,o=cutie((-9,-26,-6),(9,34,30));n=np.array(U.shape[::-1]);g=lambda r:umple(np.asarray(r['v'],float),np.asarray(r['f']),o-h/2,n,h)
    a,b=g(R['ventriculus-lateralis-s']),g(R['ventriculus-lateralis-d']);fo=g(Q['fornix'])|g(Q['columna-fornicis-s'])|g(Q['columna-fornicis-d'])|g(Q['commissura-fornicis']);x,y,z=[o[k]+np.arange(n[k])*h for k in range(3)]
    d1,d2_=E(~a),E(~b);M=(d1+d2_<3.6)&~a&~b&~fo&(np.abs(x)<3)[None,None,:]
    # numai intre pereti: pe fiecare rand x, septul e intre ultimul voxel al ventriculului stang si primul al celui drept
    ls=np.where(a.any(2),n[0]-1-a[:,:,::-1].argmax(2),-1);ld=np.where(b.any(2),b.argmax(2),n[0]+5);X=np.arange(n[0])[None,None,:];ok=(ls>=0)&(ld<=n[0]);M&=ok[:,:,None]&(X>ls[:,:,None])&(X<ld[:,:,None])
    l,_=label(M);c=np.bincount(l.ravel());c[0]=0;M=l==c.argmax()
    from scipy.ndimage import binary_fill_holes;P=binary_fill_holes(M.any(2));m=(ls+ld)/2.;print('gauri umplute',(P&~M.any(2)).sum(),'subtiri',(P&(M.sum(2)<4)).sum());M|=P[:,:,None]&ok[:,:,None]&(np.abs(X-m[:,:,None])<=2)
    print('sept',round(M.sum()*h**3),'mm3; y',y[M.any((0,2))][[0,-1]],'z',z[M.any((1,2))][[0,-1]],'grosime medie',round(M.sum()*h/M.any(2).sum(),2));ys=[(round(float(yy),1),np.round(z[M[:,j].any(1)][[0,-1]],1).tolist()) for j,yy in enumerate(y) if j%25==0 and M[:,j].any()];print(ys)
    pickle.dump({'septum-pellucidum':fata(M,.25,o)},open(W+'out/tras_se.pkl','wb'))
