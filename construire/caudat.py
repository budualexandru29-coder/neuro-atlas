# Nucleul caudat: cap, corp si coada din contururile trasate pe scanarea la 0,2 mm (contururi.py: NC, NT) -> out/tras_nc.pkl
import os;os.environ['ATLAS']='/home/user/w/ex/atlas3/'
import sys,pickle;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
import numpy as np;from ventricule import *;from contururi import NC,NT,NL;from PIL import Image,ImageDraw;from tras import curba;from scipy.ndimage import shift
from scipy.spatial import cKDTree
def poli(t,sg,o,n):
    im=Image.new('1',(n[0]*4,n[2]*4));dr=ImageDraw.Draw(im)
    for b in t.split('|'): p=curba(np.array(nr(b),float))*[sg,1];dr.polygon([tuple(w) for w in ((p-[o[0]-h/2,o[2]-h/2])/h*4).tolist()],fill=1)
    m=np.asarray(im).reshape(n[2],4,n[0],4).mean((1,3))>.5;return np.clip((edt_.edt(np.ascontiguousarray(m))-edt_.edt(np.ascontiguousarray(~m)))*h,-6,6)
def corp(sd,sg,o,n,y):
    q=NC[sd];Y=sorted(q);G=np.stack([poli(q[k],sg,o,n) for k in Y]);yc=np.clip(y,Y[0],Y[-1]);f=PchipInterpolator(Y,G,axis=0)(yc)
    # intre felii forma aluneca odata cu centrul ei: fiecare camp se aduce la centrul comun, se interpoleaza, apoi se duce la loc
    ce=np.array([[v.mean() for v in np.nonzero(g>0)] for g in G]);cy=PchipInterpolator(Y,ce)(yc);cm=ce.mean(0);G2=np.stack([shift(g,cm-c_,order=1,mode='nearest') for g,c_ in zip(G,ce)]);f2=PchipInterpolator(Y,G2,axis=0)(yc)
    for j in range(len(y)):
        if y[j]>-33.2: f[j]=shift(f2[j],cy[j]-cm,order=1,mode='nearest')
    cap=np.where(y<Y[0],(Y[0]-y)*.8,0)+np.where(y>Y[-1],(y-Y[-1])*1.2,0);N_=((f-cap[:,None,None])>0).transpose(1,0,2)
    for t in(np.array(NT[sd]),np.array(NL[sd])):
     u_=np.r_[0,np.cumsum(np.linalg.norm(np.diff(t[:,:3],axis=0),axis=1))];p=PchipInterpolator(u_,t)(np.arange(0,u_[-1],.1));i=np.round((p[:,:3]*[sg,1,1]-o)/h).astype(int)
     for (a,b,c),r in zip(i,p[:,3]):
         k=int(r/h)+1;s=[slice(max(v-k,0),v+k+1) for v in(c,b,a)];g=np.meshgrid(*[np.arange(q_.start,min(q_.stop,m))-v for q_,m,v in zip(s,N_.shape,(c,b,a))],indexing='ij');N_[tuple(slice(q_.start,q_.start+w) for q_,w in zip(s,g[0].shape))]|=sum(w.astype(float)**2 for w in g)*h*h<=r*r
    return N_
if __name__=='__main__':
    R={};TV=pickle.load(open(W+'out/tras_ve.pkl','rb'))
    for sd,sg in(('s',-1),('d',1)):
        P=np.asarray(ap(Ti,np.asarray(ia(ID['nucleus-caudatus-'+sd])[0],float)));a=P.min(0)-6;b=P.max(0)+6;a[1]=-41
        if sg>0:a[0]=max(a[0],0)
        else:b[0]=min(b[0],0)
        U,o=cutie(a,b);n=np.array(U.shape[::-1]);y=o[1]+np.arange(n[1])*h;t=TV['ventriculus-lateralis-'+sd];Ve=umple(t['v'],t['f'],o-h/2,n,h)
        Cn=corp(sd,sg,o,n,y);Cn&=~(Ve&(y>2)[None,:,None]);V=Cn&~vechi('thalamus-'+sd,o,n)&~vechi('nucleus-accumbens-'+sd,o,n);l,nn=label(V);c=np.bincount(l.ravel());c[0]=0;say(sd,'bucati',c[c>30]);V=l==c.argmax();R['nucleus-caudatus-'+sd]=fata(V,.35,o);say(sd,round(V.sum()*h**3))
        # ventriculul lateral fara peretele pe care sta caudatul
        a,b=t['v'].min(0)-2,t['v'].max(0)+2;U,o2=cutie(a,b);n2=np.array(U.shape[::-1]);Ve=umple(t['v'],t['f'],o2-h/2,n2,h);C2=corp(sd,sg,o2,n2,o2[1]+np.arange(n2[1])*h);y2=o2[1]+np.arange(n2[1])*h;Ve&=~(E(~(C2&(y2<2)[None,:,None]))<.15);Ve=E(~(E(Ve)>.25))<=.3;R['ventriculus-lateralis-'+sd]=fata(mare(Ve),.3,o2);say(sd,'ventricul',round(Ve.sum()*h**3))
    pickle.dump(R,open(W+'out/tras_nc.pkl','wb'))
