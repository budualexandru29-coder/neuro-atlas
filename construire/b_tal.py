# Talamusul, hipocampul si amigdala ca intreg: suprafata comuna a partilor lor (o piesa pe fiecare parte), pentru vederile in care partile nu sunt separate -> out/b_tal.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
exec(open('/home/user/w/scripts/b_brain.py').read().split("part=sys.argv[1]")[0])
from hd_scrie import taietura,NUC
from scipy.ndimage import label
import edt as edt_
H=.25;out=[]
def umple(P,F,o,n): # voxelizare: plan cu plan
    V=np.zeros(n[::-1],bool)
    for k in range(n[2]):
        z=o[2]+k*H
        if P[:,2].min()<=z<=P[:,2].max():
            m=taietura(P,F,2,0,1,z,n[0],n[1],o[0],o[1],H)
            if m is not None: V[k]=m
    return V
for gr,key,ro,la,src,R,sg in(('th','TH','Talamus','Thalamus','T',1.3,1.7),('hp','HP','Hipocamp','Hippocampus','H',1.7,1.5),('am','AM','Amigdala','Corpus amygdaloideum','H',1.2,1.5)): # raza de inchidere in mm, netezirea in voxeli
  for sd in 'lr':
      s=-1 if sd=='l' else 1;T_=[(P,F) for k,g,_,P,F in NUC if g==gr and P[:,0].mean()*s>0];Q=np.concatenate([p for p,_ in T_]);o=np.floor(Q.min(0))-4;n=np.ceil((Q.max(0)+4-o)/H).astype(int)
      U=np.zeros(n[::-1],bool)
      for P,F in T_: U|=umple(P,F,o,n)
      A=np.zeros_like(U) # vecinii care nu apartin intregului
      for k,g,nume,P,F in NUC:
          if g in('ve','di','bg','bn','hy','am','th')+(('hp',) if gr=='am' else ()) and g!=gr and (P.max(0)>o).all() and (P.min(0)<o+n*H).all() and 'Chiasma' not in nume: A|=umple(P,F,o,n)
      d=edt_.edt(~U)*H<=R;C=(edt_.edt(d)*H>R)|U;C&=~(A&~U);X=o[0]+H*np.arange(n[0]);C&=(X*s>.6)[None,None]|U
      f=gaussian_filter(C.astype(np.float32),sg);c,m=label(f>.5);z=np.bincount(c.ravel());z[0]=0;f[(c>0)&(c!=z.argmax())]=0
      print(key,sd,'parti',round(U.sum()*H**3),'intreg',round((f>.5).sum()*H**3),'bucati',sorted(z)[::-1][:4])
      v,t,_,_=marching_cubes(f,.5);v=taubin(v,t,8);v=mni(v[:,::-1]*H+o);v,t=simp(v,t,12000);t=orient(v,t)
      out.append(dict(src=src,key=key,side=sd,ro=ro,la=la,g=gr,v=v,f=t,n=vnorm(v,t),fid='S',vol=int((f>.5).sum()*H**3)))
pickle.dump(out,open(W+'out/b_tal.pkl','wb'))
