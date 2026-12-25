# Nucleul nervului accesor: coloana de motoneuroni din partea dorsolaterala a cornului anterior, de la decusatia piramidelor pana la segmentul C5. Axa se citeste din conturul cornului anterior -> out/rep_zu_acc.pkl
import sys,pickle;sys.path.insert(0,'/home/user/w/scripts')
from neted import *;import neted
from citire import S as SS,ia
from common import ap,T,Ti
neted.h=h_=.12;R={}
for sd,la in(('s','l'),('d','r')):
    P=ap(Ti,ia(next(s for s in SS if s['id']=='cornu-anterius-medullae-spinalis-'+sd))[0]);q=-1 if sd=='s' else 1;z=np.arange(-70,-138.1,-2.);c=[]
    for a in z: Q=P[abs(P[:,2]-a)<2.2];x=np.abs(Q[:,0]);c.append([q*(x.max()-.45),Q[:,1].min()+.72,a])
    c=np.array(c);c[:,:2]=gf(c[:,:2],[2.,0]);t=c[0]-c[3];c=np.r_[[[c[0,0]-0*q,c[0,1]+1.55,-62.5],[c[0,0],c[0,1]+.8,-66]],c];C=ap(T,c);u=np.arange(0,len(C)-1,.05);C=np.stack([np.interp(u,np.arange(len(C)),C[:,k]) for k in range(3)],1);C=gf(C,[18,0])
    o=C.min(0)-1.5;n=np.ceil((C.max(0)+1.5-o)/h_).astype(int);n+=n%2;G=np.stack(np.meshgrid(*[o[k]+h_*np.arange(n[k]) for k in(2,1,0)],indexing='ij'),-1)[...,::-1];d,j=KD(C).query(G,distance_upper_bound=2,workers=4);j=np.minimum(j,len(C)-1);s=j/(len(C)-1);r=.42*np.clip(np.minimum(s,1-s)/.05,0,1)**.5*(1+.1*np.sin(s*60));phi=np.where(np.isfinite(d),r-d,-2).astype(np.float32);phi=gf(phi,.8)
    e=intreg(phi,o,1);R['Nucleus nervi accessorii',la]=dict(v=e['v'],f=e['f'],n=e['n'],vol=e['vol']);p=ap(Ti,e['v']);print(sd,len(e['f']),round(e['vol'],1),p.min(0).round(1),p.max(0).round(1))
pickle.dump(R,open(W+'out/rep_zu_acc.pkl','wb'))
