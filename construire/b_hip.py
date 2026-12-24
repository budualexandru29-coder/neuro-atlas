# Nucleii hipotalamusului: atlasul Neudorfer 2020 (zenodo 3942115, CC BY 4.0, medie din 990 de persoane, 0,25 mm, MNI 2009b) -> out/b_hip.pkl
# neu/crop.npz vine din neu0.py. Peretele ventriculului III este potrivit pe creierul ex vivo; restul ramane pe loc.
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
exec(open('/home/user/w/scripts/b_brain.py').read().split("part=sys.argv[1]")[0])
E=np.load(W+'neu/crop.npz');L=E['L'];A=E['A'];O=A[:3,3];H=.25
u=np.load(W+'ex/m400.npy',mmap_mode='r');B=np.load(W+'ex/A400.npy')
x,y,z=[O[i]+H*np.arange(L.shape[i]) for i in range(3)]
G=np.empty(L.shape,np.float32);yy,xx=np.meshgrid((y-B[1,3])/.4,(x-B[0,3])/.4)
k0=int((z[0]-B[2,3])/.4)-3;sub=np.asarray(u[k0:int((z[-1]-B[2,3])/.4)+4]).astype(np.float32)
for k in range(len(z)): G[:,:,k]=map_coordinates(sub[max(int((z[k]-B[2,3])/.4)-k0-2,0):][:6],[np.full(yy.shape,(z[k]-B[2,3])/.4-k0-max(int((z[k]-B[2,3])/.4)-k0-2,0)),yy,xx],order=1)
dark=gaussian_filter(G,1)<62;MED=np.isin(L,[19,20,21,22,23,24,29,30,31,32,37,38,47,48,51,52]);ax=np.abs(x);out=[]
F={}
for s in(-1,1):
    i=np.where(x*s>=0)[0];i=i[np.argsort(ax[i])];d=dark[i];run=np.where(d.all(0),99,(~d).argmax(0))*H # latimea ventriculului de la linia mediana
    m=MED[i];le=np.where(m.any(0),m.argmax(0),0)*H+ax[i[0]];ok=m.any(0)&(le<4)&(run>.3)&(run<5)&(yy[0,:,None]*0+1>0)
    dd=np.where(ok,np.clip(run+.1-le,-1.2,2.2),0);w=gaussian_filter(ok.astype(np.float32),5);dd=gaussian_filter(dd.astype(np.float32),5)/np.maximum(w,.12)
    F[s]=dd;print('deplasare perete',s,'mediana',round(float(np.median((run-le)[ok])),2),'dupa netezire',np.round([dd[ok].min(),np.median(dd[ok]),dd[ok].max()],2),int(ok.sum()))
sg=np.where(x<0,-1,1);R_=14.;src=np.empty(L.shape,np.float32)
for i in range(len(x)):
    D=F[sg[i]];a=ax[i];src[i]=sg[i]*np.where(a<R_,np.maximum((a-D)/(1-D/R_),-.01),a) # x' = x + D(1-x/14)
yi,zi=np.meshgrid(np.arange(len(y)),np.arange(len(z)),indexing='ij')
def warp(l):
    q=np.empty(L.shape,np.float32);m=(L==l).astype(np.float32)
    p=np.argwhere(m);a,b,c=np.maximum(p.min(0)-14,0);d,e,f=np.minimum(p.max(0)+15,L.shape);q[:]=0;m=m[a:d,b:e,c:f] # doar in jurul nucleului
    for i in range(a,d): q[i,b:e,c:f]=map_coordinates(m,[(src[i,b:e,c:f]-O[0])/H-a,yi[b:e,c:f]-b,zi[b:e,c:f]-c],order=1)
    return q
tes=gaussian_filter(G,.8)>58
N=[(19,'Nucleul preoptic medial','Nucleus preopticus medialis'),(47,'Nucleul suprachiasmatic','Nucleus suprachiasmaticus'),(45,'Nucleul supraoptic','Nucleus supraopticus'),(21,'Nucleul paraventricular','Nucleus paraventricularis hypothalami'),
(53,'Aria hipotalamică anterioară','Area hypothalamica anterior'),(31,'Nucleul periventricular','Nucleus periventricularis hypothalami'),(23,'Nucleul periventricular dorsal','Nucleus periventricularis dorsalis hypothalami'),(29,'Nucleul arcuat (infundibular)','Nucleus arcuatus hypothalami'),
(27,'Nucleul ventromedial','Nucleus ventromedialis hypothalami'),(37,'Nucleul dorsomedial','Nucleus dorsomedialis hypothalami'),(25,'Aria hipotalamică laterală','Area hypothalamica lateralis'),(49,'Nucleul tuberomamilar','Nucleus tuberomammillaris'),
(51,'Nucleul hipotalamic posterior','Nucleus posterior hypothalami'),(9,'Corp mamilar','Corpus mammillare'),(3,'Bandeleta diagonală (Broca)','Stria diagonalis')]
from scipy.ndimage import label
import csv,edt as edt_
ed=lambda b:edt_.edt(np.ascontiguousarray(b),parallel=4)*H
def forma(m,sig,frac,tri=.035,it=20,up=2):
    "suprafata neteda dintr-o masca: camp netezit, prag ales ca volumul sa fie frac din cel initial, normale din camp"
    q=np.argwhere(m);lo=np.maximum(q.min(0)-12,0);hi=np.minimum(q.max(0)+13,m.shape);c=m[tuple(slice(a,b) for a,b in zip(lo,hi))]
    sd=np.clip(ed(c)-ed(~c),-1.5,1.5);g=gaussian_filter(zoom(sd.astype(np.float32),up,order=1,grid_mode=True,mode='nearest'),sig/H*up);n=int(c.sum()*up**3*frac);th=np.partition(g.ravel(),-n)[-n]
    v,f,_,_=marching_cubes(g,th);v=taubin(v,f,it);u_=ap(A,(v+.5)/up-.5+lo);v=mni(u_);ar=np.linalg.norm(np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]),axis=1).sum()/2;v,f=simp(v,f,max(900,ar/tri));f=orient(v,f);n=vnorm(v,f)
    return v,f,n,float(c.sum()*H**3)
COR=np.zeros(L.shape,bool) # tot tesutul hipotalamusului
PUB={} # volumul mediu publicat, pe parti (spatiul nativ, nu MNI)
for c in csv.reader(open(W+'neu/Average_left_right_hemispheric_hypothalamic_volumes.csv',encoding='utf8')):
    if len(c)>7 and c[7].replace('.','').isdigit(): PUB[c[2]]=(float(c[5]),float(c[7]))
AB={19:'MPO',47:'SCh',45:'SO',21:'PA',53:'AHA',31:'PE',23:'DP',29:'AN',27:'VM',37:'DM',25:'LH',49:'TM',51:'PH',9:'MM',3:'dB'}
for l,ro,la in N:
    for s,k,q in(('r',l,1),('l',l+1,-1)):
        a=warp(k);m=(a>.5)&tes&((x*q>-.3)[:,None,None]);c,n=label(m)
        if n>1: z_=np.bincount(c.ravel());z_[0]=0;m=np.isin(c,np.where(z_>.15*z_.max())[0])
        if l!=3: COR|=m
        vp=PUB[AB[l]][0 if s=='l' else 1];v0=float((L==k).sum()*H**3);thin=l in(21,31,23,29,47,45);v,f,n_,vl=forma(m,.34 if vp<9 else .42 if thin else .6,.86 if l!=3 else 1.)
        out.append(dict(src='U',key='U%d'%l,side=s,ro=ro,la=la,g='bg' if l==3 else 'hy',v=v,f=f,n=n_,fid='A' if vp<20 else 'S',vol=vp));p=ap(Ti,v);print(s,la,'publicat',vp,'atlas',round(v0,1),'aici',round(vl,1),len(f),p.mean(0).round(1))
# corpul hipotalamusului: tesutul real dintre si din jurul nucleilor, cu peretele ventriculului III, tuber cinereum si corpii mamilari
tw=gaussian_filter(G,1.2)>60
for s_,q in(('r',1),('l',-1)):
    h=COR&(x*q>-.3)[:,None,None];h=ed(~h)<=2.6;h=~(ed(h)<=2.0)&h;med=(x*q>=.1)[:,None,None] # inchidere de 2,6 mm, cu 0,6 mm de tesut in jur
    h&=med&tw;c,n=label(h);z_=np.bincount(c.ravel());z_[0]=0;h=c==z_.argmax();v,f,n_,vl=forma(h,.55,1.,.06);out.append(dict(src='U',key='HYc',side=s_,ro='Hipotalamus (țesutul dintre nuclei)',la='Hypothalamus',g='hy',v=v,f=f,n=n_,fid='S',vol=round(vl)));print('corp',s_,round(vl),len(f))
# tija hipofizei din modelul corpului se oprea la ~2 mm sub tuber cinereum: partea de sus este prelungita pana la el, glanda ramane in sa
for r in pickle.load(open(W+'out/b_z.pkl','rb')):
    if r['la'] in('Adenohypophysis','Neurohypophysis'):
        p=ap(Ti,np.asarray(r['v'],float));t=np.clip((p[:,2]+30)/9.3,0,1);p[:,2]+=2.4*t*t*(3-2*t);p[:,1]+=.6*t*t*(3-2*t);r=dict(r,v=ap(T,p));r['n']=vnorm(r['v'],r['f'])*np.sign((vnorm(r['v'],r['f'])*r['n']).sum()) if r.get('n') is not None else None;out.append(r)
pickle.dump(out,open(W+'out/b_hip.pkl','wb'))
