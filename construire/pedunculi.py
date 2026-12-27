# Pedunculul cerebral, capsula interna si tractul optic la locul de trecere (a cincisprezecea verificare). In harta de start, intre z = -10,5 si -3, manunchiul de fibre era impartit in cutii cu margini drepte:
# mijlocul lui striat purta numele substantei albe bazale, spatele pe al partii retrolentiforme, iar tractul optic era o pata intrerupta. Aici manunchiul (F) si tractul optic (T) sunt trasate pe sectiuni orizontale
# ale scanarii la 0,2 mm, din mm in mm: |x|, y in mm MNI. Hotarul peduncul | capsula ramane o conventie (z = -7,3, usor oblic, perpendicular pe fibre), la fel hotarul spre partea retrolentiforma (oblic, y de la -23 la -18,5).
# Nucleii (subtalamic, substanta neagra, palid, zona incerta) nu se ating. python3 pedunculi.py volum.npy -> out/pedunculi.npz (o_, C_ la 0,2 mm; I_ = marginea reticularului de langa corpul geniculat lateral; P_ = numerele)
import json,sys;import numpy as np;from scipy.ndimage import gaussian_filter as gf,distance_transform_edt as edt,label;from PIL import Image,ImageDraw
W='/home/user/w/';ID=['']+[s['id'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']];O=np.array([-72,-107.5,-69.]);V=np.load(sys.argv[1],mmap_mode='r');R={};H=.2
F={'s':{-10:'13.6,-4.6 15.2,-7.4 17.4,-9.9 19.3,-12.8 20.6,-16 21.4,-18.8 22.6,-21.6 20.8,-22.8 17.2,-24.4 14,-25.6 12.4,-25.2 12.4,-18.8 13,-15 11.5,-11 10,-8 10,-5.5 12,-4.6',
-9:'13.8,-5.4 15.8,-6.8 18,-9.4 20,-13.2 21.4,-16 22.8,-19.6 23.6,-22 22.2,-22.8 19,-23.6 14.8,-24 13.8,-22.8 13,-19.6 12.6,-17.6 12.4,-15.5 12,-12 11,-9 11,-6.5 12,-5',
-8:'14.7,-5.8 17.5,-7.8 19.3,-10.4 20.7,-12.8 21.7,-15.2 22.5,-17.6 23.5,-19.2 23.7,-21.2 22.3,-22.4 19.1,-23.4 15.9,-23.4 14.7,-21.2 14.1,-18.8 13.3,-15 12.5,-12 11.2,-10 10,-8.5 10,-6.3 12.3,-5',
-7:'14.6,-5.8 18,-8 20.6,-10.8 21.8,-12.8 22.4,-15.2 23.4,-16.8 24.4,-18.4 24.8,-20 24.2,-21.8 22,-22.8 19.5,-22.8 17.5,-21.8 16.2,-20.2 15.6,-18 15.4,-16.8 14.9,-15.2 13.9,-13.2 12.9,-10.8 11.6,-8.8 12,-6.4 13.2,-5.2',
-6:'13.8,-6 16.2,-7.4 18.8,-9.4 21,-11.8 22.4,-14 23,-16.2 23.8,-18.4 24.8,-20.2 24.6,-22.4 22.6,-23 20.2,-22.6 18,-20.4 16.4,-18.2 15.8,-16.4 14.5,-13.2 13.1,-10.8 11,-9 12.4,-6.8',
-4:'15.9,-7 18.7,-9.4 20.3,-11.2 21.9,-13.2 22.9,-15.2 23.9,-17.6 25.9,-20 25.1,-22.8 22.3,-22.8 20.7,-21.2 17.9,-18.8 17.1,-16.8 16.3,-15.2 15.1,-12.4 12.7,-10.8 10.3,-8.8 9.1,-6.4 9.5,-4.4 12,-4'},
'd':{-10:'13.8,-6.2 15.8,-8.8 18,-10.2 19.4,-12 20,-14.4 21,-16.8 21.4,-19.2 21.4,-21.6 19.2,-22.8 16,-24.4 12.8,-25.4 11.2,-23.6 11,-21.2 11.6,-18 11.5,-14 11,-10 10,-7 11,-4.8 12.8,-4.5',
-9:'14.8,-6.4 16.6,-8.4 18.8,-10.2 20,-13.2 20.8,-15.6 22,-17.6 22.6,-19.6 22.6,-21.6 20.2,-23.2 17,-24 13.8,-24 13.4,-22 12.8,-19.6 13,-17.6 12.8,-15 12,-11 10.5,-7.5 10.5,-5.5 12.5,-4.4',
-8:'16.1,-7.2 18.1,-9.2 19.9,-11.2 21.1,-13.6 22.1,-15.6 23.3,-17.4 23.5,-19.6 22.5,-21.6 20.1,-23.2 17.7,-23.4 15.9,-22.4 15.3,-20.4 15.2,-18 14.8,-15.6 13.6,-12.8 12,-10.8 11,-8 11.2,-6 13.7,-5.4',
-7:'14.6,-6.6 17.6,-8 19.4,-10 20.8,-12 22,-14 23.2,-16.4 23.6,-18.4 23.2,-20.2 22.4,-22 19.6,-23 17.6,-22.2 16.2,-20.4 15.6,-18 15.2,-15.6 14.9,-13.6 13.5,-11.2 12.3,-8.8 13,-7.2',
-6:'15.8,-6.4 18,-8.4 20,-10.4 21.8,-12.4 23,-14.4 23.8,-16.4 24.2,-18.4 24.4,-20.4 23.4,-22.2 20.6,-22.6 18.2,-21.2 16.6,-18.8 15.8,-16.8 15.3,-14.4 14.3,-12 13.3,-10 13.4,-8',
-4:'15.3,-5.8 18.1,-8.6 20.3,-11.4 22.1,-13.4 23.5,-15.6 24.9,-18 26.5,-20 25.7,-22.4 23.3,-22.8 20.5,-21.2 18.1,-18.8 16.9,-16.8 16.3,-14.8 15.3,-12.4 13.7,-10 11.7,-8 10.5,-6.4 11.3,-4.6'}}
TO={'s':{-10:'13.6,-4.6 16,-5 20,-7.6 21.4,-10.6 20.2,-11.6 21.4,-13.6 21.8,-15.6 23,-17.2 23.4,-19.2 24.4,-21 23.2,-21.6 22.6,-21.6 21.4,-18.8 20.6,-16 19.3,-12.8 17.4,-9.9 15.2,-7.4',
-9:'17,-6.4 18.2,-7.2 21.4,-8.8 22.6,-11.2 24,-14.4 25.2,-17.6 26.2,-21.6 25,-22.4 23.6,-22 22.8,-19.6 21.4,-16 20,-13.2 18,-9.4 16.4,-7.4',-8:'19,-9 21,-9.6 22.3,-10.6 23.7,-12.8 24.7,-15.2 25.9,-18.4 26.3,-19.8 24.7,-20 23.5,-18.6 22.4,-16.6 21.6,-14.4 20.6,-12'},
'd':{-10:'13.8,-5.2 15,-4.8 18,-5.6 20.4,-7.6 20.6,-10 20.8,-12 21.8,-14 22.6,-16 22.8,-18 24,-19.2 23.8,-21.2 22,-22 21.4,-21.6 21.4,-19.2 21,-16.8 20,-14.4 19.4,-12 18,-10.2 15.8,-8.8 13.8,-6.2',
-9:'15.6,-6.4 16.2,-6.2 19,-6.2 21.2,-8.2 22,-10.4 21.4,-12 22.2,-14 23.6,-16 25,-17.6 25.8,-19.6 25.6,-21.6 23.8,-21.6 22.6,-19.6 22,-17.6 20.8,-15.6 20,-13.2 18.8,-10.2 16.6,-8.4',
-8:'18.1,-8.4 20.5,-8 22.5,-10 23.7,-12.8 25.3,-15.6 25.5,-17.6 25.3,-19.6 24.1,-19.2 23.4,-17.2 22.1,-15.4 21.1,-13.4 19.9,-11 18.3,-9.2'}}
def corp(K,x,y,z,sus): # conturul fiecarei sectiuni -> distanta cu semn, amestecata liniar intre sectiuni; deasupra ultimei sectiuni T se inchide rotunjit
    q=6;Z=sorted(K);D=[];f=1 if x[1]>x[0] else -1;g=np.empty((len(z),len(y),len(x)),np.float32)
    for v in Z:
        p=[tuple(float(t) for t in w.split(',')) for w in K[v].split()];im=Image.new('L',(len(x)*q,len(y)*q));ImageDraw.Draw(im).polygon([((f*(a-x[0])/H+.5)*q,((b-y[0])/H+.5)*q) for a,b in p],fill=1);m=np.asarray(im)>0;D.append((edt(m)-edt(~m))[q//2::q,q//2::q]*H/q)
    for j,v in enumerate(z): i=int(np.clip(np.searchsorted(Z,v),1,len(Z)-1));k=np.clip((v-Z[i-1])/(Z[i]-Z[i-1]),0,1);g[j]=D[i-1]*(1-k)+D[i]*k-sus*max(0,v-Z[-1])
    return gf(g,(1.,1.2,1.2))
for d in 'sd':
    nu=lambda t:ID.index(t+'-'+d);P,CP,RL,TR,ST=nu('basis-pedunculi'),nu('capsula-interna-crus-posterius-massa-alba'),nu('capsula-interna-pars-retrolentiformis-massa-alba'),nu('tractus-opticus'),nu('substantia-alba-lobi-temporalis-massa-alba')
    lo,hi=((-34.,-34.,-20.),(-4.,-2.,6.)) if d=='s' else ((4.,-34.,-20.),(34.,-2.,6.));n=[round((hi[e]-lo[e])/H) for e in range(3)];x,y,z=(lo[e]+.1+H*np.arange(n[e]) for e in range(3))
    ix=np.ix_(*[np.round((q-O[e])*2).astype(int) for e,q in((2,z),(1,y),(0,x))]);L=np.asarray(V[ix]);C=np.zeros(L.shape,np.uint16)
    # manunchiul si tractul
    f,t=corp(F[d],np.abs(x),y,z,0),corp(TO[d],np.abs(x),y,z,1.5);X,Y,Z=np.abs(x)[None,None],y[None,:,None],z[:,None,None];act=(Z>-10.6)&(Z<-2.6);B=(f>0)&(f>=t)&act;T=(t>0)&(t>f)&act&(Z<-7)
    ped=Z< -7.3-(3*(X-17)+2*(Y+13))/12;yb=np.where(Z<-6,-40.,-23+(Z+6)*1.125);C[B&ped]=P;C[B&~ped&(Y>yb)]=CP;C[T]=TR
    # fostele nume de peduncul, tract si crus posterius ramase in afara conturului trec la substanta alba vecina
    zon=(Z>-10.6)&(Z<-6.2);nume=np.array(['massa-alba' in i or i=='mesencephalon' for i in ID]);vechi=(np.isin(L,[P,TR])&(Z>-10.6)&(Z<-2.6)|np.isin(L,[CP])&zon)&~B&~T;ok=nume[L]&~np.isin(L,[P,TR,CP])&~B&~T
    w=L[tuple(edt(~ok,return_distances=False,return_indices=True))];b=(C==0)&(edt(~vechi)*H<=.6)&zon|vechi;C[b]=w[b]
    # sub palid, intre tractul optic si putamen, fasia de substanta alba era un mozaic de nume (mai ales in dreapta): de la spate la fata partea retrolentiforma, substanta alba temporala, substanta alba bazala
    BA=nu('substantia-alba-basalis-massa-alba');wm=np.array(['massa-alba' in i and not i.startswith('fasciculus-unc') for i in ID])[L];yy=np.broadcast_to(Y+.35*(X-24)-.5*(Z+8),L.shape);sub=wm&~B&~T&zon&(Z<-6.4)&(X<24.5-.42*Y)&(X>17.5-.25*(Y+8))&(Y<1)&(Y>-22);C[sub]=np.where(yy<-14.5,RL,np.where(yy<-4.5,ST,BA))[sub]
    u=lambda m:round(m.sum()*H**3);AL=np.array([('massa-alba' in i) or i.startswith(('basis-pedunculi','tractus-opticus','mesencephalon')) for i in ID]);print(d,'peduncul',u(L==P),'tract',u(L==TR),'| manunchi luat de la',{ID[a]:round(c*H**3) for a,c in zip(*np.unique(L[(C==P)&(L!=P)&AL[L]],return_counts=True)) if c>250},'| capsula de la',{ID[a]:round(c*H**3) for a,c in zip(*np.unique(L[(C==CP)&(L!=CP)&AL[L]],return_counts=True)) if c>250},'| tract de la',{ID[a]:round(c*H**3) for a,c in zip(*np.unique(L[(C==TR)&(L!=TR)&AL[L]],return_counts=True)) if c>125},'| afara catre',{ID[a]:round(c*H**3) for a,c in zip(*np.unique(C[vechi],return_counts=True)) if c>125})
    # insule cu numele substantei albe temporale ramase inauntrul pedunculului
    a=np.round((np.array(lo)-O)*2).astype(int);b=np.round((np.array(hi)-O)*2).astype(int);l=np.asarray(V[a[2]:b[2],a[1]:b[1],a[0]:b[0]]);j,c=label(l==ST,np.ones((3,3,3)));I=np.zeros(l.shape,bool)
    for i in range(1,c+1):
        t_=j==i;v=(edt(~t_)<=1.5)&~t_
        if t_.sum()<200 and (l[v]==P).mean()>.6: I|=edt(~t_)<=1.5
    I=I[np.ix_(*[np.clip(np.round((q-O[e])*2).astype(int)-a[e],0,l.shape[2-e]-1) for e,q in((2,z),(1,y),(0,x))])]&(C==0);C[I]=P
    # nucleul reticular nu inconjoara lateral corpul geniculat: acolo, pe scanare, sunt direct fibrele radiatiei optice (partea retrolentiforma)
    I=(L==nu('nucleus-reticularis-thalami'))&(Z>-11)&(Z<-4.2)&(Y<-23.9)&(X>21.5);I=(edt(~I)*H<=.5)&(Y<-23.9)&(X>21.5)&(Z<-4.2)&~T&~B;C[I]=RL;print('  reticular lateral de geniculat',round((I&(L==nu('nucleus-reticularis-thalami'))).sum()*H**3,1));R['I_'+d]=I;R['P_'+d]=np.array([P,CP,TR,ST]);R['S_'+d]=sub;R['o_'+d]=np.array(lo)+.1;R['C_'+d]=C
np.savez_compressed(W+'out/pedunculi.npz',**R)
