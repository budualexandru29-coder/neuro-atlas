# Marginea dintre fibre (capsula interna, piciorul pedunculului) si ce este deasupra liniei luminoase de pe scanarea de 0,2 mm (a paisprezecea verificare): tegment, zona incerta, nucleu reticular, talamus ventral, corp geniculat lateral; plus coltul posterior al piciorului si fata mediala a uncusului.
# Marginea a fost urmarita cu ochiul pe sectiuni coronale (E, puncte |x|,z la fiecare y) si asezata apoi pe scanare prin linia de cumpana a gradientului, la cel mult 1 mm de punctele urmarite.
# Intrare: volumul de etichete la 0,5 mm (argument). Iesire: out/mezencefal_nume.npz (n_s, n_d = etichete noi la 0,2 mm, 0 = neschimbat; o_s, o_d = originea in mm MNI)
import json,re,sys;import numpy as np;from scipy.ndimage import gaussian_filter as gf,gaussian_gradient_magnitude as ggm,distance_transform_edt as edt,label;from skimage.segmentation import watershed
W='/home/user/w/';ID=['']+[s['id'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']];OU=np.array([-98.05,-134.05,-72.05]);OA=np.array([-72,-107.5,-69]);H=.2
et=lambda p:np.array([bool(re.match(p,k)) for k in ID]);FIB=et(r'basis-ped|capsula-interna|corona-radiata-sup|substantia-alba-lobi-temp');CG=et('corpus-geniculatum|area-pretect');TAL=et(r'(nucleus-.*-thalami|nucleus-(pulv|ventralis-(ant|lat|post)|centr|medio|lateralis-(post|dors)|parafasc|limit)|thalamus|lamina-med)')|CG;UN=et(r'gyrus-(para|dent)|cornu-amm|subic|parasub|presub|area-(trans|ent)|hippoc|nucle.*-amygd|area-am')
FIX=et(r'substantia-nigra|nucleus-(ruber|subthal|caud)|globus|putamen|area-tegm|tractus-opt|colliculus|commiss|ventric|aqued')
E=dict(s={-5.5:[(15,13),(14.7,7.6),(13.5,4.9),(11.8,2.2),(10,-.5),(8.5,-2.7),(7,-4.3)],-8:[(17.3,13),(16.7,8),(14.7,4),(12.9,1),(11.2,-1.6),(9,-4.3)],-11:[(18.8,13),(17.5,7),(16,3),(14.8,0),(13,-3),(10.5,-5)],-14:[(19.4,13),(18.3,7),(17.5,3),(16.5,0),(15.7,-3),(14.8,-4.6),(9,-8)],-17:[(21.4,13),(20.5,7),(19.6,2),(18.7,-1),(17.2,-3.5),(16.3,-5.5),(14.5,-7.8),(10,-9.5)],
-19:[(22.6,13),(22,7),(21,2),(19.8,-1.5),(18.3,-4.5),(16.3,-7),(14.5,-8.3),(12,-9.3),(9,-10.8)],-21:[(23.8,13),(24,7),(23.3,3),(22,-1),(20.5,-4),(18,-6.5),(16,-8),(14,-8.8),(11,-9.8)],-22:[(24,13),(24.2,7),(23.7,3),(22.9,0),(21.5,-3),(19.5,-5.5),(17,-7.3),(14,-9),(11.5,-9.8)],
-23:[(24.2,13),(24.5,7),(23.8,2),(23,-1),(22,-4),(20.3,-5.8),(22,-6.5),(27,-6.8),(28,-10.6),(20.3,-10.6),(20,-8.6),(17,-7.9),(14,-9.3),(11.5,-10)],-24:[(24.3,13),(24.7,7),(24.3,3),(23.7,0),(22.3,-3),(21,-5),(25,-5.3),(26.7,-7.3),(27.5,-10.6),(18.8,-10.6),(18.5,-9.3),(16,-9.1),(14,-9.4),(11.5,-10.3)],
-25:[(24.3,13),(25.2,7),(24.7,3),(23.9,0),(22,-3.4),(21.2,-5.2),(24,-5.5),(26,-7),(27.5,-10.6),(18.8,-10.8),(17,-10.4),(13,-10.1),(11.3,-10.7)],-26:[(24.3,13),(25.2,7),(24.6,3),(24.2,0),(23.3,-3.5),(24.5,-5.2),(26,-7),(28,-10.8),(18,-9.8),(15.5,-11),(11.5,-11)],
-27:[(24.3,13),(25,8),(25,4),(24.9,0),(24,-2.3),(23,-4.3),(24.6,-5.8),(25.2,-7.3),(28.5,-9.4),(28.5,-10.5),(11.5,-12)],-29:[(23,13),(24.8,8),(25.8,4),(26,0),(25.4,-3),(24.2,-5),(24.6,-6.3),(27,-7.9),(27,-9),(11.5,-12)],-31:[(23,13),(25.2,8),(26,4),(26.4,0),(26.2,-3),(25.5,-5),(26,-7),(11.5,-10)],-33:[(18.5,13),(20,10),(21.7,7),(23.6,3.5),(25,0),(26.5,-4.5),(11.5,-6)]},
d={-5.5:[(16.9,13),(15.6,7.6),(14.2,4.9),(12.8,2.2),(10.6,-.5),(8.5,-3.2)],-8:[(18.3,13),(17,7),(15.6,3),(14.2,0),(12.5,-2.5),(10.5,-4)],-11:[(19.7,13),(18.5,7),(17.3,3),(16,0),(14.7,-2.5),(13.5,-4),(9,-5.5)],-14:[(21,13),(20,7),(19,3),(17.8,0),(16.8,-3),(15.9,-4.6),(9,-9)],-17:[(22,13),(21.5,7),(21,3),(19.7,0),(18,-3),(16.3,-5.3),(14.5,-7.7),(10,-10)],-19:[(22.8,13),(22.6,7),(22.3,3),(21.2,0),(19,-3),(17.3,-5.5),(15.2,-7.6),(13,-9),(9,-11)],
-21:[(23.5,13),(23.8,7),(23.2,3),(22.7,0),(21,-4),(18.5,-6.5),(15,-8.3),(13,-9),(10,-10)],-22:[(23.7,13),(24,7),(23.5,3),(23,0),(22,-2.5),(20,-5.5),(17.5,-7.2),(14.5,-8.6),(12,-9.5)],-23:[(23.6,13),(24,7),(23.6,3),(22.9,0),(21.8,-3.5),(21,-5.3),(25,-4.8),(27,-7),(27,-10.6),(20.3,-10.4),(19,-7.6),(17,-7.9),(14,-9.2),(11.5,-10)],
-24:[(23.6,13),(24.5,7),(24,3),(23.3,0),(22.2,-3),(21,-5.2),(23.5,-4.7),(25.7,-6.5),(26.7,-8),(28.5,-10.7),(18,-10.7),(15,-9.7),(11,-10.3)],-25:[(23.4,13),(24.3,7),(23.8,3),(23.3,0),(22.5,-2.5),(21.3,-4.8),(23.2,-4.3),(25.2,-6),(25.5,-8),(28.5,-10.7),(18,-10.7),(11,-10.8)],
-26:[(23.4,13),(24.5,7),(24.4,3),(24.2,0),(23.8,-3),(23.2,-4.2),(24.5,-6.5),(25,-8),(28.5,-10.7),(16,-11),(11,-11.2)],-27:[(23.6,13),(24.2,8),(24.8,4),(25.5,0),(24.8,-3),(23.6,-4.8),(23.9,-6.6),(26,-8.6),(27,-10.2),(11,-12)],-29:[(20.5,13),(22.5,11),(24.6,7),(25.8,3),(26.5,0),(26.3,-3),(25.5,-4.8),(27.5,-6),(27,-8),(11,-10)],-31:[(17,13),(20,9.5),(23.5,6),(25,3.5),(25.5,0),(25.5,-3),(25.5,-5.5),(11,-6)]})
# corpul geniculat lateral, in aceleasi sectiuni
GL=dict(s={-23:[(27,-6.6),(22,-6.4),(20,-8.2),(20,-10.6),(28.5,-10.6)],-24:[(27,-7),(25,-5.1),(21,-5.1),(19.5,-7.5),(18.7,-10.6),(28,-10.6)],-25:[(26.3,-7),(24,-5.4),(21.4,-5.4),(19.7,-8),(18.8,-10.6),(28,-10.8)],-26:[(26.3,-7),(24.5,-5.2),(22,-4.8),(20,-5.5),(19,-9.5),(28.5,-11)],-27:[(25.5,-7),(24.5,-5.5),(23,-4.2),(20,-4.4),(18.8,-7.8),(28.8,-10.6)],-28:[(25.2,-7),(24.7,-4.8),(22,-4.2),(19,-4.2),(17.5,-7),(27.5,-10)],-29:[(25.2,-6),(22,-5),(19,-3.6),(16.7,-3.6),(16.3,-6.5),(27.5,-9)],-30:[(26,-6.2),(22,-5.2),(18.5,-4.2),(18.5,-6.5),(26.5,-8)]},
d={-23:[(19.5,-7.2),(21,-5.2),(25,-4.7),(27.2,-7),(27.2,-10.6),(20,-10.6)],-24:[(18,-10.7),(19,-7.5),(20.5,-5.1),(23.5,-4.6),(25.8,-6.4),(26.8,-8),(28.5,-10.7)],-25:[(18,-10.7),(19,-7),(20.5,-4.9),(23.2,-4.2),(25.3,-6),(25.6,-8),(28.5,-10.7)],-26:[(18.8,-10),(19.1,-6),(19.8,-4.4),(23.2,-4.1),(24.7,-6.5),(25.2,-8),(28.5,-10.7)],-27:[(18.5,-9),(18.2,-5),(20,-4),(23.6,-4.5),(24,-6.7),(27,-9),(27,-10.7),(20,-10.7)],-28:[(17,-7.5),(17.5,-4),(20,-4.4),(24,-5.4),(26.5,-8),(20,-9.7)],-29:[(15.5,-6),(16,-3),(19,-3.5),(20.5,-5),(24,-6),(27.5,-6.3),(27.5,-7.5),(21,-8.5)],-30:[(18,-4.5),(22,-6),(26,-5.7),(26,-7.5),(18,-7.5)]})
# marginea de jos a talamusului (sub ea: tegment, camp subtalamic)
TB={-8:[(0,-2.3),(30,-2.3)],-15:[(0,-2.3),(30,-2.3)],-17:[(5,-2.3),(10,-2),(12,-.8),(16,.5),(20,2)],-19:[(5,-3),(10,-4),(12.5,-4),(15,-2),(17.5,-.2),(20,1)],-20:[(5,-2.7),(10,-4),(13,-4.6),(16,-4),(19,-3.5)],-21:[(8,-4.2),(12,-5.2),(16,-4.6),(20,-4)],-22:[(8,-4),(10,-4.3),(14,-5.4),(18,-5),(21,-4.5)],-23:[(8,-3.8),(11,-4.4),(15,-5),(19,-4.9),(22,-4.2)],-24.4:[(8,-3.6),(12,-4),(15,-4.2),(18,-4.4),(22,-4.4)],-25:[(9,-5),(12,-3.9),(15,-3.5),(18,-4.1),(20,-5.2),(22,-5.5)],-28:[(9,-4.6),(12,-3.6),(15,-3.3),(17,-3.6),(20,-4.6)],-39:[(9,-4.6),(12,-3.6),(15,-3.3),(17,-3.6),(20,-4.6)]}
# marginea laterala de sus a nucleului reticular (peste z 10-12) si capatul lui de sus
ES=dict(s={-5.5:[(13.6,19),(14.6,16),(15.4,14),(15.2,12)],-8:[(14.5,20),(15.5,18),(16.5,16),(17.3,14),(17.5,12)],-11:[(16.5,20),(17.5,18),(18.1,16),(18.6,14),(18.5,12)],-14:[(17.9,20.3),(18.7,18),(19.3,16),(19.7,14),(19.7,12)],-17:[(18.7,20.3),(19.7,18),(20.4,16),(20.9,14),(21.1,12)],
-20:[(18.6,20.2),(20.1,18),(21,16),(21.7,14),(22,12)],-23:[(18.8,19.2),(20.2,17.7),(21.3,16),(22.3,14),(23,12)],-26:[(18.5,18),(21,16.2),(22.4,14),(23.1,12)],-29:[(20,16),(22,14),(23.5,12)]},
d={-5.5:[(13.8,18.5),(15,16),(15.6,14),(16,12),(16.2,10)],-8:[(15.6,20),(16.2,18),(16.8,16),(17.2,14),(17.4,12),(17.3,10)],-11:[(17,20),(18,18),(18.9,16),(19.2,14),(19.1,12),(18.8,10)],-14:[(17.3,19.8),(18.9,18),(19.7,16),(19.9,14),(19.9,12),(19.7,10)],-17:[(18.2,20.3),(20.2,18),(21.1,16),(21.4,14),(21.4,12),(21.2,10)],
-20:[(19,19.6),(20.6,18),(21.8,16),(22.3,14),(22.6,12),(22.7,10)],-23:[(19.5,18.7),(21,17.5),(22,16),(22.7,14),(23.3,12),(23.6,10)],-26:[(20,17.3),(22.2,15.5),(22.8,14),(23.2,12),(24,10)],-29:[(18,14.5),(20.5,13),(22.5,11)]})
ZS=dict(s=([-27.5,-26,-23,-20,-17,-14,-11,-8,-5.5],[11,14.5,17,18.5,19,19,18.5,17,15.5]),d=([-27.5,-26,-23,-20,-17,-14,-11,-8,-5.5],[11,15,17.5,18.7,19.3,19,19,18.5,17]))
def pliu(D,y): # contur interpolat intre doua sectiuni urmarite, dupa lungimea de arc
    k=sorted(D);
    if y<=k[0]: a=b=k[0]
    elif y>=k[-1]: a=b=k[-1]
    else: b=next(q for q in k if q>=y);a=max(q for q in k if q<=y)
    def re_(P,n=200): P=np.array(P,float);u=np.r_[0,np.cumsum(np.hypot(*np.diff(P,axis=0).T))];v=np.linspace(0,u[-1],n);return np.c_[np.interp(v,u,P[:,0]),np.interp(v,u,P[:,1])]
    w=0 if a==b else (y-a)/(b-a);return re_(D[a])*(1-w)+re_(D[b])*w
def poli(P,xa,za): # poligon -> masca in planul x,z
    from PIL import Image,ImageDraw
    k=4;I=Image.new('L',(len(xa)*k,len(za)*k));q=[((x-xa[0])/(xa[1]-xa[0])*k+k/2,(z-za[0])/H*k+k/2) for x,z in P];ImageDraw.Draw(I).polygon(q,fill=255);return np.asarray(I.resize((len(xa),len(za)),Image.BOX))>127
def mic(M,s=15): return gf(M[::2,::2,::2].astype(np.float32),s)
def parte(V,U,g):
    x0,x1=(-31.,-4.) if g=='s' else (4.,31.);a=np.round((np.array([x0,-39,-26])-OU)/H).astype(int);c=np.round((np.array([x1,-5,21])-OU)/H).astype(int);r=np.asarray(U[a[2]:c[2],a[1]:c[1],a[0]:c[0]]).astype(np.float32);o=OU+a*H
    ix=[np.round((o[i]+H*np.arange(r.shape[2-i])-OA[i])/.5).astype(int) for i in range(3)];L=V[np.ix_(ix[2],ix[1],ix[0])];X=np.abs(o[0]+H*np.arange(r.shape[2]))[None,None];Y=(o[1]+H*np.arange(r.shape[1]))[None,:,None];Z=(o[2]+H*np.arange(r.shape[0]))[:,None,None];n=lambda k:ID.index(k if k=='mesencephalon' else f'{k}-{g}')
    BP,ME,ZI,RT=n('basis-pedunculi'),n('mesencephalon'),n('zona-incerta'),n('nucleus-reticularis-thalami');s=gf(r,.8);F=FIB[L];T=TAL[L]
    lo,hi=(125,175) if g=='s' else (152,190);loc=lambda M:np.repeat(np.repeat(np.repeat(mic(M*s)/np.maximum(mic(M),1e-4),2,0),2,1),2,2)[:r.shape[0],:r.shape[1],:r.shape[2]]
    mF=loc(F&(edt(F)>5)&(Z>-20)&(s<lo)&(s>80));mT=loc(T&(edt(T)>5)&(s>lo)&(s<hi));t=(s-mF)/np.maximum(mT-mF,12);print(g,'fibre/talamus la z=-5:',mF[105,60,60].round(),mT[105,60,60].round())
    MES=L==ME;xa,ya,za=X[0,0],Y[0,:,0],Z[:,0,0];IN=np.zeros(L.shape,bool);GC=np.zeros(L.shape,bool);TJ=np.zeros(L.shape,np.float32);sd2=np.zeros(L.shape,np.float32)
    for j,y in enumerate(ya):
        P=pliu(E[g],y);S_=pliu(ES[g],y);S_=S_[S_[:,1]>=S_[-1,1]];P=np.r_[S_,P[np.maximum.accumulate(P[:,1]<S_[-1,1]-3)]];A=poli(np.r_[P,[[3.,P[-1,1]-1.5]],[[3.,22.]],[[P[0,0],22.]]],xa,za);IN[:,j]=A;sd2[:,j]=np.where(A,edt(A),-edt(~A))*H;q=pliu(TB,y);q=q[np.argsort(q[:,0],kind='stable')];TJ[:,j]=np.interp(xa,q[:,0],q[:,1])[None]
        if -30.3<y<-22.7: GC[:,j]=poli(pliu(GL[g],y),xa,za)
    m=np.zeros(L.shape,np.int32);m[sd2>1.]=2;m[sd2<-1.]=1;NU=(s<(72 if g=='s' else 78));m[NU|FIX[L]]=3;e_=ggm(t,1.3);w=watershed(e_,m);IN2=gf((w==2).astype(np.float32),2.2)>.5*gf((w<3).astype(np.float32),2.2);IN2&=(w<3);fb=(w==1)&~IN2
    # numai unde urmarirea a fost facuta
    ZT=np.maximum(np.interp(Y,*ZS[g]),11.);ZO=(Y>(-33.5 if g=='s' else -31.6))&(Y<-5.4)&(Z<ZT)
    return dict(L=L,t=t.astype(np.float32),o=o,fb=fb,w=w.astype(np.uint8),IN=IN2&~NU,GC=GC,TJ=TJ,ZO=ZO,ZT=ZT,X=X,Y=Y,Z=Z,BP=BP,ME=ME,ZI=ZI,RT=RT,F=F,T=T,s=s,mF=mF,mT=mT,sd2=sd2)
def nume(P,g):
    L,X,Y,Z,IN,GC,TJ,ZO,F,T,t=(P[k] for k in('L','X','Y','Z','IN','GC','TJ','ZO','F','T','t'));n=lambda k:ID.index(k if k=='mesencephalon' else f'{k}-{g}');BP,ME,ZI,RT=P['BP'],P['ME'],P['ZI'],P['RT'];SAB=n('substantia-alba-basalis-massa-alba');CL,CMe,TT=(n(k) for k in('corpus-geniculatum-laterale','corpus-geniculatum-mediale','thalamus'))
    d=edt(IN|(P['w']==3))*H # adancimea fata de fibre
    TH=T&~et('thalamus|lamina-med|corpus-gen|area-pre|nucleus-(limit|centr|medio|parafasc|antero|reuni|retic)')[L];TI=P['t']>-.8;cel=lambda M:L[tuple(edt(~M,return_distances=False,return_indices=True))]
    gros=np.interp(Y,[-31.,-27.,-24.],[.6,.7,1.3]);sus=np.where(Z<11,1,np.clip((P['ZT']-Z)/2,0,1));band=d<=gros*sus # nucleul reticular se subtiaza spre pulvinar
    th=np.where(Y>-27.3,cel(TH&~et('nucleus-pulvinaris')[L]),cel(TH));sub,med=cel(et('mesencephalon|substantia-alba-basalis')[L]),cel(et('mesencephalon|corpus-geniculatum-mediale')[L])
    r=np.where((Z>TJ)|(Y<-29.6),th,np.where(Y<-24.4,med,sub)).astype(np.uint16);r[band&(Z<-4.5)&(Y>-24.8)&(X<21.5)]=ZI;r[band&(Z>=-4.5)&~GC&(Y>-32.5)]=RT;r[GC]=CL
    # hotarele dintre numele noi, netezite
    u=np.unique(r[IN&ZO]);b=np.full(L.shape,-1.,np.float32);q=np.zeros(L.shape,np.uint16);m=IN&ZO&TI&((Z<11)|(edt(~T)*H<=2.6*sus))
    for k in u: f=gf((m&(r==k)).astype(np.float32),1.4);c=f>b;q[c]=k;b[c]=f[c]
    r=np.where(m,q,0).astype(np.uint16)
    A=r.copy() # se aplica peste capsula, picior, 'talamus' rest si nucleul reticular vechi
    fl=np.zeros(L.shape,np.uint8);fl[m&(r==RT)&(edt(~FIB[L])*H<=1.6)]|=1 # substanta alba bazala -> reticular, numai lipita de fibre
    fl[m&GC]|=4 # orice in afara de corpul geniculat lateral
    fl[m&(X>12)]|=8 # resturile 'talamus'
    fl[(L==CL)&~TI]|=16 # corpul geniculat iesea in cisterna
    # coltul din spate al piciorului: fibre numite mezencefal sau fara nume
    tes=(P['s']>(80 if g=='s' else 88))&(t<.75);tes=edt(~(edt(tes)>=4))<=4;xm=np.interp(Z,[-22.,-10.5],[9.2,11.4]);p=(P['w']==1)&tes&(Z<-9.)&(Z>-21.5)&(Y<-19)&(Y>(-27. if g=='s' else -28.2))&(X>xm)&(X<21)&((L==ME)|(L==0));q,j=label(p|(L==BP));k=np.bincount(q.ravel(),(L==BP).ravel(),j+1)>500;k[0]=False;p&=k[q];p=(gf((p|(L==BP)|FIX[L]).astype(np.float32),1.5)>.5)&(Y<-19)&(Z<-9)&(X>xm-.6)&(P['w']==1)&(tes|(L==ME));fl[p]|=2
    # uncusul: scoarta luminoasa, despartita de peduncul printr-un sant cu lichid
    u=(t>1.)&(X>7.5)&(Y>-17)&(Y<-6)&(Z<-9)&(Z>-24);u=edt(~(edt(u)>=2.5))<=2.5;q,j=label(u);k=np.bincount(q.ravel(),UN[L].ravel(),j+1)>800;k[0]=False;B=np.where(k[q],cel(UN[L]),0).astype(np.uint16)
    return dict(A=A,fl=fl,B=B,o=P['o'])
def aplica(l,A,fl,B,g): # l = etichete (sectiune sau volum), A, fl, B = hartile in aceleasi puncte
    n=lambda k:ID.index(k if k=='mesencephalon' else f'{k}-{g}');BP,ME,RT,TT,SAB,CL=(n(k) for k in('basis-pedunculi','mesencephalon','nucleus-reticularis-thalami','thalamus','substantia-alba-basalis-massa-alba','corpus-geniculatum-laterale'));l=l.copy();v=l.copy()
    k=(A>0)&(FIB[v]|(v==RT)|(v==TT)&(fl&8>0)|(v==SAB)&(fl&1>0)|(fl&4>0)&(TAL[v]|(v==ME)|(v==0)));l[k]=A[k]
    l[(fl&16>0)&(v==CL)]=0
    k=(fl&2>0)&((v==ME)|(v==0));l[k]=BP
    k=(B>0)&((v==BP)|(v==0));l[k]=B[k];return l
if __name__=='__main__':
    V=np.load(sys.argv[1]);U=np.load(W+'ex/u200.npy',mmap_mode='r');R={}
    for g in 'sd':
        P=parte(V,U,g);M=nume(P,g);N=aplica(P['L'],M['A'],M['fl'],M['B'],g);R.update({k+'_'+g:v for k,v in M.items()});L=P['L'];z=N!=L;R['N_'+g]=N.astype(np.uint16);R['z_'+g]=z;R['IN_'+g]=P['IN'];R['ZT_'+g]=P['ZT'].ravel();np.savez('/tmp/f/mz_%s.npz'%g,**{k:P[k] for k in('L','t','o','fb','w')},N=N);u=np.unique(np.c_[L[z],N[z]],axis=0,return_counts=True);print(*[(ID[a],ID[b],round(c*.008,1)) for (a,b),c in zip(*u) if c>250],sep='\n')
    np.savez_compressed(W+'out/mezencefal_nume.npz',**R)
