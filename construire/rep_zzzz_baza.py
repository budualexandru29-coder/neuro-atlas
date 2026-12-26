# A treia corectare a nervilor, dupa ce craniul a fost potrivit pe creierul scanat: sinusul cavernos si fisura orbitala superioara, geniculatul facialului, radacinile IX/X, capetele ramase libere -> out/rep_zzzz_baza.pkl
# Pleaca de la datele publicate (ex/atlas5 = 97c2846); oasele sunt cele din out/rep_zz_craniu.pkl
import sys;_a=sys.argv[1:];sys.argv=['x']
src=open('/home/user/w/scripts/nervi2.py').read().split("exec(open(")[0].replace('ex/atlas3/','ex/atlas5/');exec(src)
NOTE={};m=lambda sd,*P:[(p[0]*(1 if sd=='s' else -1),*p[1:]) for p in P]
CR=pickle.load(open(W+'out/rep_zz_craniu.pkl','rb'));OS={i:(np.asarray(CR[k]['v'],float),A_(CR[k]['f'])) for i,k in((s['id'],(s['la'].replace(')',''),SI.get(s['s'],'m'))) for s in S if s['g']=='sk') if k in CR}
def esant(V,f,h=.5): # puncte dese pe suprafata unei plase, cu normala fetei
    t=V[f];N=un(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]));n=np.maximum(1,np.ceil(np.linalg.norm(t-np.roll(t,1,1),axis=2).max(1)/h).astype(int));o=[];m_=[]
    for k in np.unique(n): u=np.array([(a,b) for a in range(k+1) for b in range(k+1-a)])/k;q=t[n==k];o.append((q[:,None,0]+(q[:,1]-q[:,0])[:,None]*u[None,:,:1]+(q[:,2]-q[:,0])[:,None]*u[None,:,1:]).reshape(-1,3));m_.append(np.repeat(N[n==k],len(u),0))
    return np.concatenate(o),np.concatenate(m_)
_B=np.concatenate([esant(*OS[i])[0] for i in('os-temporale-s','os-temporale-d','os-sphenoidale')]);_B=_B[(_B[:,1]>1570)&(_B[:,1]<1595)&(abs(_B[:,2])<25)]
sus=lambda x,z,h=.35:(x,float(_B[(np.hypot(_B[:,0]-x,_B[:,2]-z)<.8),1].max())+h,z) # punct asezat pe fata superioara a osului
for sd in 'sd':
    i=lambda n:n+'-'+sd;M=lambda *P:m(sd,*P);p1=lambda *p:M(p)[0]
    # III, IV, V1 si VI prin peretele sinusului cavernos, intre carotida interna si lobul temporal, apoi pe sub aripa mica, prin fisura orbitala superioara
    o3=i('nervus-oculomotorius-iii')
    refa(o3,p1(9.1,1603.2,9.7),p1(14.9,1601.6,25.3),M((11.2,1602.3,14.4),(13.2,1601.3,17.6),(14.8,1600.3,20.4),(16.1,1599.4,22.6),(16.7,1598.7,24.6),(16.9,1598.2,26.6),(17.,1597.7,28.6),(17.2,1597.7,30.6),(17.6,1598.1,32.4),(18.2,1599.1,34.2),(18.7,1600.3,35.8)),capat=True,r=np.array([.8,.8,.75,.65,.55,.5]),k=12)
    refa(o3,p1(18.7,1600.8,36.4),p1(15.3,1601.5,26.1),M((18.6,1600.4,35.8)),capat=True)
    refa(i('nervus-trochlearis-iv'),p1(13.3,1601.7,2.4),p1(29.7,1606.6,57.1),M((13.,1600.4,6.8),(13.2,1599.4,10.8),(14.4,1598.9,14.4),(16.,1598.4,18.2),(17.2,1597.9,22.),(18.1,1597.6,25.4),*(((18.6,1597.8,28.6),(18.8,1598.1,31.4),(19.4,1599.2,33.8),(20.5,1601.5,36.2)) if sd=='s' else ((18.6,1598.6,28.2),(19.1,1599.8,30.6),(19.6,1601.,33.),(20.4,1602.1,35.8))),(21.3,1602.7,38.),(21.4,1604.8,40.),(20.2,1605.7,41.8),(18.2,1605.9,43.8),(16.6,1605.3,46.2),(15.6,1604.1,49.)),capat=True)
    dx=0 if sd=='s' else -.7 # lobul temporal drept vine mai aproape de sinusul cavernos
    refa(i('nervus-ophthalmicus'),p1(20.,1592.6,8.3),p1(22.3,1605.4,42.1),M((19.2+dx/2,1593.4,11.6),(18.1+dx,1594.3,15.),(17.5+dx,1595.1,19.),(17.5+dx,1595.7,23.),(17.9+dx/2,1596.1,27.),*(((18.7,1596.6,30.6),(19.7,1597.8,33.4),(20.7,1600.4,36.),(21.5,1602.3,38.)) if sd=='s' else ((18.7,1597.6,29.6),(19.6,1599.4,32.),(20.1,1600.4,33.8),(20.9,1601.3,36.),(21.6,1602.7,38.))),(22.2,1604.4,40.2)),r=np.array([.85,.8,.7,.6,.5,.45,.47]))
    refa(i('nervus-abducens-vi'),p1(9.8,1597.6,5.6),p1(16.3,1596.4,30.),M((11.8,1597.1,9.),(13.7,1596.1,12.4),(15.2,1595.1,15.6),(15.6,1594.4,19.),(15.4,1594.7,22.6),(15.5,1595.4,26.4)))
    refa(i('vena-ophthalmica-superior'),p1(20.3,1601.6,37.5),p1(15.5,1596.3,22.1),M((19.3,1601.3,35.9),(18.1,1600.8,34.9),(17.1,1599.9,34.),(16.2,1598.6,32.2),(15.8,1598.1,30.),(15.4,1597.9,28.),(15.2,1597.7,25.5),(15.3,1597.5,22.5)),capat=True)
    # vena vertebrala: capatul de sus ramane pe fata externa a craniului, sub mastoida
    refa(i('vena-vertebralis'),p1(38.,1555.8,-22.5),p1(52.4,1567.3,-39.7),M((41.,1556.6,-25.8),(44.2,1557.,-29.2),(47.8,1558.4,-32.),(50.2,1559.8,-35.),(51.6,1560.6,-38.)),capat=True)
    # VII: genunchiul (ganglionul geniculat) ramane in stanca, sub fata ei anterioara; pietrosul mare iese prin hiat si merge pe os, prin fisura sfenopietroasa, pana la gaura rupta
    f7=i('nervus-facialis-vii')
    refa(f7,p1(36.,1583.5,-5.8),p1(41.9,1584.5,-1.2),M((37.4,1583.6,-3.9),(39.4,1583.8,-2.7),(41.,1583.8,-2.1),(42.3,1583.6,-1.9)),capat=True)
    refa(f7,p1(43.6,1580.9,-7.9),p1(43.1,1584.6,-.6),M((43.6,1582.1,-5.9),(43.5,1583.,-4.2),(43.1,1583.6,-2.7),(42.4,1583.7,-1.9)),capat=True)
    scoate(f7,p1(41.2,1585.2,8.6));k=1 if sd=='s' else -1
    adauga(f7,tub([p1(42.2,1583.7,-1.8),p1(42.,1584.,-.4),p1(41.3,1584.1,1.)]+[sus(k*x,z) for x,z in((39.6,2.7),(37.6,3.6),(35.,4.2),(32.,4.4),(29.,4.6),(26.6,4.7))]+[p1(24.9,1580.2,4.6)],.24))
# IX si X la bulb: evantaiul de sus tine de trunchiul IX, radacinile de jos de trunchiul X (erau trecute invers)
for sd,l9,l10 in(('s',(1,2,4),(2,3,4,7)),('d',(5,6,7,8),(4,5,6,8))):
    a,c='nervus-glossopharyngeus-ix-'+sd,'nervus-vagus-x-'+sd;b9=[buc(a)[k] for k in l9];b10=[buc(c)[k] for k in l10];assert all(len(x[0])<300 for x in b9+b10)
    G[a]=[x for k,x in enumerate(G[a]) if k not in l9]+b10;G[c]=[x for k,x in enumerate(G[c]) if k not in l10]+b9;SCH|={a,c}
# Capete ramase libere la 1-6 mm de structura din care pleaca: punte pana la aceasta
def lega(i,P,tinta,prin=(),r=None): # capatul lui i cel mai apropiat de P continuat pana in structura tinta (sau pana la un punct)
    b=None
    for k,x in enumerate(buc(i)):
        if np.linalg.norm(x[0]-A_(P),axis=1).min()>4: continue
        t,e,C,R_=axa(x)
        for q,D in((x[0][t<=t.min()+.5].mean(0),C),(x[0][t>=t.max()-.5].mean(0),C[::-1])):
            d=np.linalg.norm(q-A_(P))
            if b is None or d<b[0]: b=(d,k,q,D,R_)
    assert b[0]<3,(i,P,b[:3]);_,_,q,C,R_=b;r0=float(np.median(R_)) if r is None else r;ax=C[min(1,len(C)-1)]
    if isinstance(tinta,str):
        B=[y for k,y in enumerate(buc(tinta)) if tinta!=i or k!=b[1]];u=A_(prin[-1]) if len(prin) else q;Z=[(y[0],y[1][(np.linalg.norm(y[0][y[1]].mean(1)-u,axis=1)<30)]) for y in B];Z=[esant(v_,f_,.6) for v_,f_ in Z if len(f_)];V=np.concatenate([z[0] for z in Z]);N_=np.concatenate([z[1] for z in Z]);d=np.linalg.norm(V-u,axis=1);j=d.argmin();Q=V[j]-N_[j]*min(r0,.5);g=float(np.linalg.norm(V[np.linalg.norm(V-q,axis=1).argmin()]-q))
    else: Q=A_(tinta,float);g=float(np.linalg.norm(Q-q))
    pts=[ax]+([q] if np.linalg.norm(ax-q)>.6 else [])+[A_(p_,float) for p_ in prin]+[Q];adauga(i,tub(pts,r0,k=10,pas=.8));print(f'  {i} legat de {tinta if isinstance(tinta,str) else "punct"}: gol {g:.1f} mm')
for sd in 'sd':
    i=lambda n:n+'-'+sd;M=lambda *P:m(sd,*P);p1=lambda *p:M(p)[0]
    # n. cutanat femural lateral: din ramurile ventrale L2 si L3
    lf=i('nervus-cutaneus-femoris-lateralis');q=p1(50.8,1079.2,-15.2)
    adauga(lf,tub([p1(55.5,1076.8,-12.7),q]+M((44.5,1078.4,-17.6),(37.,1075.,-20.2),(29.5,1070.6,-21.9),(22.5,1067.2,-23.3)),.45))
    adauga(lf,tub([p1(55.5,1076.8,-12.7),q]+M((47.6,1073.6,-15.2),(44.,1062.,-15.2),(39.,1049.,-16.2),(33.,1038.4,-17.8),(27.5,1034.1,-18.6)),.4))
    # radacina S5, de la coada de cal la ganglion
    adauga('cauda-equina',tub(M((4.4,886.2,-84.2),(3.,890.,-84.),(1.7,896.,-83.),(1.2,903.6,-81.4)),.32,k=8))
    sf=i('nervus-saphenus')
    lega(i('ramus-infrapatellaris-nervi-sapheni'),p1(36.6,421.1,-37.8),sf)
    lega(i('rami-cutanei-mediales-cruris-nervi-sapheni'),p1(51.4,372.5,-28.6),sf)
    pm=i('nervus-pectoralis-medialis');lega(pm,p1(81.4,1390.,15.),p1(84.6,1389.8,18.2),prin=M((82.4,1390.6,16.2),))
    lega(i('nervus-pectoralis-lateralis'),p1(130.5,1320.8,73.5),i('nervus-pectoralis-lateralis'))
    med=i('nervus-medianus');mm=i('rami-musculares-nervi-mediani')
    for q in((222.1,1034.5,-12.7),(220.7,1019.8,-8.5),(224.4,1048.9,-14.7)): lega(mm,p1(*q),med)
    lega(i('nervus-interosseus-anterior-antebrachii'),p1(214.5,1094.1,-12.8),med);lega(i('ramus-palmaris-nervi-mediani'),p1(240.6,939.,11.9),med)
    lega(i('rami-musculares-nervi-radialis'),p1(243.2,1139.2,-19.5),i('nervus-radialis'));mu=i('rami-musculares-nervi-ulnaris');lega(mu,p1(189.3,1048.2,-35.8),mu)
    lega(i('nervus-thoracicus-longus'),p1(23.1,1470.3,-16.7),i('radices-plexus-brachialis'));lega(i('nervus-subscapularis-superior'),p1(111.2,1389.8,-25.5),i('fasciculus-posterior-plexus-brachialis'))
    lega(i('radices-plexus-brachialis'),p1(53.8,1441.,-25.9),i('truncus-medius-plexus-brachialis'));lega(i('truncus-inferior-plexus-brachialis'),p1(54.3,1435.9,-13.2),i('radices-plexus-brachialis'))
    for n,q in(('nervus-axillaris',(156.3,1353.5,-32.8)),('nervus-cutaneus-antebrachii-medialis',(148.1,1345.1,-4.)),('nervus-facialis-vii',(32.2,1536.2,77.)),('nervus-accessorius-xi',(35.1,1510.5,-19.1))): lega(i(n),p1(*q),i(n))
    # ramurile comunicante cenusii ale simpaticului cervical, pana la nervul spinal
    ns=i('nervi-sympathici');pc=i('plexus-cervicalis-rami-ventrales');rb=i('radices-plexus-brachialis')
    for q,t_,*vv in(((25.5,1508.2,-8.8),pc),((26.1,1533.9,-23.2),pc),((26.2,1521.9,-11.3),pc),((19.9,1432.5,-27.9),rb),((20.4,1442.6,-21.8),rb,((20.8,1444.,-24.),)),((29.7,1462.2,-15.9),rb),((23.3,1469.2,-10.),rb)): lega(ns,p1(*q),t_,prin=M(*vv[0]) if vv else ())
    # artere
    lega(i('rami-orbitofrontales-arteriae-cerebri-anterioris'),p1(3.4,1606.4,31.4),i('arteria-cerebri-anterior-pars-precommunicalis'))
    cc=i('arteria-carotis-communis-'+('sinistra' if sd=='s' else 'dextra'));lega(cc,p1(34.,1487.5,-2.),i('arteria-carotis-interna'));lega(i('arteria-carotis-interna'),p1(32.,1527.6,1.9),i('arteria-carotis-interna'));lega(i('arteria-vertebralis'),p1(41.5,1419.7,.7),i('arteria-subclavia-'+('sinistra' if sd=='s' else 'dextra')))
    for q in ((18.5,1607.5,21.5),(22.6,1607.6,21.8),(25.5,1608.1,21.4)) if sd=='s' else ((24.7,1608.1,24.3),(21.7,1607.7,24.5)): lega(i('rami-striati-laterales-distales'),p1(*q),i('arteria-cerebri-media-pars-sphenoidalis'))
lega('arteria-carotis-communis-sinistra-s',(13.5,1378.3,1.6),'arcus-aortae');lega('arteria-subclavia-sinistra-s',(15.9,1379.6,-7.8),'arcus-aortae');lega('truncus-brachiocephalicus',(21.7,1376.9,16.6),'arcus-aortae')
for q in((35.4,1170.8,0.),(52.5,1204.7,-14.)): lega('nervus-vagus-x-d',q,'nervus-vagus-x-d')
# Atingeri mici cu osul mutat: portiunea atinsa este impinsa pana la fata osului, iar deplasarea se stinge treptat in lungul structurii
from scipy.spatial import cKDTree as KD
_K={}
def _os(o):
    if o not in _K: P,N=esant(*OS[o],h=.4);_K[o]=(P,N,KD(P))
    return _K[o]
def intra(q,V,f): # punctele din interiorul plasei: paritatea intersectiilor cu o semidreapta in sus
    q=q+np.array([1.3e-4,2.1e-4,1.7e-4]);t=V[f];lo,hi=q.min(0)-.1,q.max(0)+.1;t=t[(t[:,:,0].min(1)<hi[0])&(t[:,:,0].max(1)>lo[0])&(t[:,:,2].min(1)<hi[2])&(t[:,:,2].max(1)>lo[2])&(t[:,:,1].max(1)>lo[1])];A=t[:,0];E1=t[:,1]-A;E2=t[:,2]-A;D=E1[:,0]*E2[:,2]-E1[:,2]*E2[:,0];D=np.where(abs(D)<1e-12,np.inf,D);r=np.zeros(len(q),bool)
    for a in range(0,len(q),400):
        d=q[a:a+400,None]-A[None];u=(d[...,0]*E2[:,2]-d[...,2]*E2[:,0])/D;v=(E1[:,0]*d[...,2]-E1[:,2]*d[...,0])/D;r[a:a+400]=((u>=0)&(v>=0)&(u+v<=1)&(d[...,1]<u*E1[:,1]+v*E2[:,1])).sum(1)%2==1
    return r
def intins(P,D,s): # deplasarea cea mai mare din jur, stinsa cu distanta, apoi netezita
    m=np.linalg.norm(D,axis=1);j=np.flatnonzero(m>1e-6)
    if not len(j): return D*0
    d=np.linalg.norm(P[:,None]-P[j][None],axis=2);w=m[j]*np.exp(-(np.maximum(d-1,0)/s)**2);k=w.argmax(1);E=D[j][k]*(w[np.arange(len(P)),k]/m[j][k])[:,None];g=np.exp(-(np.linalg.norm(P[:,None]-P[None],axis=2)/(.45*s))**2);return g@E/g.sum(1)[:,None]
def impinge(n,o,c,raza,marg=.3,s=3.,pasi=6): # n scoasa din osul o in jurul punctului c
    B=buc(n);Q,N,K=_os(o);mx=0
    for a,(P,f,_) in enumerate(B):
        P=P.copy();z=np.linalg.norm(P-A_(c),axis=1)<raza+3*s
        if not (np.linalg.norm(P-A_(c),axis=1)<raza).any(): continue
        ok=False
        for _p in range(pasi):
            q=P[z];d,j=K.query(q);b=intra(q,*OS[o]);x=np.where(b,d+marg,np.maximum(marg-d,0))*(np.linalg.norm(q-A_(c),axis=1)<raza)
            if x.max()<.05: break
            v=un(np.where(b[:,None],Q[j]-q,q-Q[j]));v=np.where((d<.08)[:,None],N[j],v);E=intins(q,v*x[:,None],s);P[z]=q+E;ok=True
        if ok: mx=max(mx,np.linalg.norm(P-B[a][0],axis=1).max());B[a]=(P,f,normale(P,f));SCH.add(n)
    print(f'  {n} scos din {o}: {mx:.1f} mm')
for n,o,c,rz in(('ramus-meningeus-nervi-maxillaris-s','os-temporale-s',(64,1590,0),24),('ramus-meningeus-nervi-maxillaris-d','os-temporale-d',(-64,1590,0),24),('nervus-facialis-vii-s','os-zygomaticum-s',(52.5,1602,62.5),8),('nervus-facialis-vii-d','os-zygomaticum-d',(-52.5,1602,62.5),8),('nervus-facialis-vii-s','os-frontale',(51.5,1608,65),11),('nervus-facialis-vii-d','os-frontale',(-51.5,1608,65),11),
  ('nervus-ophthalmicus-s','os-frontale',(25,1615,82),8),('nervus-ophthalmicus-d','os-frontale',(-25,1615,82),8),('vena-ophthalmica-superior-s','os-frontale',(15,1611,79),7),('vena-ophthalmica-superior-d','os-frontale',(-15,1611,79),7),('nervus-occipitalis-minor-s','os-parietale-s',(70.5,1597,-44),10),('nervus-occipitalis-minor-d','os-parietale-d',(-70.5,1597,-44),10),('nervus-occipitalis-minor-s','os-temporale-s',(70.5,1595,-44),12),('nervus-occipitalis-minor-d','os-temporale-d',(-70.5,1595,-44),12),
  ('arteria-frontobasalis-lateralis-d','os-sphenoidale',(-52,1618,44),6),('arteria-parietalis-posterior-d','os-parietale-d',(-65,1637,-51),9),('arteria-parietalis-posterior-d','os-parietale-d',(-57,1647,-63),6),('arteria-inferior-posterior-cerebelli-s','os-occipitale',(20,1560,-33),7),('arteria-inferior-posterior-cerebelli-d','os-occipitale',(-20,1560,-33),7),('rami-orbitofrontales-arteriae-cerebri-anterioris-d','os-sphenoidale',(-3,1605,33),4),
  ('vena-vertebralis-s','os-occipitale',(41,1557,-27),9),('vena-vertebralis-d','os-occipitale',(-41,1557,-27),9),('vena-vertebralis-s','os-temporale-s',(50,1560,-34),9),('vena-vertebralis-d','os-temporale-d',(-50,1560,-34),9),
  *((n,'os-sphenoidale',(18,1602,34),7) for n in('musculus-levator-palpebrae-superioris-s','musculus-rectus-superior-s','anulus-tendineus-communis-s'))): impinge(n,o,c,rz,**(dict(marg=.05,s=2.) if n[:2] in('mu','an') else {}))
# Labirintul ramane sub fata superioara a stancii (eminenta arcuata)
for sd in 'sd':
    q,_,_=_os('os-temporale-'+sd);q=q[(q[:,1]>1575)&(q[:,1]<1596)&(abs(q[:,2])<25)];tr=KD(q[:,[0,2]])
    for n in('vestibulum-et-canales-semicirculares-'+sd,'cochlea-'+sd):
        mx=0
        for a,(P,f,_) in enumerate(buc(n)):
            P=P.copy()
            for _p in range(5):
                h=np.array([q[j,1].max() for j in tr.query_ball_point(P[:,[0,2]],.8)]);x=np.maximum(P[:,1]+.35-h,0)
                if x.max()<.05: break
                P=P+intins(P,-x[:,None]*np.array([0,1.,0]),2.5)
            mx=max(mx,np.linalg.norm(P-G[n][a][0],axis=1).max());G[n][a]=(P,f,normale(P,f));SCH.add(n)
        print(f'  {n}: coborat cu {mx:.1f} mm')
R={}
def gata():
    for i in sorted(SCH):
        B=G[i];o=np.cumsum([0]+[len(b[0]) for b in B]);R[I[i]['la'].replace(')',''),SI.get(I[i]['s'],'m')]=dict(v=np.concatenate([b[0] for b in B]),f=np.concatenate([b[1]+a for b,a in zip(B,o)]),n=np.concatenate([b[2] for b in B]),**NOTE.get(i[:-2] if i[-2:] in('-s','-d') else i,{}))
    pickle.dump(R,open(W+'out/rep_zzzz_baza.pkl','wb'));print('schimbate',len(R))
if __name__=='__main__': gata()
