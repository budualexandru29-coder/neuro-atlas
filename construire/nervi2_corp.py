# ---- raze prin plase: pentru simpaticul lombar si sacral si pentru ramurile de pe fata mediala a tibiei
_T={}
def raza(ids,o,d,ultim=True): # distanta de-a lungul lui d pana la (ultima) suprafata intalnita
    b=None;o,d=A_(o,float),un(A_(d,float))
    for i in ids:
        if i not in _T: P,f=ia(I[i])[:2];P=A_(P,float);f=A_(f);_T[i]=(P[f[:,0]],P[f[:,1]]-P[f[:,0]],P[f[:,2]]-P[f[:,0]])
        a,e1,e2=_T[i];h=np.cross(d,e2);q=(e1*h).sum(1);ok=np.abs(q)>1e-12;q=np.where(ok,q,1);s=o-a;u=(s*h).sum(1)/q;g=np.cross(s,e1);v=(g@d)/q;t=(e2*g).sum(1)/q;k=ok&(u>=-1e-6)&(v>=-1e-6)&(u+v<=1+1e-6)&(t>0)
        if k.any(): x=t[k].max() if ultim else t[k].min();b=x if b is None else (max if ultim else min)(b,x)
    return b
COL=[s['id'] for s in S if s['id'].startswith(('vertebra-lumb','vertebra-thoracica-t10','vertebra-thoracica-t11','vertebra-thoracica-t12','discus-intervertebralis-t10','discus-intervertebralis-t11','discus-intervertebralis-t12','discus-intervertebralis-l','os-sacrum','os-coccyg'))]
OB=[s['id'] for s in S if re.match('(vertebra-(cerv|thoracica-t[12]$)|atlas|axis|discus-intervertebralis-(c|t1-)|arteria-vertebralis-s|costae)',s['id'])]
def masca(ids,x0,x1,y0,y1,z0,z1,h=.5): # masca plaselor pe o retea (partea stanga; oasele sunt simetrice)
    from taieturi import taietura
    ys=np.arange(y0,y1,1.);m=np.zeros((len(ys),int((z1-z0)/h),int((x1-x0)/h)),bool)
    for i in ids:
        P,f=ia(I[i])[:2];P=A_(P,float);f=A_(f)
        for k,y in enumerate(ys):
            if P[:,1].min()<y<P[:,1].max(): q=taietura(P[:,[0,2,1]],f,2,0,1,y+.013,m.shape[2],m.shape[1],x0,z0,h);m[k]|=False if q is None else q>0
    return m,lambda p:m[np.clip(((np.abs(p[...,1]-0)-y0)/1.).astype(int),0,m.shape[0]-1),np.clip(((p[...,2]-z0)/h).astype(int),0,m.shape[1]-1),np.clip(((np.abs(p[...,0])-x0)/h).astype(int),0,m.shape[2]-1)]
MO=masca(OB,2,50,1412,1548,-50,12)[1]
def taie(i,A,B): refa(i,A,B,[],capat=True) # (doar taie capatul)
for sd in 'sd':
    i=lambda n:n+'-'+sd;M=lambda *P:m(sd,*P);p1=lambda *p:M(p)[0];x=i('nervus-vagus-x');g=i('nervus-glossopharyngeus-ix')
    # ---- teaca vasculara a gatului: vena jugulara interna lateral de carotide (in modelul de referinta era in fata si medial de ele)
    refa(i('vena-jugularis-interna'),p1(35.4,1554.5,-4.6),p1(29.2,1424,17.4),M((34.6,1549,-3.8),(35.8,1540,-2.6),(37.6,1530,-2.2),(39.4,1520,-1.4),(41.2,1510,.8),(41.2,1500,2.6),(39.4,1490,4.2),(36.8,1480,6.2),(34.2,1470,8.6),(32.6,1460,11.4),(31.6,1450,14.),(30.6,1438,16.4)),r=np.array([2.8,2.8,3.,3.3,3.6,3.8,4.,4.,4.]),k=14)
    # IX: intre carotida interna si vena jugulara, apoi intre carotide spre limba; ramura sinusului carotic se opreste la bifurcatie
    refa(g,p1(32.3,1557,-6.7),p1(39.4,1431,-14.7),M((31.7,1550,-1.3),(32.7,1541,-.5),(34.1,1531,-.3),(35.7,1521,-1.6),(36.3,1511,-2.4),(35.9,1501,-3.2),(34.9,1492.5,-4.1)),capat=True)
    refa(g,p1(25.4,1498,24.),p1(35.6,1518,-3.9),M((28.2,1507.5,18.),(30.8,1515.,12.8),(33.4,1521.5,8.4),(34.8,1527,4.6),(34.7,1531,1.4),(34.1,1532,-.3)),capat=True)
    # XII: din canal pe dinapoia vagului, intre vena jugulara si carotida interna, apoi lateral de carotide si inainte spre limba
    h=i('nervus-hypoglossus-xii');refa(h,p1(10.9,1568,-19.2),p1(18.1,1519,38.2),M((12.6,1565.2,-19.3),(15.8,1563.2,-17.3),(18.,1563.3,-15.3),(20.2,1563.2,-12.8),(22.8,1561.8,-10.6),(26.2,1557.8,-9.8),(29.4,1550.6,-7.4),(31.8,1541,-5.4),(33.8,1531,-4.6),(35.6,1521,-4.8),(37.,1513.4,-1.6),(37.6,1508.4,4.),(36.4,1507,10.),(32.6,1508.6,17.6),(27.6,1512.4,26.),(22.4,1516.4,33.)));k,_=gaseste(h,p1(23.8,1529,28.4));b=G[h].pop(k)
    # XI: lateral si inapoia venei jugulare, in fata procesului transvers al atlasului; ramura externa pleaca din el
    a=i('nervus-accessorius-xi');refa(a,p1(34.3,1561,-9.2),p1(37.2,1508,-9.9),M((36.6,1557.6,-9.4),(38.6,1551,-7.2),(39.9,1543,-6.4),(41.,1534,-6.6),(41.2,1524,-7.2),(39.8,1515.6,-8.8)))
    refa(a,p1(34.8,1516,-14.8),p1(36.4,1531,-4.1),M((36.2,1520.6,-11.8),(38.8,1525,-8.6),(41.,1529,-6.9)),capat=True)
    k,q=gaseste(a,p1(36.4,1531,-4.2));buc(a);G[a]=[b for b in G[a] if not(len(b[0])<140 and np.linalg.norm(b[0].mean(0)-A_(p1(36.4,1530.5,-4.3)))<2.5)]
    scoate(x,p1(25.8,1464,3.1)) # ramura fara capat, prin carotida comuna
    if sd=='s': # vagul stang: intre carotida si jugulara, apoi intre carotida comuna si subclavia stanga, pe fata laterala a arcului aortei, inapoia hilului, pe fata din fata a esofagului
        VG=[(25.9,1537,.2),(28.4,1529,-2.),(31.4,1520,-3.6),(33.,1510,-4.6),(33.2,1500,-5.6),(31.2,1490,-5.4),(29.4,1480,-5.),(27.,1470,-4.8),(25.,1460,-3.8),(23.8,1449,-3.),(23.9,1436,-2.),(25.,1424,1.),(27.,1413,5.),(29.6,1405.5,6.2),(33.4,1399.6,3.2),(35.4,1391.6,-3.),(35.6,1383,-9.5),(34.6,1374,-16.5),(33.2,1365,-23.),(31.4,1354,-27.2),(26.4,1344.5,-26.4),(18.8,1334.5,-25.2),(12.4,1327.,-23.6)]
        refa(x,(25.4,1544,.4),(10.3,1349,-21.2),VG[:-4],capat=True,r=.62);refa(x,(8.6,1320,-23.1),(10.6,1346,-21.5),VG[::-1][:5],capat=True,r=.62)
        rl=[(35.,1377,-14.),(33.,1369.4,-12.6),(27.,1366.4,-10.6),(19.,1366.6,-10.6),(12.,1366.4,-15.),(8.2,1371,-18.),(6.8,1382,-16.4),(6.6,1392,-13.4),(7.2,1402,-10.4),(8.8,1414,-6.8),(10.6,1426,-3.4),(11.,1440,-1.2),(11.2,1452,-.4),(11.4,1461,-.4),(11.2,1467,.4)]
        nota='Pleacă din vagul stâng, trece pe sub arcul aortei, lateral de ligamentul arterial, și urcă în șanțul dintre trahee și esofag până la laringe, unde inervează toți mușchii intrinseci, afară de cricotiroidian. Drumul lung prin torace îl expune: o tumoră de hil sau un anevrism de aortă poate da răgușeală.'
    else: # vagul drept: in fata subclaviei, pe langa trahee, inapoia bronhiei principale drepte, pe fata din spate a esofagului (trunchiul vagal posterior)
        VG=[(-25.9,1537,.2),(-28.4,1529,-2.),(-31.4,1520,-3.6),(-33.,1510,-4.6),(-33.2,1500,-5.6),(-31.2,1490,-5.4),(-29.4,1480,-5.),(-27.6,1470,-4.4),(-27.2,1460,-1.6),(-26.4,1449,2.4),(-25.4,1438,6.4),(-23.6,1427,10.),(-23.6,1417,13.8),(-23.4,1406,10.6),(-19.8,1392,1.6),(-19.4,1379,-3.6),(-20.6,1367,-9.),(-21.4,1356,-16.),(-19.4,1346,-22.6),(-14.6,1337,-28.),(-9.4,1328,-31.),(-9.2,1318,-31.2),(-8.6,1306,-30.2),(-7.2,1293,-28.2),(-5.4,1280,-25.6),(-2.2,1268,-24.),(-2.2,1255,-18.),(-1.2,1242,-12.2),(1.6,1230,-6.9),(6.4,1219,-.8),(12.4,1210.5,4.),(18.,1207,5.),(24.,1208.6,3.8),(29.,1211.6,2.4)]
        refa(x,(-25.4,1544,.4),(32.4,1221,5.),VG,r=.62)
        rl=[(-23.4,1407,10.8),(-22.4,1405.8,6.4),(-20.6,1407.2,2.),(-17.4,1412.,-1.2),(-14.2,1422,-2.6),(-12.,1436,-1.6),(-11.4,1450,-.6),(-11.4,1461,-.4),(-11.2,1467,.4)]
        nota='Pleacă din vagul drept, înconjoară artera subclavie dreaptă și urcă în șanțul dintre trahee și esofag până la laringe. Este mai scurt decât cel stâng. Inervează mușchii intrinseci ai laringelui, afară de cricotiroidian.'
    b=np.concatenate([q[0] for q in G[x]]);d=np.linalg.norm(b-A_(rl[0]),axis=1);q=b[d<d.min()+1.3].mean(0);print(sd,'laringeul pleaca la',d.min().round(1),'mm de vag');rl=[tuple(q)]+rl[(0 if d.min()>3 else 1):]
    nou('Nervus laryngeus recurrens','Nerv laringeu recurent','nc',sd,[tub(rl,.5,.42)],nota)
    # ---- simpaticul: trei ganglioni cervicali, patru lombari, patru sacrali si ganglionul impar
    t=i('truncus-sympathicus');gt=i('ganglia-trunci-sympathici');ns=i('nervi-sympathici');buc(gt);buc(ns);gs=[b[0].mean(0) for b in buc(i('ganglia-spinalia'))];GS=lambda y:min(gs,key=lambda c:abs(c[1]-y))
    G[gt]=[b for b in G[gt] if 1160<b[0][:,1].mean()<1420];G[ns]=[b for b in G[ns] if b[0][:,1].mean()<1420];G[gt]=[(b[0]+A_([1.9*(1 if sd=='s' else -1),0,.6]) if abs(b[0][:,1].mean()-1396.5)<2 else b[0],*b[1:]) for b in G[gt]]
    cz=M((26.6,1537,-5.),(26.4,1524,-5.2),(25.6,1511,-5.2),(24.6,1500,-5.4),(23.6,1489,-5.6),(22.6,1478,-5.4),(21.8,1467,-5.6),(21.,1455,-8.4),(20.4,1445,-12.6),(20.2,1437,-16.6),(18.6,1428,-19.8),(15.6,1420,-22.4))
    refa(t,p1(13.4,1412,-25.),p1(7.4,1503,4.3),cz[::-1],capat=True,r=.62)
    gg=[(cz[1],(12.5,2.5),(0,1,0)),(cz[6],(3.6,2.),(0,1,0)),(p1(20.2,1437,-16.8),(6.2,2.9),(-.1*(1 if sd=='s' else -1),1,.45))]
    lom=[];sg=1 if sd=='s' else -1
    for y,gr in((1167,-62),(1158,-44),(1149,-26),(1140,-8),(1129,10),(1117,26),(1102,36),(1085,38),(1067,38),(1048,38),(1030,38),(1012,38),(994,38),(976,38)):
        o=(0,y,-22. if y>1150 else -14. if y>1135 else -8. if y>1000 else -12);a=np.radians(gr);w=(sg*np.cos(a),0,np.sin(a));lom.append(tuple(A_(o)+A_(w)*(max(raza(COL,A_(o)+[0,q,0],w) or 0 for q in(-8,-4,0,4,8))+(2.6 if y<1130 else 3.2))))
    sac=[]
    for y,xx in((956,19),(938,17),(922,15.5),(906,13.5),(892,11),(878,7),(866,3)): r_=[raza(COL,(sg*(xx+u),y+q,40.),(0,0,-1),False) for u in(-3,0,3) for q in(-6,-3,0,3,6)];r_=[q for q in r_ if q];sac.append((sg*xx,y,40.-min(r_)+1.2) if r_ else (sg*xx,y,sac[-1][2]-5))
    zi=40.-min(raza(COL,(.3,y,40.),(0,0,-1),False) or 200 for y in(852,856,860,864))+2.2;L_=lom+sac+[(sg*.8,857,zi)];refa(t,p1(21.3,1176,-46.5),p1(24.2,1134,-48.),L_,capat=True,r=.6)
    for y in(1144,1117,1085,1048,1012): c=min(L_,key=lambda q:abs(q[1]-y));gg.append((c,(4.2,1.8),(0,1,0)))
    for c in sac[1:5]: gg.append((c,(2.8,1.6),(0,1,-.5)))
    if sd=='s': gg.append(((0,856.5,zi),(2.,1.6),(1,0,0)))
    adauga(gt,*[bila(c,r_,a) for c,r_,a in gg])
    R_=[(gg[0][0],GS(1518),8),(gg[0][0],GS(1504),-8),(gg[0][0],GS(1530),12),(gg[1][0],GS(1473),2),(gg[1][0],GS(1458),-2),(gg[2][0],GS(1448),4),(gg[2][0],GS(1434),-3)]
    for c,q,dy in R_:
        c=A_(c)+[0,dy,0];best=None
        u=np.linspace(0,1,24)[:,None]
        for dx in(6,8,10,12,14):
            for y_ in(-6,-4,-2,0,2,4):
                for dz in(-1,1,3,5,7):
                    e_=q+A_([sg*dx,y_,dz])
                    for lat in(0,3.,6.,9.):
                        for zf in(-2,1,4):
                            mi=(c+e_)/2+[sg*lat,0,zf];w=MO((1-u)**2*c+2*u*(1-u)*(2*mi-(c+e_)/2)+u*u*e_).sum()+.03*np.linalg.norm(e_-c)+.05*(lat+abs(zf))
                            if best is None or w<best[0]: best=(w,[c,mi,e_])
        adauga(ns,tub(best[1],.34,k=8));print('ramura',sd,q.round(),'puncte in os',round(best[0],1)) if best[0]>1.5 else None
    # ---- ganglionii spinali L3-S5, la iesirea radacinilor din canal
    GL=M((16.2,1036,-18.7),(20.,1007.6,-26.),(24.2,977.6,-34.),(18.6,944.6,-54.6),(11.8,930.4,-69.),(11.4,908.6,-79.6),(12.8,890.4,-81.6),(5.2,885.4,-84.2));ax_=[(1,-.3,.1),(1,-.5,-.1),(1,-.4,.1),(1,-.2,-.3),(1,-.5,-.4),(1,-.5,-.1),(1,-.3,.1),(.6,-.8,0)]
    adauga(i('ganglia-spinalia'),*[bila(c,(3.2-.35*max(0,k-3)*.6,2.1-.2*max(0,k-3)),(a[0]*sg,a[1],a[2])) for k,(c,a) in enumerate(zip(GL,ax_))])
    for c,q in zip([min(L_,key=lambda q:abs(q[1]-y)) for y in(1112,1080,1046,1012)],(GS(1101),GS(1068),A_(GL[0]),A_(GL[1]))): # ramurile comunicante lombare ocolesc corpul vertebral
        yy=(c[1]+q[1])/2;o=(0,yy,-8.);w=(sg,0,-.12);l=A_(o)+un(A_(w,float))*(raza([k for k in COL if 'discus' in k or 'lumb' in k],o,w) and 27.);adauga(ns,tub([c,(sg*26.,yy,-7.),A_(q)+[sg*5.,-2,1.5]],.34,k=8))
    # ---- plexul lombar, cu un nivel mai jos: iliohipogastricul L1, genitofemuralul L1-L2, femuralul si obturatorul L2-L4
    ih=i('nervus-iliohypogastricus');scoate(ih,p1(29.7,1109,-31.5));fe=i('nervus-femoralis')
    refa(ih,p1(52.,1103,-33.4),p1(14.1,1132,-38.5),M((41.,1100.4,-31.4),(30.,1097.6,-28.),(21.8,1097.4,-26.8),(12.3,1101,-29.)),capat=True)
    ii=i('nervus-ilioinguinalis');refa(ii,p1(60.8,1089,-33.7),p1(31.6,1119,-36.1),M((54.,1091.,-32.6),(44.,1094.,-30.8),(33.,1096.6,-28.6)),capat=True)
    gf=i('nervus-genitofemoralis');refa(gf,p1(31.9,1085,-24.8),p1(27.5,1093,-24.9),M((28.4,1091,-25.6),(25.6,1097,-27.4)),capat=True)
    refa(fe,p1(63.7,1062,-10.2),p1(12.3,1101,-29.),M((55.,1064.6,-13.6),(44.,1066.4,-17.6),(32.,1066.4,-21.4),(21.,1067.,-23.6),(14.2,1068,-24.6)),capat=True)
    refa(fe,p1(75.1,1020,-10.1),p1(14.2,1068,-24.6),M((67.,1026.6,-14.4),(56.,1031,-17.),(42.,1033,-18.4),(28.,1034.,-18.6),(16.6,1035.6,-18.6)),capat=True)
    refa(fe,p1(74.3,979,-4.1),p1(38.7,1021,-18.5),M((69.4,986,-12.),(61.,991.4,-18.),(50.,996.4,-21.),(37.,1001.,-23.4),(20.4,1007.6,-26.)),capat=True)
    ob=i('nervus-obturatorius');refa(ob,p1(55.4,1003,-15.2),p1(50.9,1078,-15.2),M((54.7,1007.4,-15.)),capat=True);refa(ob,p1(34.8,1057,-20.5),p1(29.9,1063,-21.8),M((31.4,1062.4,-21.4),(28.,1066.2,-22.2)),capat=True);adauga(ob,tub(M((31.,1003.2,-24.4),(39.,997.6,-22.6),(45.,989.,-20.),(47.8,981.,-18.6)),.8))
    # ---- safenul: ramurile mediale ale gambei sub genunchi, ramura infrapatelara intre varful rotulei si tuberozitatea tibiei; ce era in regiunea inghinala trece la ramurile cutanate anterioare ale femuralului
    sf=i('nervus-saphenus');buc(sf);TB=[i('tibia')];ys=np.arange(100.,436.,4.)
    for j,(P,f,n) in enumerate(G[sf]): # nervul trece pe langa os, nu prin el
        if P[:,1].min()>430: continue
        t,e,C,Rr=axa(G[sf][j]);dx=[]
        for c_,r_ in zip(C,Rr): q=raza(TB,(0,c_[1],c_[2]),(sg,0,0),False);dx.append(min(0,q-r_-1.-abs(c_[0])) if q and c_[1]<434 else 0)
        dx=np.array(dx);dx=g1(np.array([dx[max(0,k-2):k+3].min() for k in range(len(dx))]),1.5,mode='nearest');P=P.copy();P[:,0]+=sg*np.interp(t,e,dx);G[sf][j]=(P,f,n);SCH.add(sf);print(sd,'safen, deplasat cel mult',dx.min().round(1)) if dx.min()<-.5 else None
    rc=i('rami-cutanei-mediales-cruris-nervi-sapheni');ra=i('rami-cutanei-anteriores-nervi-femoralis');buc(rc);adauga(ra,*G[rc]);G[rc]=[]
    tb=lambda y,z,d=3.6:(sg*(raza_x(y,z)-d),y,z)
    def raza_x(y,z): r_=raza(TB,(0,y,z),(sg,0,0),False);return r_ if r_ else 78.
    j,_=gaseste(i('nervus-saphenus'),p1(50.7,376,-31.8));V_=lambda Q:pct(sf,Q)
    for A,yz in((p1(51.4,370,-28.),((352,-12),(330,-7),(306,-5),(280,-5),(256,-6))),(p1(68.4,305,-18.8),((286,-11),(262,-8),(236,-8),(210,-9),(186,-10))),(p1(72.4,240,-18.6),((222,-26),(200,-31),(178,-34),(156,-36))),(p1(71.,180,-22.4),((162,-15),(142,-12),(122,-10)))):
        adauga(rc,tub([V_(A)]+[tb(*q) for q in yz],.62,.4,k=8))
    rp=i('ramus-infrapatellaris-nervi-sapheni');buc(rp);G[rp]=[];s0=V_(p1(42.6,421,-38.4));adauga(rp,tub([s0]+M((35.4,418.,-34.),(36.4,415.4,-26.),(42.,413.4,-17.),(51.,412.,-7.4),(65.,411.2,2.2),(76.,411.2,6.8),(87.,411.6,8.6),(96.,412.2,6.6)),.6,.38,k=8))
    # ---- rusinosul: in spatele spinei ischiadice, prin gaura ischiadica mica, pe fata mediala a tuberozitatii (canalul lui Alcock)
    pu=i('nervus-pudendus');buc(pu);G[pu]=[];un_=p1(31.5,884,-60.6)
    adauga(pu,tub(M((11.7,930,-69.2),(17.,919.,-66.),(22.4,907,-61.8),(27.4,895,-60.4))+[un_],.6),tub(M((12.4,907.4,-79.3),(17.4,902.,-71.6),(24.,893.,-63.4))+[un_],.6),tub(M((13.9,889.,-81.),(19.,884.4,-72.),(25.6,882.4,-63.6))+[un_],.5),
        tub([un_]+M((37.4,876,-60.4),(41.8,867.6,-57.6),(43.,858,-53.6),(43.4,849,-46.),(43.2,840,-38.),(40.8,832,-30.),(34.4,824.6,-20.4),(23.,817.6,-10.4),(14.4,812.8,-2.4),(10.6,809.8,5.),(8.6,808.4,11.),(7.,809.4,17.),(5.6,813.,23.)),.75,.5))
    # ---- pectoralul medial si cutanatul medial al antebratului, din fasciculul medial
    pm=i('nervus-pectoralis-medialis');refa(pm,p1(80.3,1386,19.7),p1(65.8,1431,-11.5),M((85.4,1390.6,18.),(91.6,1393.6,13.4),(98.4,1395.6,5.),(102.4,1396.4,-3.),(105.,1395,-9.4)),capat=True)
    ca=i('nervus-cutaneus-antebrachii-medialis');refa(ca,p1(142.2,1352,-4.9),p1(130.2,1367,-6.9),M((136.4,1358.6,-4.2),(129.4,1367.4,-3.8),(122.,1375.6,-4.2),(115.4,1382.8,-6.2),(110.6,1388.6,-8.)),capat=True)
    # nervul III: un singur tub neted de la nucleu, prin fosa interpedunculara (iesire langa planul median) spre sinusul cavernos
    o3=i('nervus-oculomotorius-iii');refa(o3,p1(14.9,1601.7,25.),p1(2.,1609,-20.),M((13.1,1602.,20.6),(11.,1602.4,15.3),(8.9,1603.3,9.),(6.7,1604.7,2.6),(4.7,1606.,-3.),(3.3,1606.9,-7.4),(2.5,1607.3,-11.4),(2.2,1607.8,-15.4),(2.,1608.7,-19.6)),capat=True,r=np.array([.58,.8,1.,1.05,.95,.6,.45]),k=14)
    # nervul optic ajunge la marginea chiasmei
    q=[(5.55,1607.5,19.7),(-5.46,1608.7,19.)][sd=='d'];o=i('nervus-opticus-ii');refa(o,p1(11.8,1602.8,30.8),p1(3.2,1612,15.5),[tuple(A_(q)*.42+A_(p1(11.8,1602.8,30.8))*.58),q,tuple(A_(q)+[-1.6*sg,.9,-2.6])],capat=True,r=np.array([2.2,2.1,2.,1.9]),k=16)
    # artera cerebrala anterioara (A1) trece peste nervul optic
    a1=i('arteria-cerebri-anterior-pars-precommunicalis');refa(a1,p1(10.9,1606,19.8),p1(3.6,1619.6,28.8),M((10.2,1608.,21.1),(8.6,1609.6,23.3),(6.8,1611.,26.),(5.3,1613.,28.6),(4.4,1615.8,30.),(4.,1618.6,29.4)),capat=True,r=np.array([1.05,1.05,1.1]),k=14)
