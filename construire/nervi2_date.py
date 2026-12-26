# punctele, in coordonatele corpului (mm), pentru partea stanga; dreapta este oglinda, afara de vag
NOI=[];STERSE=[];NOTE={};m=lambda sd,*P:[(p[0]*(1 if sd=='s' else -1),*p[1:]) for p in P]
def nou(la,ro,g,sd,T,nota,fid='P',src='X'): o=np.cumsum([0]+[len(b[0]) for b in T]);NOI.append(dict(key=la,la=la,ro=ro,g=g,side=SI[sd],src=src,fid=fid,v=np.concatenate([b[0] for b in T]),f=np.concatenate([b[1]+a for b,a in zip(T,o)]),n=np.concatenate([b[2] for b in T]),nota=nota,ao=None))
for sd in 'sd':
    i=lambda n:n+'-'+sd;M=lambda *P:m(sd,*P);p1=lambda *p:M(p)[0]
    # VII, VIII: prin meatul acustic intern (centrul canalului: |x| 28, y 1583, z -8,5 ... |x| 35, y 1583,3, z -10)
    refa(i('nervus-facialis-vii'),p1(13.5,1586,-21.5),p1(42.6,1585,0),M((17.,1586.4,-18.3),(22.5,1585.5,-13.6),(27.,1584.6,-10.2),(31.,1584.3,-9.2),(34.2,1583.6,-9.),(36.,1582.9,-5.4),(38.2,1584.6,-2.4),(40.6,1585.3,-.8)))
    k,_=gaseste(i('nervus-vestibulocochlearis-viii'),p1(18.5,1584,-10.5));refa(i('nervus-vestibulocochlearis-viii'),p1(13,1586,-23.6),p1(18.5,1584,-10.5),M((17.5,1584.7,-18.5),(22.,1583.6,-13.6),(25.5,1583.,-11.2)),capat=True)
    for n in('nervus-vestibularis','nervus-cochlearis'): G.pop(i(n),None);buc(i(n));G[i(n)]=[]
    a=M((24.6,1583.1,-11.8),(28.,1582.9,-10.6),(32.,1582.8,-10.9),(34.8,1583.,-10.6));adauga(i('nervus-vestibularis'),tub(a+M((36.4,1582.2,-8.6),(37.8,1581.6,-7.2)),.75),tub(M((34.4,1583.,-10.7),(35.6,1584.4,-9.2),(36.6,1586.,-8.4)),.38,k=8),tub(M((34.4,1582.9,-10.7),(36.,1581.2,-9.4),(38.,1579.8,-7.6)),.38,k=8))
    adauga(i('nervus-cochlearis'),tub(M((24.6,1582.9,-11.4),(28.,1582.,-9.4),(31.6,1581.9,-9.4),(34.,1581.7,-8.4),(35.3,1581.,-5.),(36.2,1580.4,-1.6),(37.9,1580.,.7)),.6))
    # IX si X: ordinea in santul retroolivar, de sus in jos IX, X, XI; traseele din cisterna isi schimba locul, incrucisarea este sub gaura jugulara
    x,g=i('nervus-vagus-x'),i('nervus-glossopharyngeus-ix');gx=[p1(5.9,1583,-27.5),p1(12,1581,-26),p1(11.8,1581,-25.7),p1(12.9,1583,-25.3)];gg=[p1(6.9,1582,-27.5),p1(8.7,1582,-27.5),p1(7.5,1578,-26.9),p1(8,1583,-27.4),p1(9.1,1577,-26.6)]
    for q in(x,g): buc(q)
    mic=lambda q:[k for k,b in enumerate(G[q]) if len(b[0])<130 and np.abs(b[0][:,0]).max()<17 and b[0][:,1].min()>1570 and b[0][:,2].max()<-20]
    a,b=mic(x),mic(g);rx=[G[x][k] for k in a];rg=[G[g][k] for k in b];G[x]=[q for k,q in enumerate(G[x]) if k not in a]+rg;G[g]=[q for k,q in enumerate(G[g]) if k not in b]+rx;print(sd,'radacini IX/X schimbate',len(rx),len(rg))
    j,_=gaseste(x,p1(18.8,1576,-18.5));t,e,C,Rr=axa(G[x][j]);dx=C[np.linalg.norm(C-A_(p1(24.2,1572,-13.3)),axis=1).argmin():] if np.linalg.norm(C[-1]-A_(p1(3,1583,-26)))<6 else C[:np.linalg.norm(C-A_(p1(24.2,1572,-13.3)),axis=1).argmin()+1][::-1]
    j,_=gaseste(g,p1(18.7,1575,-22.8));t,e,C,Rr=axa(G[g][j]);dg=C[np.linalg.norm(C-A_(p1(25.5,1570.6,-17.4)),axis=1).argmin():] if np.linalg.norm(C[-1]-A_(p1(2.8,1580,-26.7)))<6 else C[:np.linalg.norm(C-A_(p1(25.5,1570.6,-17.4)),axis=1).argmin()+1][::-1]
    refa(g,p1(32.4,1561.,-8.1),dg[-1],M((31.6,1565.6,-8.2),(28.6,1569.6,-9.6))+list(dx[1::2]),capat=True);refa(x,p1(27.4,1559.6,-4.9),dx[-1],M((28.,1564.2,-9.8),(28.,1568.2,-14.))+list(dg[1::2]),capat=True)
    # XII prin canalul hipoglosului (|x| 18, y 1563,3, z -15,3)
    # (traseul este scris in nervi2_corp.py, pana la limba)
    # carotida interna: verticala in fata gaurii jugulare, prin canalul carotic (|x| 25, y 1576,5, z 1,8), peste marginea sfenoidului, in sinusul cavernos
    refa(i('arteria-carotis-interna'),p1(29.9,1538,2.6),p1(12.3,1600,22.8),M((30.2,1548,1.8),(30.6,1558,-.2),(31.,1566,-2.8),(31.2,1571.6,-4.5),(30.2,1575.,-3.8),(27.6,1576.4,-.9),(24.6,1576.9,2.4),(21.4,1578.2,5.4),(18.6,1581.6,6.9),(16.2,1586.4,7.8),(14.6,1590.6,11.4),(13.6,1593.8,16.2),(12.9,1597.,20.4)),r=1.62,k=14)
exec(open('/home/user/w/scripts/nervi2_corp.py').read())
