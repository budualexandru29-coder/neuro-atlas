# Structuri periferice care lipseau -> out/rep_z.pkl (cheia `noi`): plexul cervical cu nervul frenic, ansa cervicala si ramurile cutanate, trunchiul vagal anterior, arterele spinale posterioare si trunchiul celei anterioare.
# Traseele sunt puncte alese dupa reperele din acelasi model (vertebre, muschi, vase, inima, diafragma, stomac) si apoi impinse in afara lor. Coordonate: corpul, mm (x stanga, y sus, z inainte)
import sys;sys.path.insert(0,'/home/user/w/scripts')
from rep_y import *
from scipy.spatial import cKDTree
def normale(v,f): n=np.zeros_like(v);c=np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]);[np.add.at(n,f[:,i],c) for i in range(3)];n=unit(n);s=np.einsum('ij,ij->i',v[f[:,0]],np.cross(v[f[:,1]],v[f[:,2]])).sum();return n if s>0 else -n
def des(v,f): # puncte pe suprafata, si in triunghiurile mari
    a=np.linalg.norm(np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]),axis=1)/2;n=normale(v,f);k=np.repeat(np.arange(len(f)),np.clip((a/1.2).astype(int),0,60));r=np.random.default_rng(1).dirichlet([1,1,1],len(k));return np.r_[v,np.einsum('ij,ijk->ik',r,v[f[k]])],np.r_[n,unit(np.einsum('ij,ijk->ik',r,n[f[k]]))]
class Piedici:
    def __init__(s,L): q=[des(np.asarray(v,float),np.asarray(f,np.int64)) for v,f in L];s.p=np.concatenate([a[0] for a in q]);s.n=np.concatenate([a[1] for a in q]);s.t=cKDTree(s.p)
    def afara(s,P,r,it=80): # punctele din interior ies pe drumul cel mai scurt; capetele raman
        P=P.copy();P0=P.copy()
        for k in range(it):
            d,j=s.t.query(P,k=3);h=((P[:,None]-s.p[j])*s.n[j]).sum(2);h=np.where((d<9),h,9.).min(1);lip=np.clip(r+.2-h,0,.5);m=s.n[j[:,0]]*lip[:,None];m[[0,-1]]=0;P=P+m;P[1:-1]=.15*P[:-2]+.7*P[1:-1]+.15*P[2:]
        d,j=s.t.query(P,k=3);h=np.where(d<9,((P[:,None]-s.p[j])*s.n[j]).sum(2),9.).min(1);return P,h,np.linalg.norm(P-P0,axis=1).max()
def traseu(P,ds=1.): P=np.asarray(P,float);t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))];return PchipInterpolator(t,P)(np.linspace(0,t[-1],max(int(t[-1]/ds),4)+1))
og=lambda P:[(-a,b,c) for a,b,c in P]
C2,C3,C4=(31,1522,-7),(30,1511,-6),(31,1494,-6);PN=(39.5,1481,-6)
# (denumire latina, romana, culoare, nota, ramuri: traseu, raza la inceput si la capat)
GAT=[
('Plexus cervicalis, rami ventrales','Plexul cervical: ramurile ventrale C1–C4','#d9a93f','Ramurile ventrale ale nervilor C1-C4, unite prin anse, pe mușchii scalen mijlociu și ridicător al scapulei, sub sternocleidomastoidian.',[
 ([(13,1552,-26),(22,1550.5,-20),(29.5,1547,-9),(29.5,1541,.5)],1.1,1.),([(12,1530,-30),(22,1528,-25),(30,1526,-14),C2],1.4,1.3),([(15,1518,-18),(23,1515,-11),C3],1.5,1.4),([(14,1504,-16),(20,1501,-11),(26,1497,-8),C4],1.5,1.4),
 ([(29.5,1541,.5),(33,1534,-4),(33.5,1527,-7),C2],.8,.9),([C2,(34.5,1517,-7),C3],.9,1.),([C3,(35,1503,-7),C4],1.,1.),([C4,(37,1487,-8),PN],1.,1.)]),
('Nervus occipitalis minor','Nervul occipital mic','#e3c05a','Ramură cutanată din C2 și C3. Urcă pe marginea posterioară a mușchiului sternocleidomastoidian spre pielea din spatele urechii.',[
 ([(34.5,1517,-7),(38,1503,-10),(43,1501,-14),(47,1512,-17),(50,1527,-25),(55,1541,-32),(60,1556,-41),(63,1571,-51),(66,1588,-56),(67,1603,-60)],.85,.45),([(63,1571,-51),(68.5,1586,-45),(71,1599,-43)],.45,.35)]),
('Nervus auricularis magnus','Nervul auricular mare','#e7c766','Ramură cutanată din C2 și C3. Ocolește marginea posterioară a mușchiului sternocleidomastoidian și urcă pe fața lui spre pavilionul urechii și glanda parotidă.',[
 ([(34.5,1517,-7),(38.5,1499,-9),(44,1493.5,-9),(48,1499,-4),(51,1511,-2),(54.5,1526,-5),(58.5,1540,-7),(62.5,1551,-8)],1.,.7),([(62.5,1551,-8),(64,1560,0),(65,1569,8)],.55,.4),([(62.5,1551,-8),(66,1562,-15),(69,1574,-22)],.55,.4)]),
('Nervus transversus colli','Nervul transvers al gâtului','#dcb64c','Ramură cutanată din C2 și C3. Trece peste mușchiul sternocleidomastoidian și se împarte pentru pielea din fața gâtului.',[
 ([(35,1503,-7),(39.5,1488,-7),(44.5,1484,-1),(46.5,1483,8),(43,1482.5,19),(35,1484,28),(28,1486,33)],.85,.6),([(28,1486,33),(21,1495,40),(13,1501,47)],.5,.35),([(35,1484,28),(26,1472,33),(16,1458,36)],.5,.35)]),
('Nervi supraclaviculares','Nervii supraclaviculari','#cf9f38','Din C3 și C4. Coboară peste claviculă, ca ramuri medială, intermediară și laterală, pentru pielea umărului și a părții de sus a toracelui. De aici vine durerea din umăr când diafragma este iritată.',[
 ([C4,(37,1487,-8),(42,1473,-6),(47,1462,-1)],1.,.95),([(47,1462,-1),(51,1448,12),(48,1434,31),(38,1421,47),(30,1405,56),(26,1390,61)],.7,.4),([(47,1462,-1),(56,1441,8),(61,1424,28),(64,1410,40),(66,1393,47)],.7,.4),([(47,1462,-1),(62,1443,-2),(84,1429,-2),(106,1428,-14),(126,1428,-32),(143,1422,-36)],.75,.4)]),
('Ansa cervicalis','Ansa cervicală','#c08f2e','Buclă din C1-C3 pe teaca vasculară a gâtului. Rădăcina superioară însoțește o vreme nervul hipoglos. Inervează mușchii infrahioidieni.',[
 ([(28.5,1541,12),(33.5,1527,8),(37,1509,10),(36.5,1491,15),(34,1475,18),(30,1463,22)],.6,.55),([C3,(36,1503,0),(38.5,1488,9),(36.5,1473,17),(30,1463,22)],.6,.55),([(30,1463,22),(24,1453,29),(20,1444,33)],.45,.35),([(30,1463,22),(28,1448,24),(22,1433,28)],.45,.35)])]
DIAF=lambda x,z,D:D[(np.abs(D[:,0]-x)<6)&(np.abs(D[:,2]-z)<6)][:,1].max()
def frenic(s,D):
    sus=[C4,(36.5,1483,-3),(36.5,1467,5),(38,1450,10),(40,1437,11),(38,1426,10.5),(34.5,1415,9)]
    if s=='l': # peste arcul aortei si pe ventriculul stang, in fata radacinii plamanului
        t=sus+[(32.5,1403,6),(32,1390,7),(33.5,1378,10),(39,1366,17),(46,1354,23),(53,1340,31),(60.5,1329,31),(68.5,1314,32),(76,1301,33),(82.5,1287,36),(84.7,1273,38),(85.2,1257,40)];cap=(85,DIAF(85,40,D)+1.2,41);R=[(cap[0]+a,cap[2]+b) for a,b in((9,14),(10,-14),(-2,19))]
    else: # langa vena cava superioara si atriul drept
        t=og(sus)+[(-33,1404,15),(-32,1390,20),(-32,1372,21),(-32,1352,20),(-34.5,1336,17),(-38,1319,13.5),(-41,1304,11.5),(-41,1290,12.5),(-39.5,1276,16),(-38,1266,18)];cap=(-37,DIAF(-37,18,D)+1.2,19);R=[(cap[0]+a,cap[2]+b) for a,b in((-6,17),(-17,-8),(9,12))]
    Q=[(t+[cap],1.05,.95)]
    for x,z in R: m=((cap[0]+x)/2,(cap[2]+z)/2);Q.append(([cap,(m[0],DIAF(*m,D)+.9,m[1]),(x,DIAF(x,z,D)+.7,z)],.6,.35))
    return Q
if __name__=='__main__':
    noi=[];B=baza('y') if not os.path.exists('/tmp/By.pkl') else pickle.load(open('/tmp/By.pkl','rb'));V_=Z('V');K_=Z('K');G_=Z('G');get=lambda la,s:next(r for r in B if r['la'].lower()==la.lower() and r['side']==s)
    MU={r['name']:(r['v']*10,np.asarray(r['f'])) for r in pickle.load(open(W+'out/MuscularSystem100.pkl','rb')) if r['v'] is not None and len(r['f'])>30};D=MU['Diaphragm'][0]
    os_=[(np.asarray(r['v'],float),np.asarray(r['f'])) for r in B if r['g'] in('sk','sv','so') and re.match('(Os occ|Os temp|Mandib|Clavic|Vertebrae cerv|Columna|Costae|Sternum|Os hyo)',r['la'],re.I)];print('oase',len(os_),sorted({r['la'] for r in B if r['g'] in('sv','so')}))
    vas=[V_[n][:2] for n in V_ if re.search('^right (atrium|ventricle)$|superior vena cava$|ascending aorta|aortic arch|common carotid|internal carotid|^(left|right) subclavian|brachiocephalic|internal jugular|pulmonary (trunk|artery|vein)|bifurcation of pulm',n,re.I)]
    mus=[MU[n] for n in MU if re.match('(Sternocleidomastoid|Scalenus|Levator scap|Longus c|Splenius cap)',n) and 'bursa' not in n];print('vase',len(vas),'muschi',len(mus))
    # ventriculul si atriul stang nu intra la piedici (au si pereti interiori): traseul nervului frenic stang e ales direct dupa conturul lor lateral
    P1=Piedici(os_+vas);P2=Piedici(os_+vas+mus)
    def fa(la,ro,s,c,nota,Q,P,g='pc',fis='nervi-spinali',**k):
        L=[];raport=[]
        for t,a,b in Q:
            p=traseu(t);r=np.linspace(a,b,len(p));q,h,m=P.afara(p,r) if P else (p,np.array([9.]),0);raport.append((round(float(h.min()),1),round(float(m),1)));L.append(teava(q[::2] if len(q)>8 and len(q)%2 else q,np.interp(np.linspace(0,1,len(q[::2] if len(q)>8 and len(q)%2 else q)),[0,1],[a,b]),lat=10,pas=.9))
        m=aduna(L);noi.append(dict(src='X',key='z_'+la,side=s,ro=ro,la=la,g=g,c=c,nota=nota,fid='P',ao=None,fis=fis,**{**m,**k}));print(la,s,'cel mai adanc / mutat',raport)
    for la,ro,c,nota,Q in GAT:
        for s in 'lr': fa(la,ro,s,c,nota,[(t if s=='l' else og(t),a,b) for t,a,b in Q],P2 if 'supracl' in la or 'minor' in la or 'magnus' in la or 'transversus' in la else P1)
    for s in 'lr': fa('Nervus phrenicus','Nervul frenic',s,'#f0b429','Din C3, C4 și C5, mai ales C4. Coboară pe fața anterioară a mușchiului scalen anterior, trece prin torace lipit de pericard și inervează diafragma. Leziunile măduvei deasupra nivelului C3 opresc respirația.',frenic(s,D),P1)
    # ---- trunchiul vagal anterior, continuarea nervului stang
    ST=G_['Stomach'][0];zf=lambda x,y:ST[(np.abs(ST[:,0]-x)<5)&(np.abs(ST[:,1]-y)<5)][:,2].max()+.7;pe=lambda L:[(x,y,zf(x,y)) for x,y in L]
    r=get('Nervus vagus (X','l');v,f=np.asarray(r['v'],float),np.asarray(r['f'],np.int64);c=v[f].mean(1);tai=(c[:,1]<1361)&(c[:,2]<-26.5);cap=v[f[tai&(c[:,2]>-29)]].reshape(-1,3).mean(0);print('capat vag stang',cap.round(1),tai.sum())
    tr=[tuple(cap),(11,1344,-25),(9.5,1325,-24),(7,1308,-22),(5,1292,-19),(4,1276,-14),(4,1260,-9),(4,1244,-2),(5,1228,5),(7,1213,14),(10,1201,19.5)];j=[(18,1192),(23,1180),(28,1167),(27,1153),(14,1143),(0,1139),(-12,1138)]
    L=[teava(tr,np.linspace(.75,.65,len(tr)),pas=.9)];lg=pe(j);p=traseu([tr[-1]]+lg);L.append(teava(p,np.linspace(.55,.3,len(p)),pas=.9))
    for a,q in((0,[(30,1197),(44,1202),(57,1203)]),(1,[(36,1183),(52,1183),(66,1180)]),(2,[(40,1165),(54,1161),(65,1156)]),(3,[(37,1147),(47,1141),(55,1138)]),(4,[(14,1133),(15,1124)])): p=traseu([lg[a]]+pe(q));L.append(teava(p,np.linspace(.4,.25,len(p)),pas=.9))
    p=traseu([(7,1213,14),(1,1207,23),(-7,1199,27),(-15,1190,28)]);L.append(teava(p,np.linspace(.4,.25,len(p)),pas=.9));m=aduna(L);n=len(v);nn=np.asarray(r['n'],float) if r.get('n') is not None else normale(v,f);F={('Nervus vagus (X','l'):dict(v=np.r_[v,m['v']],f=np.r_[f[~tai],m['f']+n],n=np.r_[nn,m['n']],ao=None)}
    # ---- arterele spinale, de-a lungul maduvei
    from citire import S,ia
    import scipy.sparse as sp;from scipy.sparse.csgraph import connected_components
    N=[]
    for s in S:
        if s['g']!='ms': continue
        p,f=ia(s);q=p[np.argsort(-p[:,1])];c=p.mean(0)
        for t in(.15,.5,.85):
            y=p[:,1].max()-t*np.ptp(p[:,1]);k=p[np.abs(p[:,1]-y)<max(.12*np.ptp(p[:,1]),.5)]
            if len(k)>12: N.append((y,k))
    N.sort(key=lambda a:-a[0]);A=[];PL=[];PR=[]
    for y,k in N:
        c=(k.max(0)+k.min(0))/2;d=k-c;an=lambda x,z:k[(d[:,0]*x+d[:,2]*z).argmax()];rz=np.linalg.norm;A.append((0*c[0]+c[0],y,k[np.abs(d[:,0])<np.abs(d[:,0]).max()*.35][:,2].max()+.35))
        for L_,sg in((PL,1),(PR,-1)): u=np.array([sg*.62,0,-.78]);h=(d@u).max();L_.append(tuple(c+u*(h*.97+.3)))
    A,PL,PR=[np.array(a) for a in(A,PL,PR)]
    for a in(A,PL,PR):
        for _ in range(3): a[1:-1,[0,2]]=.25*a[:-2][:,[0,2]]+.5*a[1:-1][:,[0,2]]+.25*a[2:][:,[0,2]]
    for la,ro,s,a,no in(('Arteria spinalis anterior, truncus longitudinalis','Artera spinală anterioară, trunchiul longitudinal','m',A,'Coboară pe fisura mediană anterioară, pe toată lungimea măduvei. Irigă aproximativ două treimi anterioare: coarnele anterioare și laterale, tracturile corticospinale și spinotalamice. Primește sânge din arterele radiculare, cea mai mare fiind a lui Adamkiewicz.'),('Arteria spinalis posterior','Artera spinală posterioară','l',PL,'Coboară lângă intrarea rădăcinilor posterioare. Irigă treimea posterioară a măduvei: cordoanele posterioare și coarnele posterioare.'),('Arteria spinalis posterior','Artera spinală posterioară','r',PR,'Coboară lângă intrarea rădăcinilor posterioare. Irigă treimea posterioară a măduvei: cordoanele posterioare și coarnele posterioare.')):
        a=a[np.r_[True,-np.diff(a[:,1])>.4]];t=teava(a,np.interp(a[:,1],[a[-1,1],a[0,1]],[.22,.38 if s=='m' else .28]),lat=8,pas=1.2);noi.append(dict(src='X',key='z_'+la,side=s,ro=ro,la=la,g='ar',c='#b8362f',nota=no,fid='P',ao=None,fis='vase',v=t[0],f=t[1],n=t[2]));print(la,s,a[0].round(),a[-1].round(),len(t[1]))
    F['noi']=noi;pickle.dump(F,open(W+'out/rep_z.pkl','wb'));print(len(noi),sum(len(r['f']) for r in noi))
