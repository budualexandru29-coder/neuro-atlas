# Grosimi publicate pentru nervi, artere si umflatura lombara a maduvei (a saptesprezecea verificare). Traseele raman ale formelor de dinainte; se schimba numai raza, pe directia normalei.
#   Nervi (arie medie la ecografie; media dintre studiile cu mai multe valori): Grusauskiene 2024, Diagnostics 14:1373 (125 persoane); Bae si An 2021, Medicine 100:e25812 si 2022, Medicine 101:e29842 (cate 107);
#     trunchiurile si radacinile plexului brahial: Won 2012, Muscle Nerve (PMID 23055312); axilarul: 2,9 mm2 (Yoon 2019, Muscle Nerve 60:95); frenicul: 0,54 mm2 (Bedewi 2023, PMC10378953); sciaticul: 52,7 mm2 in santul fesier (Chen 2018, PMC6029205); obturatorul: latime la disectie (Prabhu 2025, PMC12134726);
#     nervul cohlear si facialul in conductul auditiv: Özdemir si Kavak, PMC7387841. Ramurile fara cifra publicata (fasciculele plexului, plantarii, radacinile femuralului): suma ariilor se pastreaza la ramificatii.
#   Artere: carotida interna pe segmente, Baz 2021, Medicina 57:832; bazilara 3,6 - 3,2 - 3,1 mm: Rai 2013, J NeuroIntervent Surg 5:597; M1, P1, vertebrala V4: Victorino 2025, PMC12372574; vertebrala la gat: Spasojevic 2020, Folia Morphol 64377; P2: 1,75 mm.
# A optsprezecea verificare: nervii din bucati si carotida interna devin un singur tub (relant, maturat); ramificatiile se subtiaza lin (IMB); capetele se inchid rotunjit (capac); sacul dural si radacinile: sac.py.
# A nouasprezecea verificare: radacinile sciaticului ajung la ganglioni (PANA_LA_GANGLION), ramurile C3-C4 in spatele vertebralei, ramura cerebralei posterioare stangi pe fata pedunculului.
#   Maduva: umflatura.py. Ruleaza ultimul, inaintea lui pack.py: python3 grosimi.py -> out/rep_zzzzzz_zl_grosimi.pkl si site/data/maduva-sectiuni.json
import sys,json,re,pickle,numpy as np;sys.argv=['x','proba']
import os,glob
W='/home/user/w/'
from raze_nervi import sudat,normale,vecini,raze,volcap
import scipy.sparse as sp
from scipy.spatial import cKDTree as KD
from scipy.sparse.csgraph import connected_components as cc,dijkstra
REP='rep_zzzzzz_zl_grosimi';D_=lambda a:2*np.sqrt(a/np.pi) # diametrul echivalent al unei arii
def Y(*p): p=sorted(p);a=np.array(p,float);return lambda c,r,l:np.interp(c[:,1],a[:,0],a[:,1])
def k_(d): return lambda c,r,l:np.full(len(c),float(d))
def trunchi(d,a,b): # trunchiul plexului: se ingusteaza lin spre radacini (a) si spre diviziuni (b), ca la imbinare sa nu ramana un inel
    def f(c,r,l): x=np.abs(c[:,0]);u,w=x-x.min(),x.max()-x;return np.minimum(np.interp(u,[0,1.5,9],[a,a,d]),np.interp(w,[0,1.5,9],[b,b,d]))
    return f
def unde(f,g): return lambda c,r,l:np.where(g(c,r,l),f(c,r,l),np.nan) # in rest forma ramane
def obturator(c,r,l): # radacinile L2, L3 si L4 (suma ariilor da trunchiul), apoi trunchiul de 2,84 mm dupa ce s-au unit toate
    y=c[:,1];t=np.full(len(c),1.64)
    for k in np.unique(l):
        m=l==k
        if y[m].min()<870: t[m]=np.interp(y[m],[861,938,965],[2.84,2.84,1.7])
        elif y[m].max()-y[m].min()>70: t[m]=np.interp(y[m],[950,975,992],[2.3,2.3,1.64])
    return t
def oculomotor(c,r,l): # de la jumatatea cisternei pana la fisura orbitala: se subtiaza lin, fara treapta dintre cele doua bucati din sablon
    x,y,z=np.abs(c[:,0]),c[:,1],c[:,2];t=np.full(len(c),np.nan)
    for k in np.unique(l):
        m=l==k
        if m.sum()>250 and 6<z[m].min()<12: t[m]=np.interp(z[m],[8,14,22,30,36],[1.95,1.85,1.6,1.35,1.])
    return t
def femural(c,r,l):
    x=np.abs(c[:,0]);y=c[:,1];t=np.interp(y,[640,750,800,870,965,985,1017,1062],[1.2,2.,2.6,6.1,6.1,4.6,3.4,2.7]);co={k:(y[l==k].min(),y[l==k].max(),x[l==k].max()) for k in np.unique(l)}
    for k,(a,b,m) in co.items():
        if b-a<60: t[l==k]=2.7 if a>1050 else 3.4
    return t
def sciatic(c,r,l): # trunchiul: 52,7 mm2 in santul fesier (Chen 2018), 51,9 deasupra genunchiului (Bae si An 2022)
    y=c[:,1];t=np.interp(y,[539,565,860,879,893,906],[6.8,8.13,8.19,7.7,6.4,4.6]);m=np.bincount(l).argmax()
    for k in np.unique(l):
        if k!=m: t[l==k]=4.6 if y[l==k].max()>930 else 3.9
    return t # radacinile: L5 si S1 4,6 mm (RMN: 5,3 si 5,4 mm, Chaves 2018, Clin Anat 31:782; sectiuni 3 x 5,7 si 3,1 x 5,4 mm, Insights into Imaging 2021), S2 3,9 mm (2,7 x 5,7); trunchiul creste pe masura ce intra ele
def radacini(c,r,l):
    t=np.full(len(c),np.nan);x=np.abs(c[:,0]);o=[k for k in np.unique(l) if (l==k).sum()>200 and x[l==k].max()>50];o.sort(key=lambda k:-np.median(c[(l==k)&(x<20),1])) # C5 ... T1, de sus in jos
    for k,d in zip(o,(2.7,3.4,3.65,3.7,2.2)): m=l==k;t[m]=d*np.interp(x[m],[13,20],[.85,1])
    return t
def vag(c,r,l): y=c[:,1];return np.where((r>.5)&(y>1195)&(y<1562),np.interp(y,[1195,1225,1545,1562],[2*.6,1.67,1.67,1.2]),np.nan)
def axa_carotidei(P,F): # linia centrala, de la bulb pana la impartirea in cerebrala anterioara si medie; bucatile suprapuse din sablon se unesc
    n=normale(P,F);r,M=raze(P,F,n);l=cc(M,False)[1];c=P-n*r[:,None];q=np.bincount(l);a=q.argmax();y0=np.array([P[l==k][:,1].min() for k in range(len(q))]);b=y0.argmin();I=np.flatnonzero(l==a);J=np.flatnonzero(l==b)
    W_=M.tocoo();D=sp.coo_matrix((np.linalg.norm(P[W_.row]-P[W_.col],axis=1),(W_.row,W_.col)),M.shape).tocsr();s=dijkstra(D,indices=I[P[I][:,1].argmin()])[I]
    bin=lambda K,h,pas:np.array([c[K][np.abs(h-x)<pas].mean(0) for x in np.arange(h.min()+pas,h.max()-pas/2,pas) if (np.abs(h-x)<pas).any()])
    A=bin(J,P[J][:,1],2.);A=A[A[:,1]<1517];B=bin(I,s,2.);B=B[2:];sf=c[(l!=a)&(l!=b)&(P[:,1]>1590)];v=P[(l!=a)&(l!=b)&(P[:,1]>1590)].mean(0) if len(sf) else B[-1]+(B[-1]-B[-2])
    X=np.r_[A,B[:-1],[(B[-1]+v)/2,v]];t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))];from scipy.interpolate import splprep,splev
    tk,_=splprep(X.T,u=t,s=len(X)*.06);u=np.linspace(0,t[-1],int(t[-1]/1.2));return np.array(splev(u,tk)).T
def maturat(X,d,lat=20): # tub cu sectiune rotunda in jurul axei X, cu diametrul d(s), inchis rotunjit la capete
    s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))];T=np.gradient(X,s,axis=0);T/=np.linalg.norm(T,axis=1)[:,None];R=d(s,X)/2;u=np.cross(T[0],[1.,0,0]);u/=np.linalg.norm(u);V=[];fi=np.arange(lat)/lat*2*np.pi
    for k in range(len(X)):
        u=u-T[k]*(u@T[k]);u/=np.linalg.norm(u);w=np.cross(T[k],u);V.append(X[k]+R[k]*(np.cos(fi)[:,None]*u+np.sin(fi)[:,None]*w))
    V=np.concatenate(V);a=np.arange(len(X)-1)[:,None]*lat+np.arange(lat);b=np.arange(len(X)-1)[:,None]*lat+(np.arange(lat)+1)%lat;F=np.r_[np.c_[a.ravel(),b.ravel(),b.ravel()+lat],np.c_[a.ravel(),b.ravel()+lat,a.ravel()+lat]];return capac(V,F)
def capac(P,F): # fiecare capat deschis se inchide cu o bolta rotunjita
    e=np.r_[F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]];n=len(P);k=e[:,0]*n+e[:,1];q=e[:,1]*n+e[:,0];b=e[~np.isin(k,q)]
    if not len(b): return P,F
    u,iv=np.unique(b,return_inverse=True);iv=iv.reshape(-1,2);_,l=cc(sp.coo_matrix((np.ones(len(iv)),(iv[:,0],iv[:,1])),(len(u),)*2),False);V=[P];G=[F];N=n;M=vecini(P,F)
    for t in range(l.max()+1):
        B=b[l[iv[:,0]]==t];w=np.unique(B);o=P[w].mean(0);R=P[w]-o;rho=np.linalg.norm(R,axis=1).mean();ax=np.linalg.svd(R)[2][2];vz=np.unique(np.concatenate([M.indices[M.indptr[x]:M.indptr[x+1]] for x in w]));vz=vz[~np.isin(vz,w)]
        if len(vz) and ax@(P[vz].mean(0)-o)>0: ax=-ax
        prev={x:x for x in w}
        for g in (25,50,72): h=np.radians(g);nou=o+R*np.cos(h)+ax*rho*.85*np.sin(h);V.append(nou);cur={x:N+j for j,x in enumerate(w)};N+=len(w);G.append(np.array([f for x,y in B for f in ((prev[y],prev[x],cur[x]),(prev[y],cur[x],cur[y]))]));prev=cur
        V.append((o+ax*rho*.85)[None]);G.append(np.array([(prev[y],prev[x],N) for x,y in B]));N+=1
    return np.concatenate(V),np.concatenate(G)
def d_carotida(s,X): # diametrul de-a lungul axului: bulb, C1 mijloc, inaintea canalului, C2-C5, C6, C7; spre capat se ingusteaza lin pana la marimea cerebralei medii
    m=X[:,1]<1560;k=s[m][np.abs(X[m][:,1]-1538).argmin()];L_=s[-1]-k
    return np.interp(s-k,[-52,-38,-28,-12,0,28,34,52,64,80,L_-9,L_],[7.6,7.6,7.,5.4,4.85,4.67,4.53,4.33,4.27,4.15,3.5,2.9])
NERVI={
 'nervus-ischiadicus':sciatic,'nervus-femoralis':femural,
 'nervus-tibialis':Y((543,D_(24.5)),(420,5.2),(330,4.6),(250,D_(12.97)),(90,D_(11.3)),(57,3.4)),'nervus-fibularis-communis':Y((541,D_(8.1)),(430,3.5),(385,3.5)),
 'nervus-fibularis-superficialis':k_(D_(2.15)),'nervus-fibularis-profundus':k_(D_(2.09)),'nervus-suralis':Y((411,1.35),(364,1.35),(345,D_(2.43)),(90,D_(2.43)),(40,1.)),'ramus-communicans-suralis-nervi-fibularis-communis':k_(1.2),
 'nervus-plantaris-medialis':Y((57,2.4),(28,1.6)),'nervus-plantaris-lateralis':Y((57,2.1),(28,1.5)),
 'nervus-cutaneus-femoris-lateralis':unde(Y((1036,D_(3.01)),(930,D_(3.01)),(850,.95)),lambda c,r,l:c[:,1]>850),
 'nervus-obturatorius':obturator,'nervus-oculomotorius-iii':oculomotor,'nervus-cutaneus-surae-medialis':Y((541,1.25),(411,1.3)),'ramus-anterior-nervi-obturatorii':unde(Y((848,2.19),(740,1.6),(640,.95)),lambda c,r,l:c[:,1]>640),
 'nervus-medianus':lambda c,r,l:np.where(l==l[c[:,1].argmin()],np.interp(c[:,1],[836,850,960,1095,1230,1354],[3.,D_(8.5),D_(5.65),D_(7.2),D_(8.7),D_(9.9)]),2.4),
 'nervus-ulnaris':Y((1382,D_(6.9)),(1230,D_(5.7)),(1095,D_(6.65)),(980,D_(4.9)),(883,D_(4.8))),'nervus-radialis':Y((1380,D_(7.)),(1230,D_(5.3)),(1092,D_(6.))),
 'ramus-superficialis-nervi-radialis':k_(D_(1.85)),'ramus-profundus-nervi-radialis':unde(Y((1092,D_(2.02)),(1000,D_(2.02)),(900,.95)),lambda c,r,l:c[:,1]>900),
 'nervus-musculocutaneus':Y((1300,D_(3.81)),(1200,D_(3.81)),(1092,D_(3.28))),'nervus-cutaneus-antebrachii-lateralis':lambda c,r,l:np.interp(c[:,1],[c[:,1].min(),c[:,1].max()-60,c[:,1].max()],[1.1,D_(3.28),D_(3.28)]),
 'nervus-cutaneus-antebrachii-medialis':k_(D_(3.3)),'nervus-axillaris':unde(k_(D_(2.9)),lambda c,r,l:l==np.bincount(l).argmax()),'nervus-suprascapularis':unde(Y((1454,D_(1.9)),(1390,D_(1.9)),(1350,1.1)),lambda c,r,l:c[:,1]>1350),
 'nervus-vagus-x':vag,'nervus-phrenicus':lambda c,r,l:np.minimum(D_(.54),2*r),
 'radices-plexus-brachialis':radacini,'truncus-superior-plexus-brachialis':trunchi(D_(16.7),3.6,3.3),'truncus-medius-plexus-brachialis':trunchi(D_(14.01),3.65,3.1),'truncus-inferior-plexus-brachialis':trunchi(D_(13.75),3.8,3.),
 'divisio-anterior-trunci-superioris-plexus-brachialis':k_(3.2),'divisio-posterior-trunci-superioris-plexus-brachialis':k_(3.2),'divisio-anterior-trunci-medii-plexus-brachialis':k_(3.),'divisio-posterior-trunci-medii-plexus-brachialis':k_(3.),
 'divisio-anterior-trunci-inferioris-plexus-brachialis':k_(2.9),'fasciculus-lateralis-plexus-brachialis':k_(3.4),'fasciculus-posterior-plexus-brachialis':k_(4.),'fasciculus-medialis-plexus-brachialis':k_(2.9)}
def posterioara(c,r,l): # P2: trunchiul care inconjoara mezencefalul (P1 ramane), apoi scade spre ramurile corticale
    x=np.abs(c[:,0]);y,z=c[:,1],c[:,2];k0=l==l[np.where((x<6)&(y<1612),r,0).argmax()];m=k0&(y<1618)&(r>.2)&(x>4.5)&(z<4)&(z>-34.5);t=np.where(m,np.maximum(np.interp(z,[-33,-27,-20,3],[1.15,1.45,1.7,1.8]),0),np.nan)
    m=(z<-31.8)&(z>-44)&(x<17.5)&(y<1618)&~k0&np.isin(l,[q for q in np.unique(l) if z[l==q].min()<-60]);t[m]=np.interp(z[m],[-44,-33],[.75,1.15]);return t
def cisterna(d,lung): # trunchiul din cisterna si din conduct; radicelele de la trunchiul cerebral raman
    def f(c,r,l):
        x=np.abs(c[:,0]);t=np.full(len(c),np.nan)
        for k in np.unique(l):
            m=l==k
            if x[m].min()>9.5 and x[m].min()<13 and np.ptp(x[m])>10: t[m]=np.interp(x[m],[x[m].min(),x[m].min()+4,lung],[.75*d,d,d])
        return t
    return f
NERVI.update({'nervus-vestibulocochlearis-viii':cisterna(D_(1.06+1.54),25),'nervus-facialis-vii':cisterna(D_(.75),35),'nervus-cochlearis':k_(D_(1.06))})
ARTERE={'arteria-basilaris':lambda c,r,l:2*r-2*np.interp((c[:,1]-c[:,1].min())/np.ptp(c[:,1]),[0,.75,.9,1],[1.42,1.42,1.32,1.2])+np.interp((c[:,1]-c[:,1].min())/np.ptp(c[:,1]),[0,.5,1],[3.6,3.2,3.1]),'arteria-cerebri-posterior':posterioara,'arteria-carotis-interna':None,'arteria-cerebri-media-pars-sphenoidalis':k_(2.64),'arteria-vertebralis':unde(k_(3.2),lambda c,r,l:l==np.bincount(l).argmax())}
_R=None;_B0={}
def ultima(la,l,pana): # ultima varianta a formei: baza, apoi corecturile in ordinea lor (numele se compara fara paranteze inchise, ca in pack.py)
    global _R
    if _R is None:
        _R={};q0=lambda a:a.replace(')','')
        for p in('cortex','bs','ex','cbl2','allen','hip','sub','cbl','tracts','cord','z','tal'):
            f=W+f'out/b_{p}.pkl'
            for x in (pickle.load(open(f,'rb')) if os.path.exists(f) else []): _B0.setdefault((q0(x['la']),x['side']),x),_R.setdefault((q0(x['la']),x['side']),x)
        for f in sorted(glob.glob(W+'out/rep_*.pkl')):
            if os.path.basename(f)>=pana: continue
            q=pickle.load(open(f,'rb'))
            for x in q.pop('noi',[]): _R[(q0(x['la']),x['side'])]=x
            for k,m in q.items():
                if m is not None and 'v' in m: _R[(q0(k[0]),k[1])]=m
    return _R[(la.replace(')',''),l)]
def bucla(P,F): # o impartire Loop: inelele cu 6-8 colturi devin rotunde
    e=np.sort(np.r_[F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]],1);u,iv,ct=np.unique(e,axis=0,return_inverse=True,return_counts=True);iv=iv.ravel();op=np.r_[F[:,2],F[:,0],F[:,1]];so=np.zeros((len(u),3));np.add.at(so,iv,P[op]);E=np.where((ct==2)[:,None],.375*(P[u[:,0]]+P[u[:,1]])+.125*so,.5*(P[u[:,0]]+P[u[:,1]]))
    M=vecini(P,F);g=np.asarray(M.sum(1)).ravel();b=np.where(g==3,3/16,3/(8*np.maximum(g,1)));mg=np.zeros(len(P),bool);mg[u[ct!=2].ravel()]=True;V=np.where(mg[:,None],P,(1-g*b)[:,None]*P+b[:,None]*(M@P));n=len(P);m=len(F);a,b_,c=n+iv[:m],n+iv[m:2*m],n+iv[2*m:]
    return np.r_[V,E],np.r_[np.c_[F[:,0],a,c],np.c_[F[:,1],b_,a],np.c_[F[:,2],c,b_],np.c_[a,b_,c]]
def plasa(la,l):
    r=ultima(la,l,REP);v=np.asarray(r['v'],float);f=np.asarray(r['f'],np.int64);P,i=sudat(v);F=i[f];F=F[(F[:,0]!=F[:,1])&(F[:,1]!=F[:,2])&(F[:,0]!=F[:,2])];return P,F
def largeste(P,F,tinta,impart=True):
    n=normale(P,F);r,M=raze(P,F,n);T=tinta(P-n*r[:,None],r,cc(M,False)[1]);k=np.nanmedian(np.where(np.isfinite(T),T/(2*r),np.nan))
    if impart and (k>1.35 or len(P)<200) and len(P)<6000: P,F=bucla(P,F);n=normale(P,F);r,M=raze(P,F,n);T=tinta(P-n*r[:,None],r,cc(M,False)[1])
    d=np.where(np.isfinite(T),T/2-r,0);S=sp.diags(1/np.maximum(np.asarray(M.sum(1)).ravel(),1))@M
    for _ in range(4): d=.5*d+.5*(S@d)
    Q=P+n*d[:,None];return Q,F,k,np.isfinite(T)
def scrie(P,F,msk): u,iv=np.unique(F,return_inverse=True);P=P[u];F=iv.reshape(-1,3);return dict(msk=msk[u],v=P.astype(np.float32),f=F.astype(np.int32),n=normale(P,F).astype(np.float32),ao=np.ones(len(P),np.float32))
# unde forma ingrosata ar intra in os, in trunchi sau intr-un vas vecin, traseul se muta putin, lin, pe vreo 10 mm
OCOL={'ramus-anterior-nervi-obturatorii':'os-coxae','nervus-tibialis':'ossa-pedis|tibia|arteria.*','nervus-plantaris-medialis':'ossa-pedis','nervus-fibularis-profundus':'ossa-pedis|tibia|fibula','ramus-superficialis-nervi-radialis':'radius',
 'nervus-vestibulocochlearis-viii':'nervus-facialis-vii','arteria-cerebri-posterior':'mesencephalon|basis-pedunculi|pons|nervus-oculomotorius-iii|nervus-trochlearis-iv|gyrus-parahippocampalis',
 'nervus-axillaris':'scapula|humerus','arteria-vertebralis':'atlas|os-occipitale|pons|medulla-oblongata|vena-vertebralis|plexus-cervicalis-rami-ventrales|vertebra-cerv.*|axis','radices-plexus-brachialis':'costae.*|arteria-vertebralis|vertebra-cerv.*','nervus-ischiadicus':'os-coxae|os-sacrum|femur','nervus-femoralis':'os-coxae|femur'}
OCOL2=[*OCOL.items(),('arteria-basilaris','pons|sulcus-basilaris|os-occipitale|os-sphenoidale'),('divisio-anterior-trunci-medii-plexus-brachialis','clavicula'),('arteria-vertebralis','radices-plexus-brachialis|ganglia-spinalia|atlas|os-occipitale|medulla-oblongata|pons|vertebra-cerv.*|axis')]
def tinta_ocol(rx,sd,O):
    B=[]
    for j,s in ST.items():
        if re.fullmatch('(?:'+rx+')(-'+sd+')?',j):
            k=(s['la'].replace(')',''),L.get(s['s'],'m'))
            if k in O: P,F=np.asarray(O[k]['v'],float),O[k]['f']
            else: P,F=plasa(s['la'],L.get(s['s'],'m'))
            n=normale(P,F);c=np.cross(P[F[:,1]]-P[F[:,0]],P[F[:,2]]-P[F[:,0]]);B.append((KD(np.r_[P,P[F].mean(1)]),np.r_[n,c/np.linalg.norm(c,axis=1).clip(1e-9)[:,None]]))
    return B
def ocoleste(P,F,msk,B,raza=2.6,lin=5.,it=6,adm=9.): # adm: o adancime mai mare decat vasul insusi inseamna doar marginea deschisa a unei fete, nu patrundere
    tot=np.zeros_like(P);ad0=0
    for q in range(it+1):
        V=np.zeros_like(P);A=np.zeros(len(P))
        for t,n in B:
            d,j=t.query(P,k=4,distance_upper_bound=3.5);ok=np.isfinite(d).all(1);jj=np.where(np.isfinite(d),j,0);w=((P[:,None]-t.data[jj])*n[jj]).sum(2);s=np.where(ok&(w<0).all(1),-w.max(1),0);s=np.where(s>adm,0,s);k=(s>A)&msk;A[k]=s[k];V[k]=(n[jj[:,0]]*s[:,None])[k]
        if q==0: ad0=A.max()
        if q==it or A.max()<.12: break
        k=np.flatnonzero(A>.05);t=KD(P[k]);W_=np.zeros(len(P));U=np.zeros_like(P);nb=t.query_ball_point(P,3*lin)
        for a,b in enumerate(nb):
            if b: b=np.array(b);dd=np.linalg.norm(P[a]-P[k[b]],axis=1);g=np.exp(-.5*(np.maximum(dd-raza,0)/lin)**2)*A[k[b]];m=g.argmax();U[a]=(V[k[b]]*(g/np.maximum(A[k[b]],1e-9)*A[k[b]])[:,None]).sum(0)/max(g.sum(),1e-9);U[a]*=g[m]/max(np.linalg.norm(U[a]),1e-9)
        P=P+U;tot+=U
    return P,ad0,A.max(),np.linalg.norm(tot,axis=1).max()
def indeseste(P,F,msk,lung=1.8): # muchiile lungi se impart in doua, ca traseul sa poata ocoli si intre inelele rare din sablon
    for _ in range(5):
        e=np.sort(np.r_[F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]],1);u,iv=np.unique(e,axis=0,return_inverse=True);iv=iv.ravel().reshape(3,-1).T;lg=np.linalg.norm(P[u[:,0]]-P[u[:,1]],axis=1)>lung
        if not lg.any(): break
        w=np.full(len(u),-1);w[lg]=len(P)+np.arange(lg.sum());P=np.r_[P,(P[u[lg,0]]+P[u[lg,1]])/2];msk=np.r_[msk,msk[u[lg,0]]&msk[u[lg,1]]];G=[]
        for (a,b,c),(x,y,z) in zip(F.tolist(),w[iv].tolist()):
            for _r in range(3): # x: mijlocul muchiei a-b, y: b-c, z: c-a
                if (x>=0,y>=0,z>=0) in((0,0,0),(1,0,0),(1,1,0),(1,1,1)): break
                a,b,c,x,y,z=b,c,a,y,z,x
            G+=[(a,b,c)] if x<0 else [(a,x,c),(x,b,c)] if y<0 else [(x,b,y),(a,x,y),(a,y,c)] if z<0 else [(a,x,z),(x,b,y),(z,y,c),(x,y,z)]
        F=np.array(G,np.int64)
    return P,F,msk
def ocol_xi(X): # cat se muta in spate nervul accesor in dreptul arterei vertebrale (coordonate de pe stanga)
    return np.minimum(1.15*np.exp(-.5*(((X-[13.3,1572.8,-25.])/[3.6,4.5,5.])**2).sum(1)),1)[:,None]*[0,0,-3.75]
def tub_xi(v,f,g): # radacina craniana a accesorului: de la fata bulbului spre gaura jugulara, tub cu inele dese (in sablon sunt la 1-7 mm) pe aceeasi linie si cu aceeasi grosime, mutat cu ocol_xi
    import sac;P=v*[g,1,1];F=f if g>0 else f[:,::-1];Q=P[P[:,0]>7.2];c=cc(sp.csr_matrix(KD(Q).sparse_distance_matrix(KD(Q),.55)),False)[1];X=[Q[c==q] for q in np.unique(c)];X=sorted((x for x in X if len(x)>=6),key=lambda x:x[:,0].mean());R=np.array([np.linalg.norm(x-x.mean(0),axis=1).max() for x in X]);X=np.array([x.mean(0) for x in X])
    Y_=sac.lin_(X,70);t=np.interp(Y_[:,0],X[:,0],R);Y_=Y_+ocol_xi(Y_)*np.clip((Y_[:,:1]-8.5)/2.3,0,1)
    for _ in range(4): Y_[1:-1]=(Y_[:-2]+2*Y_[1:-1]+Y_[2:])/4
    t[:5]*=[.7,.78,.86,.93,.98];V,G=sac.tub(Y_,t,t,10);q=(P[:,0]>7.9)&(P[:,0]<8.4);P[q]=X[1]+.8*(P[q]-X[1]);k=(P[F][:,:,0]<8.4).all(1);u,iv=np.unique(F[k],return_inverse=True);print('radacina craniana XI',len(X),'inele');V=np.r_[P[u],V]*[g,1,1];G=np.r_[iv.reshape(-1,3),G+len(u)];return V,G if g>0 else G[:,::-1]
def ansa_c1c2(v,f,g): # ansa dintre ramurile ventrale C1 si C2: un singur arc neted, in spatele carotidei interne (in sablon, cele doua capete se intalneau in colt, in peretele ei)
    import sac;from scipy.interpolate import PchipInterpolator as pc
    P=v*[g,1,1];F=f if g>0 else f[:,::-1];n=normale(P,F);r,M=raze(P,F,n);c=P-n*r[:,None];l=cc(M,False)[1];W=M.tocoo();D=sp.coo_matrix((np.linalg.norm(P[W.row]-P[W.col],axis=1),(W.row,W.col)),M.shape).tocsr();sc=np.zeros(len(P),bool);B=[]
    for q in np.unique(l[np.linalg.norm(P-[29.5,1541.5,2.],axis=1)<3.]):
        J=np.flatnonzero(l==q);d=dijkstra(D,indices=J[P[J][:,2].argmax()])[J];ta,x=(13.6,[18.5,17,15.5,14,12.5]) if P[J][:,1].max()>1545 else (12,[17,15.5,14,12.5,11]);sc[J[d<ta]]=1;fz=np.clip((ta+3-d)/3,0,1);P[J]-=n[J]*(r[J]*.16*fz*fz*(3-2*fz))[:,None];B.append((P[J][:,1].max(),np.array([c[J][abs(d-h)<.8].mean(0) for h in x]),np.array([np.median(r[J][abs(d-h)<.8]) for h in x])))
    (_,A,a),(_,C,b)=sorted(B,key=lambda x:-x[0]);assert len(B)==2
    X=np.r_[A,[[29.,1545.3,-4.6],[28.6,1543.2,-2.5],[28.7,1541.1,-2.2],[29.5,1539.2,-3.4]],C[::-1]];h=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))];R=pc(np.r_[h[:5],h[-5:]],np.r_[a,b[::-1]]);X=sac.lin_(X,60)
    for _ in range(4): X[1:-1]=(X[:-2]+2*X[1:-1]+X[2:])/4
    e=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))];t=R(e*h[-1]/e[-1])*1.03;k=np.array([.86,.92,.97]);t[:3]*=k;t[-3:]*=k[::-1];V,G=sac.tub(X,t,t,14)
    k=~sc[F].any(1);u,iv=np.unique(F[k],return_inverse=True);V=np.r_[P[u],V]*[g,1,1];G=np.r_[iv.reshape(-1,3),G+len(u)];print('ansa C1-C2','%.1f'%X[:,2].max(),'raza %.2f-%.2f'%(t.min(),t.max()));return V,G if g>0 else G[:,::-1]
# Ramificatiile: trunchiul se ingusteaza lin pana la d (cat cere suma ariilor ramurilor), iar ramurile pornesc aproape de d si se subtiaza pe cativa milimetri; locul e dat pe partea stanga
IMB=[('nervus-ischiadicus',['nervus-tibialis','nervus-fibularis-communis'],(77,541,-40),6.2),('nervus-tibialis',['nervus-plantaris-medialis','nervus-plantaris-lateralis'],(57.5,58,-55.5),2.9),
 ('nervus-fibularis-communis',['nervus-fibularis-superficialis','nervus-fibularis-profundus'],(123,385,-46.5),2.35),('nervus-fibularis-superficialis',['nervus-cutaneus-dorsalis-medialis-pedis','nervus-cutaneus-dorsalis-intermedius-pedis'],(105,95,-32),1.25),
 ('nervus-fibularis-profundus',['rami-digitales-dorsales-nervi-fibularis-profundi'],(77,44,56),1.15),('nervus-plantaris-medialis',['rami-digitales-plantares-communes-nervi-plantaris-medialis'],(67,30.5,24),1.15),('nervus-plantaris-medialis',['rami-digitales-plantares-communes-nervi-plantaris-medialis'],(77,26,24.5),1.1),
 ('nervus-plantaris-lateralis',['rami-digitales-plantares-communes-nervi-plantaris-lateralis'],(95.5,22.5,3),1.15),('nervus-medianus',['rami-digitales-palmares-communes-nervi-mediani'],(263.5,835.5,34),1.9),('nervus-ulnaris',['ramus-dorsalis-nervi-ulnaris','ramus-superficialis-nervi-ulnaris'],(237,883.5,19),1.6),
 ('nervus-radialis',['ramus-superficialis-nervi-radialis','ramus-profundus-nervi-radialis'],(234,1092,-16),2.3),('ramus-superficialis-nervi-radialis',['rami-digitales-dorsales-nervi-radialis'],(279,823.5,13),1.1),('ramus-superficialis-nervi-radialis',['rami-digitales-dorsales-nervi-radialis'],(298,833.5,22),1.1),
 ('nervus-cutaneus-antebrachii-medialis',['ramus-anterior-nervi-cutanei-medialis-antebrachii','ramus-posterior-nervi-cutanei-medialis-antebrachii'],(189,1164,-17),1.35),('nervus-obturatorius',['ramus-anterior-nervi-obturatorii','ramus-posterior-nervi-obturatorii'],(40,861.5,14.5),2.4),
 ('fasciculus-lateralis-plexus-brachialis',['nervus-musculocutaneus','nervus-medianus'],(131,1379,-14),3.1),('fasciculus-posterior-plexus-brachialis',['nervus-radialis','nervus-axillaris'],(121.5,1379,-26),3.4)]
def cu_imbinari(i,sd,f):
    J=[(np.array(p,float)*[-1 if sd=='d' else 1,1,1],d,True) for a,b,p,d in IMB if a==i]+[(np.array(p,float)*[-1 if sd=='d' else 1,1,1],.87*d,False) for a,b,p,d in IMB if i in b]
    if not J: return f
    def g(c,r,l):
        t=np.asarray(f(c,r,l),float) if f else np.full(len(c),np.nan)
        for p,d,tr in J:
            D=np.linalg.norm(c-p,axis=1);z=(D>4)&(D<16);t0=np.where(np.isfinite(t),t,np.median(2*r[z]) if z.any() else 2*r);dif=np.abs(np.median(t0[z])-d) if z.any() else .5;lung=(10*dif+5) if tr else (9*dif+4);w=np.clip(1-D/lung,0,1);w=w*w*(3-2*w);k=D<lung;t[k]=(t0+(d-t0)*w)[k]
        return t
    return g
def curbat(P,F): # impartire in patru care pastreaza varfurile vechi si rotunjeste fetele dintre ele (triunghiuri PN)
    n=normale(P,F);e=np.sort(np.r_[F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]],1);u,iv=np.unique(e,axis=0,return_inverse=True);iv=iv.ravel();a,b=u.T;d=P[b]-P[a];E=(P[a]+P[b])/2+((d*n[b]).sum(1)[:,None]*n[b]-(d*n[a]).sum(1)[:,None]*n[a])/8;N=len(P);m=len(F);x,y,z=N+iv[:m],N+iv[m:2*m],N+iv[2*m:]
    return np.r_[P,E],np.r_[np.c_[F[:,0],x,z],np.c_[F[:,1],y,x],np.c_[F[:,2],z,y],np.c_[x,y,z]]
LANT={'nervus-ischiadicus','nervus-obturatorius','nervus-femoralis','nervus-medianus','nervus-musculocutaneus','nervus-cutaneus-antebrachii-medialis','radices-plexus-brachialis','truncus-inferior-plexus-brachialis'} # nervi facuti in sablon din bucati puse cap la cap
# Radacinile sciaticului incepeau in sablon la 6 (L5), 19 (S1) si 10 mm (S2) de ganglionii lor: axa se duce pana in ganglion, prin gaura de conjugare si prin gaurile sacrate anterioare, la peste 2 mm de os
PANA_LA_GANGLION={'nervus-ischiadicus':[(8.,[(24.2,977.6,-34.),(27.3,976.,-33.8),(29.9,979.5,-32.9)]),(4.5,[(18.6,944.6,-54.6),(23.2,943.4,-52.),(22.6,939.2,-45.),(20.4,934.1,-38.6)]),(3.,[(12.4,929.8,-68.4),(13.4,927.8,-66.),(14.5,925.6,-63.5),(16.,923.5,-61.3)])]} # (cat din capatul vechi se scoate, punctele noi; ultimul este capatul din sablon)
def relant(P,F,tinta,sari=None,gang=()): # bucatile care se continua se leaga intr-un singur tub, cu axa si cu diametrul netede; bucatile foarte scurte de la imbinari dispar in el
    n=normale(P,F);r,M=raze(P,F,n);l=cc(M,False)[1];c=P-n*r[:,None];t=tinta(c,r,l);t=np.where(np.isfinite(t),t,2*r);dir_=lambda X,e:(lambda v:v/np.linalg.norm(v))(X[0]-X[min(3,len(X)-1)] if e==0 else X[-1]-X[max(-4,-len(X))]);W_=M.tocoo();D=sp.coo_matrix((np.linalg.norm(P[W_.row]-P[W_.col],axis=1),(W_.row,W_.col)),M.shape).tocsr();B=[]
    for q in np.unique(l):
        J=np.flatnonzero(l==q);d=dijkstra(D,indices=J[0])[J];a=J[d.argmax()];d=dijkstra(D,indices=a)[J];m=d.max()
        if m<7: continue
        X=[];T=[]
        for x in np.arange(1.2,m-.6,1.8):
            k=np.abs(d-x)<1.1
            if k.sum()>=3: X.append(c[J][k].mean(0));T.append(np.median(t[J][k]))
        for e in (0,-1): # inelele de la capat (la nervii lungi sunt rare) intra si ele in axa
            v=dir_(X,-e);h=(c[J]-X[e])@v;h[np.linalg.norm(c[J]-X[e],axis=1)>14]=-9;g=h.max();k=h>g-.7
            if g>.5 and k.sum()>=3: Z=c[J][k].mean(0);X=[Z,*X] if e==0 else [*X,Z];T=[np.median(t[J][k]),*T] if e==0 else [*T,np.median(t[J][k])]
        B.append([np.array(X),np.array(T)])
    while True: # cele mai apropiate capete, care se continua unul pe altul
        best=None
        for i in range(len(B)):
            for j in range(i+1,len(B)):
                for a in (0,1):
                    for b in (0,1):
                        x,y=B[i][0][-a],B[j][0][-b];g=np.linalg.norm(x-y);co=-dir_(B[i][0],a)@dir_(B[j][0],b)
                        if g<max(4.5,1.3*max(B[i][1][-a],B[j][1][-b])) and co>.35 and (best is None or g-3*co<best[0]): best=(g-3*co,i,j,a,b)
        if best is None: break
        _,i,j,a,b=best;X,T=B[i];Y_,U=B[j]
        if a==0: X,T=X[::-1],T[::-1]
        if b==1: Y_,U=Y_[::-1],U[::-1]
        while len(X)>3 and len(Y_)>3 and (Y_[0]-X[-1])@dir_(X[:-1],1)<1.: X,T=X[:-1],T[:-1];Y_,U=Y_[1:],U[1:]
        B[i]=[np.r_[X,Y_],np.r_[T,U]];del B[j]
    from scipy.interpolate import splprep,splev
    from scipy.ndimage import gaussian_filter1d
    V=[];G=[];N=0
    for X,T in B:
        for sc,g in gang:
            for e in (0,-1):
                if np.linalg.norm(X[e]-g[-1])<5: h=np.array(g[:-1]);k=np.linalg.norm(X-g[-1],axis=1)>sc;X,T=X[k],T[k];t=T[e]*np.linspace(.8,1.,len(h));X=np.r_[h,X] if e==0 else np.r_[X,h[::-1]];T=np.r_[t,T] if e==0 else np.r_[T,t[::-1]];break
        if sari and np.ptp(X[:,1])>100: # langa imbinarea latita din sablon axa vine din mijlocul sectiunilor orizontale
            from sac import sectiune
            k=(X[:,1]<sari[0])|(X[:,1]>sari[1]);h=np.arange(sari[0]+1,sari[1],3.);Fm=F[l[F[:,0]]==np.bincount(l).argmax()];Z=np.array([(lambda g:[(g[:,:,0].min()+g[:,:,0].max())/2,q,(g[:,:,1].min()+g[:,:,1].max())/2])(sectiune(P,Fm,q)) for q in h]);X=np.r_[X[k],Z];T=np.r_[T[k],tinta(Z,np.ones(len(Z)),np.zeros(len(Z),int))];o=np.argsort(X[:,1]);X,T=X[o],T[o]
        s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))];k=np.r_[True,np.diff(s)>.05];X,T,s=X[k],T[k],s[k];tk,_=splprep(X.T,u=s,s=len(X)*.04);u=np.linspace(0,s[-1],max(4,int(s[-1]/1.7)));Z=np.array(splev(u,tk)).T;Tu=gaussian_filter1d(np.interp(u,s,T),5./(u[1]-u[0]),mode='nearest')
        v,f=maturat(Z,lambda a,b:Tu,14);V.append(v);G.append(f+N);N+=len(v)
    return np.concatenate(V),np.concatenate(G),len(B)
def origine(P,F,msk,sd): # originea vertebralei din subclavie: fara nodul din sablon, cu acelasi diametru ca restul
    P,F,j=(lambda p,j:(p,j[np.asarray(F,int)],j))(*sudat(P));m_=np.zeros(len(P),bool);m_[j]=msk;msk=m_;l=cc(vecini(P,F),False)[1];q=np.bincount(l).argmax();F=F[l[F[:,0]]==q];A,E=(np.array(x) for x in (([-37.6,1426.,-4.],[-41.4,1418.7,-.9]) if sd=='d' else ([35.9,1428.3,-4.4],[40.6,1420.7,1.6])));a=E-A;h=np.linalg.norm(a);a/=h;A=A-2.*a;h+=2.
    x=P-A;t=x@a;R=x-t[:,None]*a;r=np.linalg.norm(R,axis=1);k=(l==q)&(t>0)&(r<9);w=np.clip(t/2.2,0,1)[:,None];t2=np.minimum(t,h);rn=np.where(t<h,1.6,np.minimum(r,1.6));Q=A+t2[:,None]*a+R*(rn/np.maximum(r,1e-6))[:,None];P=np.where(k[:,None],P*(1-w)+Q*w,P);return P,F,msk
def una(a):
    i,sd=a;s=ST[i+'-'+sd] if sd else ST[i];P,F=plasa(s['la'],L[sd]);q=len(P)
    if i=='arteria-carotis-interna': P,F=maturat(axa_carotidei(P,F),d_carotida);return (s['la'],L[sd]),scrie(P,F,np.ones(len(P),bool)),f'{i}-{sd} {q}->{len(P)} maturata'
    f={**NERVI,**ARTERE}.get(i);fin=f is None
    if i in LANT: P,F,k=relant(P,F,cu_imbinari(i,sd,f),(848,903) if i=='nervus-ischiadicus' else None,[(c,np.array(g)*[-1 if sd=='d' else 1,1,1]) for c,g in PANA_LA_GANGLION.get(i,())]);return (s['la'],L[sd]),scrie(P,F,P[:,1]<890 if i=='nervus-ischiadicus' else np.ones(len(P),bool)),f'{i}-{sd} {q}->{len(P)} legat in {k} tuburi'
    if fin: P,F=curbat(P,F)
    P,F,k,msk=largeste(P,F,cu_imbinari(i,sd,f),not fin);
    if i=='arteria-vertebralis': P,F,msk=origine(P,F,msk,sd)
    n0=len(P);P,F=capac(P,F);msk=np.r_[msk,msk[KD(P[:n0]).query(P[n0:])[1]]] if len(P)>n0 else msk;return (s['la'],L[sd]),scrie(P,F,msk),f'{i}-{sd} {q}->{len(P)} raza x{k:.2f}'
def pana_la_bulb(j,v,f): # C1: forma intra cativa milimetri in bulb (care incepe la y 1556); volumul se socoteste numai pana acolo
    v=np.asarray(v,float).copy()
    if j.endswith('cervicale-c1'): v[:,1]=np.minimum(v[:,1],1556.)
    return v,f
RAMURI=sorted({x for a,b,p,d in IMB for x in b}-set(NERVI))
if __name__=='__main__':
    from multiprocessing import Pool
    ST={s['id']:s for s in json.load(open(W+'site/data/atlas.json'))['structuri']};O={};L={'s':'l','d':'r','':'m'}
    try: ultima('x','l',REP) # se incarca o singura data, inainte de impartire
    except KeyError: pass
    with Pool(4) as p:
        for k,m,t in p.imap_unordered(una,[(i,sd) for i in [*NERVI,*ARTERE,*RAMURI] for sd in (('',) if i=='arteria-basilaris' else 'sd')]): O[k]=m;print(t,flush=True)
    for sd,g in (('s',1),('d',-1)): # radacina C6 trece in spatele arterei vertebrale (in sablon treceau una prin alta)
        for i,dz,lat in (('radices-plexus-brachialis',-2.2,4.5),('arteria-vertebralis',1.4,6.)): m=O[(ST[i+'-'+sd]['la'],L[sd])];v=np.asarray(m['v'],float);w=np.exp(-.5*(((v-[21.3*g,1469.5,-15.8])/lat)**2).sum(1));v[:,2]+=dz*np.minimum(1.25*w,1);m['v']=v.astype(np.float32);m['n']=normale(v,m['f']).astype(np.float32)
    for sd,g in (('s',1),('d',-1)): # ramurile C3 si C4 trec prin spatele arterei vertebrale, iar ansa dintre C1 si C2 pe langa ea si prin spatele carotidei interne
        k=(ST['plexus-cervicalis-rami-ventrales-'+sd]['la'],L[sd]);r=ultima(*k,REP);v=np.asarray(r['v'],float).copy();ar=O[(ST['arteria-vertebralis-'+sd]['la'],L[sd])];w=np.asarray(ar['v'],float)
        for q,dr,da,lat in (([19.6,1516.6,-14.7],[.1,0,-1.5],[0,0,.6],3.3),([18.5,1502.2,-13.1],[.1,0,-1.25],[0,0,.45],3.3),([28.4,1548.3,-12.9],[-.4,.2,.45],[0,0,0],5.),([32.7,1533.,-4.9],[-.4,0,-.4],[0,0,0],2.6)):
            for x,dx in((v,dr),(w,da)): x+=np.minimum(1.2*np.exp(-.5*(((x-np.array(q)*[g,1,1])/lat)**2).sum(1)),1)[:,None]*np.array(dx)*[g,1,1]
        f=np.asarray(r['f'],np.int64);v,f=ansa_c1c2(v,f,g);O[k]={'v':v.astype(np.float32),'f':f,'n':normale(v,f).astype(np.float32),'msk':np.ones(len(v),bool)};ar['v']=w.astype(np.float32);ar['n']=normale(w,ar['f']).astype(np.float32)
    for sd,g in (('s',1),('d',-1)): # hipoglosul trece pe langa ramura C1 (de la care primeste fibre), nu prin ea
        k=(ST['nervus-hypoglossus-xii-'+sd]['la'],L[sd]);r=ultima(*k,REP);v=np.asarray(r['v'],float).copy();v+=np.minimum(1.2*np.exp(-.5*(((v-[30.5*g,1546.8,-6.4])/5.)**2).sum(1)),1)[:,None]*[(.55 if g>0 else .85)*g,0,.2];O[k]={**r,'v':v.astype(np.float32),'n':normale(v,r['f']).astype(np.float32),'msk':np.ones(len(v),bool)}
    for sd,g in (('s',1),('d',-1)): # radacina craniana a accesorului ocoleste artera vertebrala prin spate (in sablon trecea prin ea); radacina spinala, facuta in sac.py, face la fel
        k=(ST['nervus-accessorius-xi-'+sd]['la'],L[sd]);r=ultima(*k,REP);v=np.asarray(r['v'],float);f=np.asarray(r['f'],np.int64);l=cc(vecini(v,f),False)[1];q=l==l[np.linalg.norm(v-[13.5*g,1572.6,-25.],axis=1).argmin()];h=q[f[:,0]];u,iv=np.unique(f[h],return_inverse=True);p,t=tub_xi(v[u],iv.reshape(-1,3),g);w=np.flatnonzero(~q);n_=np.full(len(v),-1);n_[w]=np.arange(len(w));v=np.r_[v[w],p];f=np.r_[n_[f[~h]],t+len(w)];O[k]={'v':v.astype(np.float32),'f':f,'n':normale(v,f).astype(np.float32),'msk':np.ones(len(v),bool)}
    for i,rx in OCOL2:
        for sd in (('',) if i=='arteria-basilaris' else 'sd'):
            k=(ST[i+'-'+sd if sd else i]['la'],L[sd]);m=O[k];fin=i in('arteria-cerebri-posterior','nervus-facialis-vii','nervus-vestibulocochlearis-viii','divisio-anterior-trunci-medii-plexus-brachialis')
            P,a,b,c=ocoleste(np.asarray(m['v'],float),m['f'],m['msk'],tinta_ocol(rx,sd,{(q[0].replace(')',''),q[1]):v for q,v in O.items()}),*((1.,2.5,6,1.5) if fin else ()));m['v']=P.astype(np.float32);m['n']=normale(P,m['f']).astype(np.float32);print('ocol',i,sd,'patrundere %.1f -> %.1f mm, mutat cel mult %.1f'%(a,b,c),flush=True)
    for sd,g in (('s',1),('d',-1)): # ramurile cerebralei posterioare care taiau fata laterala a pedunculului trec pe deasupra ei
        m=O[(ST['arteria-cerebri-posterior-'+sd]['la'],L[sd])];P0=np.asarray(m['v'],float);F0=np.asarray(m['f'],np.int64);l=cc(vecini(P0,F0),False)[1];B=tinta_ocol('basis-pedunculi',sd,{});V=[];G=[];N=0;W2=None
        for k in range(l.max()+1):
            f=F0[l[F0[:,0]]==k];u,iv=np.unique(f,return_inverse=True);P,F=P0[u],iv.reshape(-1,3);z=lambda P:(np.abs(P[:,2]+12)<7)&(P[:,0]*g>13)&(P[:,1]>1607)&(P[:,1]<1614);p,f,_=indeseste(P,F,np.ones(len(P),bool))
            if z(p).any():
                q,a,b,c=ocoleste(p,None,z(p),B,1.,3.,8,2.6)
                if a>.6: print('peduncul',sd,k,len(p),'patrundere %.1f -> %.1f mm, mutat cel mult %.1f'%(a,b,c));P,F,_=relant(q,f,lambda c,r,l:2*r);W2=P
            V.append(P);G.append(F+N);N+=len(P)
        if W2 is not None: # o ramura subtire care se varsa in artera mutata se opreste in mijlocul ei
            for v in V:
                d,j=KD(W2).query(v)
                if v is not W2 and len(v)<260 and (d<.8).any() and v[:,2].min()>-14 and np.abs(v[:,0]).max()>18:
                    x=np.array([W2[np.linalg.norm(W2-W2[i],axis=1)<1.6].mean(0) for i in j]);e=(d<1.6)&(v[:,1]>x[:,1]);v[e]=x[e]*.9+v[e]*.1;print('varf oprit in artera',e.sum())
        P=np.concatenate(V);F=np.concatenate(G);m.update(v=P.astype(np.float32),f=F.astype(np.int32),n=normale(P,F).astype(np.float32),ao=np.ones(len(P),np.float32))
    for sd in 'sd': # ilioinghinalul se desprinde din iliohipogastric (in sablon incepea la un milimetru de el)
        k,h=[(ST[i+sd]['la'],L[sd]) for i in('nervus-ilioinguinalis-','nervus-iliohypogastricus-')];r=ultima(*k,REP);v=np.asarray(r['v'],float).copy();w=np.asarray(ultima(*h,REP)['v'],float);p=v[np.abs(v[:,0]).argmin()];p=v[np.linalg.norm(v-p,axis=1)<1.2].mean(0);q=w[np.argsort(np.linalg.norm(w-p,axis=1))[:8]].mean(0);print('ilioinghinal',sd,p.round(1),'->',q.round(1))
        v+=np.exp(-.5*(np.linalg.norm(v-p,axis=1)/4)**2)[:,None]*(q-p);f=np.asarray(r['f'],np.int64);O[k]={**{a:b for a,b in r.items() if a in('ao','vol')},'v':v.astype(np.float32),'f':f,'n':normale(v,f).astype(np.float32),'msk':np.ones(len(v),bool)}
    # umflatura lombara: maduva, canalul, radacinile, coada de cal, ligamentele, arterele spinale si sacul dural
    import umflatura as U
    q=ultima('Dura mater spinalis','m',REP);U.DURA=(np.asarray(q['v'],float),np.asarray(q['f'],np.int64))
    vl=lambda P,F:abs(np.einsum('ij,ij->i',P[F[:,0]],np.cross(P[F[:,1]],P[F[:,2]])).sum()/6)
    for j,s_ in ST.items():
        if not (s_['f']=='maduva' or re.match('canalis-centralis|dura-mater-spinalis|radices-(anteriores|posteriores)-nervorum|cauda-equina$|arteria-spinalis|ligamentum-denticulatum',j)): continue
        k=(s_['la'],L.get(s_['s'],'m'));r=O.get(k) or ultima(*k,REP);v=np.asarray(r['v'],float);f=np.asarray(r['f'],np.int64);q=U.phi(v);m=np.abs(q-v).max(1)>1e-4
        if not m.any(): continue
        n=np.asarray(r['n'],float).copy() if r.get('n') is not None else normale(v,f);a=np.where(np.abs(n[:,:1])<.7,[[1.,0,0]],[[0,1.,0]]);t1=np.cross(n,a);t1/=np.linalg.norm(t1,axis=1)[:,None];t2=np.cross(n,t1);e=.02;n2=np.cross(U.phi(v+e*t1)-q,U.phi(v+e*t2)-q);n2/=np.linalg.norm(n2,axis=1).clip(1e-12)[:,None];n2*=np.sign((n2*n).sum(1))[:,None];n[m]=n2[m]
        O[k]=dict(v=q.astype(np.float32),f=f,n=n.astype(np.float32),ao=r.get('ao') if r.get('ao') is not None else np.ones(len(v),np.float32))
        if s_.get('vol'):
            V0,V1=vl(v,f),vl(q,f)
            b=[float(x) for x in (r.get('vol'),(_B0.get((k[0].replace(')',''),k[1])) or {}).get('vol')) if x];O[k]['vol']=float((b[0] if b else V0)*V1/V0);print('volum',j,'%.0f -> %.0f'%(b[0] if b else V0,O[k]['vol']))
    for j,s_ in ST.items(): # segmentele: volumul formei aratate, la toate la fel, nu cel din sablon
        if j.startswith('segmentum-medullae-spinalis'): k=(s_['la'],L.get(s_['s'],'m'));r=O.get(k) or {q:x for q,x in ultima(*k,REP).items() if q in('v','f','n','ao')};V,n=volcap(*pana_la_bulb(j,r['v'],r['f']));O[k]={**r,'vol':V};print('segment',j[27:],s_.get('vol'),'->',round(V),n)
    # sacul dural, tecile si traseul radacinilor prin ele, ligamentul dintat
    import sac
    kc=lambda j:(ST[j]['la'],L.get(ST[j]['s'],'m'));ia_=lambda j:(lambda m:(np.asarray(m['v'],float),np.asarray(m['f'],np.int64)))(O.get(kc(j)) or ultima(*kc(j),REP));B=[(t,n) for t,n in tinta_ocol('vertebra.*|atlas|axis|os-sacrum|os-coccygis|disc.*','m',{(a.replace(')',''),b):m for (a,b),m in O.items()})]
    for j,(v,f) in sac.aplica(ia_,list(ST),sac.adancime(B))[0].items(): O[kc(j)]=dict(v=v.astype(np.float32),f=f.astype(np.int32),n=normale(v,f).astype(np.float32),ao=np.ones(len(v),np.float32))
    json.dump(U.niveluri(),open(W+'site/data/maduva-sectiuni.json','w'),separators=(',',':'))
    for m in O.values(): m.pop('msk',None)
    pickle.dump(O,open(W+'out/'+REP+'.pkl','wb'));print(len(O),'forme')
