# Grosimi publicate pentru nervi, artere si umflatura lombara a maduvei (a saptesprezecea verificare). Traseele raman ale formelor de dinainte; se schimba numai raza, pe directia normalei.
#   Nervi (arie medie la ecografie; media dintre studiile cu mai multe valori): Grusauskiene 2024, Diagnostics 14:1373 (125 persoane); Bae si An 2021, Medicine 100:e25812 si 2022, Medicine 101:e29842 (cate 107);
#     trunchiurile si radacinile plexului brahial: Won 2012, Muscle Nerve (PMID 23055312); axilarul: 2,9 mm2 (Muscle Nerve 2019, mus.26480); frenicul: 0,54 mm2 (PMC10378953); obturatorul: latime la disectie, PMC12134726;
#     nervul cohlear si facialul in conductul auditiv: Ozdemir si Kavak, PMC7387841. Ramurile fara cifra publicata (fasciculele plexului, plantarii, radacinile sciaticului si femuralului): suma ariilor se pastreaza la ramificatii.
#   Artere: carotida interna pe segmente, Baz 2021, Medicina 57:832; M1, P1, vertebrala V4: PMC12372574; vertebrala la gat: Folia Morphol 64377; P2: 1,75 mm.
#   Maduva: umflatura.py. Ruleaza ultimul, inaintea lui pack.py: python3 grosimi.py -> out/rep_zzzzzz_zl_grosimi.pkl si site/data/maduva-sectiuni.json
import sys,json,re,pickle,numpy as np;sys.argv=['x','proba']
import os,glob
W='/home/user/w/'
from raze_nervi import sudat,normale,vecini,raze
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
def femural(c,r,l):
    x=np.abs(c[:,0]);y=c[:,1];t=np.interp(y,[640,750,800,870,965,985,1017,1062],[1.2,2.,2.6,6.1,6.1,4.6,3.4,2.7]);co={k:(y[l==k].min(),y[l==k].max(),x[l==k].max()) for k in np.unique(l)}
    for k,(a,b,m) in co.items():
        if b-a<60: t[l==k]=2.7 if a>1050 else 3.4
    return t
def sciatic(c,r,l): y=c[:,1];t=np.full(len(c),np.nan);j=y<750;t[j]=np.maximum(np.interp(y[j],[539,565,750],[6.8,8.13,8.13]),2*r[j]);j=(r<1.3)&(y>897);t[j]=3.2;return t
def radacini(c,r,l):
    t=np.full(len(c),np.nan);x=np.abs(c[:,0]);o=[k for k in np.unique(l) if (l==k).sum()>200 and x[l==k].max()>50];o.sort(key=lambda k:-np.median(c[(l==k)&(x<20),1])) # C5 ... T1, de sus in jos
    for k,d in zip(o,(2.7,3.4,3.65,3.7,2.2)): m=l==k;t[m]=d*np.interp(x[m],[13,20],[.85,1])
    m=np.isin(l,[k for k in np.unique(l) if x[l==k].min()>45]);t[m]=3.65;return t
def vag(c,r,l): y=c[:,1];return np.where((r>.5)&(y>1195)&(y<1562),np.interp(y,[1195,1225,1545,1562],[2*.6,1.67,1.67,1.2]),np.nan)
def carotida(c,r,l): # de-a lungul axului: bulb, C1 mijloc, inaintea canalului, C2-C5; de la C6 ramane cum era
    A=KD(c).sparse_distance_matrix(KD(c),1.6).tocsr();y=c[:,1];s0=np.flatnonzero((y>1536)&(y<1541))[0];s=dijkstra(A,indices=s0);s=np.where(np.isfinite(s),s,0)*np.where(y<1538,-1,1);t=np.interp(s,[-38,-28,-12,0,28,34,52,64,80,92],[7.6,7.,5.4,4.85,4.67,4.53,4.33,4.27,4.15,3.2]);t=np.where(y<1512,np.nan,np.maximum(t,2*r));t[(r<1.)&(y<1532)]=np.nan
    global SC;SC=s;return t
NERVI={
 'nervus-ischiadicus':sciatic,'nervus-femoralis':femural,
 'nervus-tibialis':Y((543,D_(24.5)),(420,5.2),(330,4.6),(250,D_(12.97)),(90,D_(11.3)),(57,3.4)),'nervus-fibularis-communis':Y((541,D_(8.1)),(430,3.5),(385,3.5)),
 'nervus-fibularis-superficialis':k_(D_(2.15)),'nervus-fibularis-profundus':k_(D_(2.09)),'nervus-suralis':Y((411,D_(2.43)),(90,D_(2.43)),(40,1.)),'ramus-communicans-suralis-nervi-fibularis-communis':k_(1.2),
 'nervus-plantaris-medialis':Y((57,2.4),(28,1.6)),'nervus-plantaris-lateralis':Y((57,2.1),(28,1.5)),
 'nervus-cutaneus-femoris-lateralis':unde(Y((1036,D_(3.01)),(930,D_(3.01)),(850,.95)),lambda c,r,l:c[:,1]>850),
 'nervus-obturatorius':unde(Y((998,2.84),(861,2.84)),lambda c,r,l:(np.abs(c[:,0])>38)&(c[:,1]<1000)),'ramus-anterior-nervi-obturatorii':unde(Y((848,2.19),(740,1.6),(640,.95)),lambda c,r,l:c[:,1]>640),
 'nervus-medianus':lambda c,r,l:np.where(l==l[c[:,1].argmin()],np.interp(c[:,1],[836,850,960,1095,1230,1354],[3.,D_(8.5),D_(5.65),D_(7.2),D_(8.7),D_(9.9)]),2.4),
 'nervus-ulnaris':Y((1382,D_(6.9)),(1230,D_(5.7)),(1095,D_(6.65)),(980,D_(4.9)),(883,D_(4.8))),'nervus-radialis':Y((1380,D_(7.)),(1230,D_(5.3)),(1092,D_(6.))),
 'ramus-superficialis-nervi-radialis':k_(D_(1.85)),'ramus-profundus-nervi-radialis':unde(Y((1092,D_(2.02)),(1000,D_(2.02)),(900,.95)),lambda c,r,l:c[:,1]>900),
 'nervus-musculocutaneus':unde(k_(D_(3.81)),lambda c,r,l:r>.55),'nervus-cutaneus-antebrachii-lateralis':lambda c,r,l:np.interp(c[:,1],[c[:,1].min(),c[:,1].max()-60,c[:,1].max()],[1.1,D_(3.28),D_(3.28)]),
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
ARTERE={'arteria-cerebri-posterior':posterioara,'arteria-carotis-interna':carotida,'arteria-cerebri-media-pars-sphenoidalis':k_(2.64),'arteria-vertebralis':unde(k_(3.2),lambda c,r,l:l==np.bincount(l).argmax())}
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
def largeste(P,F,tinta):
    n=normale(P,F);r,M=raze(P,F,n);T=tinta(P-n*r[:,None],r,cc(M,False)[1]);k=np.nanmedian(np.where(np.isfinite(T),T/(2*r),np.nan))
    if k>1.35 and len(P)<6000: P,F=bucla(P,F);n=normale(P,F);r,M=raze(P,F,n);T=tinta(P-n*r[:,None],r,cc(M,False)[1])
    d=np.where(np.isfinite(T),T/2-r,0);S=sp.diags(1/np.maximum(np.asarray(M.sum(1)).ravel(),1))@M
    for _ in range(4): d=.5*d+.5*(S@d)
    Q=P+n*d[:,None];return Q,F,k,np.isfinite(T)
def scrie(P,F,msk): u,iv=np.unique(F,return_inverse=True);P=P[u];F=iv.reshape(-1,3);return dict(msk=msk[u],v=P.astype(np.float32),f=F.astype(np.int32),n=normale(P,F).astype(np.float32),ao=np.ones(len(P),np.float32))
# unde forma ingrosata ar intra in os, in trunchi sau intr-un vas vecin, traseul se muta putin, lin, pe vreo 10 mm
OCOL={'ramus-anterior-nervi-obturatorii':'os-coxae','nervus-tibialis':'ossa-pedis|tibia|arteria.*','nervus-plantaris-medialis':'ossa-pedis','nervus-fibularis-profundus':'ossa-pedis|tibia|fibula','ramus-superficialis-nervi-radialis':'radius',
 'nervus-vestibulocochlearis-viii':'nervus-facialis-vii','arteria-cerebri-posterior':'mesencephalon|basis-pedunculi|pons|nervus-oculomotorius-iii|nervus-trochlearis-iv|gyrus-parahippocampalis',
 'nervus-axillaris':'scapula|humerus','arteria-vertebralis':'atlas|os-occipitale|pons|medulla-oblongata|vena-vertebralis|plexus-cervicalis-rami-ventrales|vertebra-cerv.*|axis','radices-plexus-brachialis':'costae.*|arteria-vertebralis|vertebra-cerv.*','nervus-ischiadicus':'os-coxae|os-sacrum|femur','nervus-femoralis':'os-coxae|femur'}
OCOL2=[*OCOL.items(),('arteria-vertebralis','radices-plexus-brachialis|ganglia-spinalia|atlas|os-occipitale|medulla-oblongata|pons|vertebra-cerv.*|axis')]
def tinta_ocol(rx,sd,O):
    B=[]
    for j,s in ST.items():
        if re.fullmatch('(?:'+rx+')(-'+sd+')?',j):
            k=(s['la'].replace(')',''),L.get(s['s'],'m'))
            if k in O: P,F=np.asarray(O[k]['v'],float),O[k]['f']
            else: P,F=plasa(s['la'],L.get(s['s'],'m'))
            n=normale(P,F);c=np.cross(P[F[:,1]]-P[F[:,0]],P[F[:,2]]-P[F[:,0]]);B.append((KD(np.r_[P,P[F].mean(1)]),np.r_[n,c/np.linalg.norm(c,axis=1).clip(1e-9)[:,None]]))
    return B
def ocoleste(P,F,msk,B,raza=2.6,lin=5.,it=6):
    tot=np.zeros_like(P);ad0=0
    for q in range(it+1):
        V=np.zeros_like(P);A=np.zeros(len(P))
        for t,n in B:
            d,j=t.query(P,k=4,distance_upper_bound=3.5);ok=np.isfinite(d).all(1);jj=np.where(np.isfinite(d),j,0);w=((P[:,None]-t.data[jj])*n[jj]).sum(2);s=np.where(ok&(w<0).all(1),-w.max(1),0);k=(s>A)&msk;A[k]=s[k];V[k]=(n[jj[:,0]]*s[:,None])[k]
        if q==0: ad0=A.max()
        if q==it or A.max()<.12: break
        k=np.flatnonzero(A>.05);t=KD(P[k]);W_=np.zeros(len(P));U=np.zeros_like(P);nb=t.query_ball_point(P,3*lin)
        for a,b in enumerate(nb):
            if b: b=np.array(b);dd=np.linalg.norm(P[a]-P[k[b]],axis=1);g=np.exp(-.5*(np.maximum(dd-raza,0)/lin)**2)*A[k[b]];m=g.argmax();U[a]=(V[k[b]]*(g/np.maximum(A[k[b]],1e-9)*A[k[b]])[:,None]).sum(0)/max(g.sum(),1e-9);U[a]*=g[m]/max(np.linalg.norm(U[a]),1e-9)
        P=P+U;tot+=U
    return P,ad0,A.max(),np.linalg.norm(tot,axis=1).max()
def una(a):
    i,sd=a;s=ST[i+'-'+sd];P,F=plasa(s['la'],L[sd]);q=len(P);P,F,k,msk=largeste(P,F,{**NERVI,**ARTERE}[i]);return (s['la'],L[sd]),scrie(P,F,msk),f'{i}-{sd} {q}->{len(P)} raza x{k:.2f}'
if __name__=='__main__':
    from multiprocessing import Pool
    ST={s['id']:s for s in json.load(open(W+'site/data/atlas.json'))['structuri']};O={};L={'s':'l','d':'r'}
    try: ultima('x','l',REP) # se incarca o singura data, inainte de impartire
    except KeyError: pass
    with Pool(4) as p:
        for k,m,t in p.imap_unordered(una,[(i,sd) for i in {**NERVI,**ARTERE} for sd in 'sd']): O[k]=m;print(t,flush=True)
    from collections import defaultdict
    for i,rx in OCOL2:
        for sd in 'sd':
            k=(ST[i+'-'+sd]['la'],L[sd]);m=O[k];fin=i in('arteria-cerebri-posterior','nervus-facialis-vii','nervus-vestibulocochlearis-viii')
            P,a,b,c=ocoleste(np.asarray(m['v'],float),m['f'],m['msk'],tinta_ocol(rx,sd,{(q[0].replace(')',''),q[1]):v for q,v in O.items()}),*((1.,2.5) if fin else ()));m['v']=P.astype(np.float32);m['n']=normale(P,m['f']).astype(np.float32);print('ocol',i,sd,'patrundere %.1f -> %.1f mm, mutat cel mult %.1f'%(a,b,c),flush=True)
    # umflatura lombara: maduva, canalul, radacinile, coada de cal, ligamentele, arterele spinale si sacul dural
    import umflatura as U
    vl=lambda P,F:abs(np.einsum('ij,ij->i',P[F[:,0]],np.cross(P[F[:,1]],P[F[:,2]])).sum()/6)
    for j,s_ in ST.items():
        if not (s_['f']=='maduva' or re.match('canalis-centralis|dura-mater-spinalis|radices-(anteriores|posteriores)-nervorum|cauda-equina$|arteria-spinalis|ligamentum-denticulatum',j)): continue
        k=(s_['la'],L.get(s_['s'],'m'));r=O.get(k) or ultima(*k,REP);v=np.asarray(r['v'],float);f=np.asarray(r['f'],np.int64);q=U.phi(v);m=np.abs(q-v).max(1)>1e-4
        if not m.any(): continue
        n=np.asarray(r['n'],float).copy() if r.get('n') is not None else normale(v,f);a=np.where(np.abs(n[:,:1])<.7,[[1.,0,0]],[[0,1.,0]]);t1=np.cross(n,a);t1/=np.linalg.norm(t1,axis=1)[:,None];t2=np.cross(n,t1);e=.02;n2=np.cross(U.phi(v+e*t1)-q,U.phi(v+e*t2)-q);n2/=np.linalg.norm(n2,axis=1).clip(1e-12)[:,None];n2*=np.sign((n2*n).sum(1))[:,None];n[m]=n2[m]
        O[k]=dict(v=q.astype(np.float32),f=f,n=n.astype(np.float32),ao=r.get('ao') if r.get('ao') is not None else np.ones(len(v),np.float32))
        if s_.get('vol'):
            V0,V1=vl(v,f),vl(q,f)
            if s_['g']=='ms': h=np.linspace(v[:,1].min(),v[:,1].max(),40);a_=np.interp(h,U.YN[U._o],U.AN[U._o]);V0,V1=a_.sum(),(a_*U.K(h)**2).sum() # segmentele nu au capace: aria sectiunii, adunata pe inaltime
            b=[float(x) for x in (r.get('vol'),(_B0.get((k[0].replace(')',''),k[1])) or {}).get('vol')) if x];O[k]['vol']=float((b[0] if b else V0)*V1/V0);print('volum',j,'%.0f -> %.0f'%(b[0] if b else V0,O[k]['vol']))
    json.dump(U.niveluri(),open(W+'site/data/maduva-sectiuni.json','w'),separators=(',',':'))
    for m in O.values(): m.pop('msk',None)
    pickle.dump(O,open(W+'out/'+REP+'.pkl','wb'));print(len(O),'forme')
