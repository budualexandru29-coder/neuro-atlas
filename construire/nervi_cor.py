# Corecteaza legaturile nervilor si ale vaselor din modelul de referinta -> out/rep_zu_nervi.pkl
# 1. plexul brahial: fasciculele lateral si medial (lipseau), radacinile nervului median, originea nervului axilar, a musculocutanatului si diviziunea posterioara a trunchiului inferior
# 2. ramurile care se opreau la cativa milimetri de trunchiul lor primesc bucata lipsa. Porneste de la datele din ATLAS
import sys,os,re,pickle;sys.path.insert(0,'/home/user/w/scripts')
import numpy as np
from citire import S,ia
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from scipy.interpolate import CubicSpline
W='/home/user/w/';I={s['id']:s for s in S};SI={'s':'l','d':'r'};G={};un=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9)
def geo(i):
    if i not in G: P,f=ia(I[i]);G[i]=(P,f,normale(P,f))
    return G[i]
def normale(P,f): c=np.cross(P[f[:,1]]-P[f[:,0]],P[f[:,2]]-P[f[:,0]]);u,iv=np.unique(P.round(3),axis=0,return_inverse=True);iv=iv.ravel();n=np.zeros_like(u);[np.add.at(n,iv[f[:,k]],c) for k in range(3)];return un(n)[iv]
def tub(pts,r0,r1,k=10,pas=1.): # tub neted prin puncte, cu capete rotunjite
    p=np.asarray(pts,float);t=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))];n=max(3,int(np.ceil(t[-1]/pas))+1);q=np.linspace(0,t[-1],n);C=CubicSpline(t,p,bc_type='natural')(q) if len(p)>2 else p[0]+(p[1]-p[0])*(q/t[-1])[:,None];r=r0+(r1-r0)*q/t[-1]
    T=un(np.gradient(C,axis=0));u=un(np.cross(T[0],[0,0,1.] if abs(T[0,2])<.9 else [1.,0,0]));V=[];N=[]
    caps=[(-1,.95,.3),(-1,.7,.72)],[(1,.7,.72),(1,.95,.3)];rin=[(0,a,b) for _,a,b in caps[0]]+[(j,0,1) for j in range(n)]+[(n-1,a,b) for _,a,b in caps[1]]
    U=[u]
    for j in range(1,n): u=un(u-T[j]*(u@T[j]));U.append(u)
    for m,(j,a,b) in enumerate(rin):
        e=-1 if m<2 else 1;x=U[j];y=np.cross(T[j],x);an=np.arange(k)*2*np.pi/k;d=np.cos(an)[:,None]*x+np.sin(an)[:,None]*y;V.append(C[j]+T[j]*e*a*r[j]+d*b*r[j]);N.append(un(d*b+T[j]*e*a))
    m=len(rin);V=np.concatenate(V+[[C[0]-T[0]*r[0]],[C[-1]+T[-1]*r[-1]]]);N=np.concatenate(N+[[-T[0]],[T[-1]]]);F=[]
    for a in range(m-1):
        for b in range(k): c=(b+1)%k;F+=[(a*k+b,a*k+c,(a+1)*k+b),(a*k+c,(a+1)*k+c,(a+1)*k+b)]
    for b in range(k): c=(b+1)%k;F+=[(m*k,c,b),((m-1)*k+b,(m-1)*k+c,m*k+1)]
    F=np.array(F)
    if (np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]])*N[F].sum(1)).sum()<0: F=F[:,::-1]
    return V,F,N
def adauga(i,t): P,f,n=geo(i);G[i]=(np.r_[P,t[0]],np.r_[f,t[1]+len(P)],np.r_[n,t[2]]);SCH.add(i)
def taie_sus(i,y): # scoate partea de deasupra lui y; intoarce capatul ramas (centru, raza)
    P,f,n=geo(i);f=f[(P[f][:,:,1]<=y).all(1)];u,iv=np.unique(f,return_inverse=True);P,n=P[u],n[u];f=iv.reshape(-1,3);G[i]=(P,f,n);SCH.add(i);return sect(P,P[:,1].max()-.05)
def sect(P,y,l=1.5): q=P[np.abs(P[:,1]-y)<l];q=q if len(q)>3 else P[np.argsort(np.abs(P[:,1]-y))[:8]];c=(q.max(0)+q.min(0))/2;return c,float(np.median(np.linalg.norm((q-c)[:,[0,2]],axis=1)))
def capat(P,sus=True): j=(P[:,1].argmax() if sus else P[:,1].argmin());q=P[np.linalg.norm(P-P[j],axis=1)<2.6];return q.mean(0)
SCH=set();NOI=[]
for sd in 'sd':
    i=lambda n:n+'-'+sd;sg=1 if sd=='s' else -1
    fp=geo(i('fasciculus-posterior-plexus-brachialis'))[0];A0,A1=capat(fp),capat(fp,False);rc=float(np.percentile(np.linalg.norm(np.cross(fp-A0,un(A1-A0)),axis=1),60))
    B0=capat(geo(i('divisio-anterior-trunci-superioris-plexus-brachialis'))[0],False);D0=capat(geo(i('divisio-posterior-trunci-inferioris-plexus-brachialis'))[0]);C0=capat(geo(i('nervus-ulnaris'))[0]);B1=B0+(A1-A0)*.95;print(sd,'A',A0.round(),A1.round(),'B',B0.round(),B1.round(),'C',C0.round(),'D',D0.round(),'raza',round(rc,2))
    # diviziunea posterioara a trunchiului inferior intra in fasciculul posterior
    t=tub([D0,(D0+A0)/2+[0,0,-1.],A0],rc*.85,rc*.8);G[i('divisio-posterior-trunci-inferioris-plexus-brachialis')]=t;SCH.add(i('divisio-posterior-trunci-inferioris-plexus-brachialis'))
    # nervul axilar pleaca din fasciculul posterior
    a,r=taie_sus(i('nervus-axillaris'),1356);b,_=sect(geo(i('nervus-axillaris'))[0],a[1]-5);adauga(i('nervus-axillaris'),tub([A1,(A1+a)/2+[sg*1.,0,-2.5],a+(a-b)*.15,a+(b-a)*.4],r,r))
    # fasciculul medial: primii 16 mm de dupa trunchiul inferior; nervul ulnar il continua
    c,r=taie_sus(i('nervus-ulnaris'),C0[1]-15);med=tub([C0,(C0+c)/2,c],rc,rc)
    lat=tub([B0,(B0+B1)/2,B1],rc,rc)
    # nervul median: doua radacini, din fasciculul lateral si din cel medial
    m,rm=taie_sus(i('nervus-medianus'),1358);mj,_=sect(geo(i('nervus-medianus'))[0],m[1]-6);jos=m+(mj-m)*.4
    adauga(i('nervus-medianus'),tub([B1,B1*.45+m*.55+[sg*.8,0,.6],m,jos],rm*.8,rm*.95));adauga(i('nervus-medianus'),tub([c,c*.45+m*.55+[0,0,1.2],m,jos],rm*.8,rm*.95))
    # nervul musculocutanat: din fasciculul lateral, lateral de median
    P=geo(i('nervus-musculocutaneus'))[0];u=capat(P);u2,ru=sect(P,u[1]-6);md=lambda y:sect(geo(i('nervus-medianus'))[0],y)[0];w1,w2=md(1350)+[sg*5,0,1.5],md(1330)+[sg*5.5,0,3.];adauga(i('nervus-musculocutaneus'),tub([B1,w1,w2,u,u+(u2-u)*.4],ru,ru))
    for la,ro,t,nota in(('Fasciculus lateralis plexus brachialis','Fascicul lateral al plexului brahial',lat,'Se formează din diviziunile anterioare ale trunchiurilor superior și mijlociu (C5-C7), lateral de artera axilară. Din el pleacă nervul musculocutanat, nervul pectoral lateral și rădăcina laterală a nervului median.'),('Fasciculus medialis plexus brachialis','Fascicul medial al plexului brahial',med,'Continuă diviziunea anterioară a trunchiului inferior (C8-T1), medial de artera axilară. Din el pleacă nervul ulnar, rădăcina medială a nervului median, nervul pectoral medial și nervii cutanați mediali ai brațului și antebrațului.')):
        NOI.append(dict(key=la,la=la,ro=ro,g='pb',side=SI[sd],src='X',fid='P',v=t[0],f=t[1],n=t[2],nota=nota,ao=None))
# ---- ramuri neatasate ----
PAR={'nervus-subscapularis-inferior':'fasciculus-posterior|nervus-axillaris|nervus-radialis','nervus-plantaris-medialis':'nervus-tibialis','nervus-interosseus-anterior-antebrachii':'nervus-medianus','nervus-cutaneus-dorsalis-medialis-pedis':'nervus-fibularis-superficialis','rami-digitales-palmares-proprii-nervi-mediani':'rami-digitales-palmares-communes-nervi-mediani','rami-musculares-nervi-ulnaris':'nervus-ulnaris','rami-musculares-nervi-mediani':'nervus-medianus','rami-musculares-nervi-radialis':'nervus-radialis','nervus-cutaneus-brachii-lateralis-inferior':'nervus-radialis','ramus-palmaris-nervi-ulnaris':'nervus-ulnaris','ramus-communicans-suralis-nervi-fibularis-communis':'nervus-fibularis-communis','rami-digitales-dorsales-nervi-radialis':'ramus-superficialis-nervi-radialis','ganglia-trunci-sympathici':'truncus-sympathicus','nervi-sympathici':'truncus-sympathicus|ganglia-trunci-sympathici','rami-striati-laterales-distales':'arteria-cerebri-media-pars-sphenoidalis','rami-striati-laterales-proximales':'arteria-cerebri-media-pars-sphenoidalis|arteria-cerebri-anterior-pars-precommunicalis','arteria-prefrontalis':'arteria-sulci-precentralis|arteria-cerebri-media-pars-(insul|operc)','vena-jugularis-interna':'sinus-sigmoideus|sinus-petrosus-inferior','sinus-intercavernosus-anterior':'sinus-cavernosus','ramus-profundus-nervi-ulnaris':'nervus-ulnaris|ramus-superficialis-nervi-ulnaris','nervus-interosseus-posterior-antebrachii':'ramus-profundus-nervi-radialis'}
RET={'nervi':['nc','pr','pc','pb','pi','pl','ps','sy'],'artere':['ar'],'vene':['vn']};SAR=re.compile('arteria-meningea-media|arteria-spinalis-(post|anterior-truncus)|ganglia-spinalia|radices|cauda')
def comp(P,f): u,iv=np.unique(P.round(2),axis=0,return_inverse=True);F=iv.ravel()[f];k,l=connected_components(coo_matrix((np.ones(len(F)*2),(F[:,:2].T.ravel(),F[:,1:].T.ravel())),shape=(len(u),)*2),directed=False);return [u[l==q] for q in range(k)]
def raza(Q,p): q=Q[np.linalg.norm(Q-p,axis=1)<1.6];c=q.mean(0);return c,float(np.clip(np.median(np.linalg.norm(q-c,axis=1)),.22,1.6))
TR=['ms','bs','di','ey','er'];FIXE=np.concatenate([ia(s)[0] for s in S if s['g'] in TR and not s.get('ln') and s['g']!='di' or s['id']=='chiasma-opticum'])
for nume,gr in RET.items():
    for tura in range(6):
        C=[]
        for s in S:
            if s['g'] in gr and not s.get('ln'): C+=[(s['id'],q) for q in comp(*geo(s['id'])[:2])]
        if nume=='nervi': C+=[(r['la'],r['v']) for r in NOI]
        X=np.concatenate([c[1] for c in C]);w=np.repeat(np.arange(len(C)),[len(c[1]) for c in C]);T=cKDTree(X);pr=T.query_pairs(1.1,output_type='ndarray');nn,lab=connected_components(coo_matrix((np.ones(len(pr)),(w[pr[:,0]],w[pr[:,1]])),shape=(len(C),)*2),directed=False)
        sz=np.bincount(lab,[np.linalg.norm(np.ptp(c[1],axis=0)) for c in C]);LW=lab[w];fac=0
        for q in np.argsort(sz):
            if q==sz.argmax(): continue
            J=np.where(lab==q)[0];ids=[C[k][0] for k in J]
            if all(SAR.match(x) for x in ids): continue
            if nume=='nervi' and cKDTree(FIXE).query(X[LW==q])[0].min()<1.1: continue # prins direct de trunchi, maduva sau organ
            best=None
            for k in J:
                i=C[k][0]
                if i not in I: continue
                b=re.sub('-[sd]$','',i);sd=i[-1] if i[-2:] in('-s','-d') else '';ok=[m for m in range(len(C)) if lab[m]!=q and (C[m][0]==i or (b in PAR and re.fullmatch('(%s).*'%PAR[b],C[m][0]) and (not sd or C[m][0].endswith('-'+sd))))]
                if not ok: continue
                Y=np.concatenate([C[m][1] for m in ok]);d,j=cKDTree(Y).query(C[k][1]);a=d.argmin()
                if best is None or d[a]<best[0]: best=(d[a],i,C[k][1],C[k][1][a],Y,Y[j[a]])
            if best is None or best[0]>9: tura==0 and print('NEATINS',round(sz[q]),ids[:3],None if best is None else round(best[0],1));continue
            d,i,Q,p,Y,y=best;c0,r0=raza(Q,p);c1,r1=raza(Y,y);v=un(c1-c0);adauga(i,tub([c0-v*.4,c1+v*.1],r0,min(r0,r1)*.95,k=8));fac+=1;print(nume,tura,i,'gol',round(d,1),'raza',round(r0,2),'@',p.round().astype(int).tolist())
        if not fac: break
P=geo('sinus-intercavernosus-anterior')[0] # sinusul intercavernos anterior leaga cele doua sinusuri cavernoase
for sd in 'sd':
    Y=geo('sinus-cavernosus-'+sd)[0];d,j=cKDTree(Y).query(P);a=d.argmin()
    if d[a]>1: c0,r0=raza(P,P[a]);c1,_=raza(Y,Y[j[a]]);adauga('sinus-intercavernosus-anterior',tub([c0,c1],r0,r0,k=8));print('intercavernos',sd,d[a].round(1))
R={(I[i]['la'].replace(')',''),SI.get(I[i]['s'],'m')):dict(v=G[i][0],f=G[i][1],n=G[i][2]) for i in SCH}
R['noi']=NOI;pickle.dump(R,open(W+'out/rep_zu_nervi.pkl','wb'));pickle.dump(G,open('/tmp/au/G.pkl','wb'));print('structuri schimbate',len(SCH),'noi',len(NOI))
