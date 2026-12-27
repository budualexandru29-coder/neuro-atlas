# Forme 3D aduse la taieturi dupa a saisprezecea verificare (dupa parti_forme.py): python3 forme_pline.py VOLUM_0,5mm.npy [cheie...] -> out/rep_zzzzzz_zj_pline.pkl
#   din eticheta de 0,2 mm: substanta perforata anterioara, claustrul, capsulele externa si extrema (locurile redesenate); nucleul reticular fara carligul de sub talamus; partea retrolenticulara fara putamen;
#   capsula interna intreaga = cele patru parti ale ei la un loc; cele doua segmente ale palidului taiate din acelasi contur, cu o singura suprafata intre ele; hipotalamusul oprit in spatele corpilor mamilari;
#   lama terminala: structura noua (out/rep_zzzzzz_zec_lamina.pkl)
import scipy.sparse as sp;import sys;VOL=sys.argv[1];CE=sys.argv[2:];import parti_forme as PF;from parti_forme import *;PF.REP=REP='rep_zzzzzz_zj_pline'
MA=' (massa alba';MA_='-massa-alba-';import re;from scipy.ndimage import binary_fill_holes
def grila(lo,hi,m=2.5): lo=np.asarray(lo,float)-m;q=np.round((lo-OU)/H).astype(int);o=OU+q*H;n=np.ceil((np.asarray(hi,float)+m-o)/H).astype(int);return o,n,[o[c]+H*np.arange(n[c]) for c in range(3)]
def etic(ax): V=np.load(VOL,mmap_mode='r');return N['membrane'](np.asarray(V[np.ix_(*[np.clip(np.round((ax[c]-OA[c])*2).astype(int),0,V.shape[2-c]-1) for c in(2,1,0)])]).copy(),ax)
nr=lambda i:N['ID'].index(i)
def mare(B,f=None): j,c=label(B,np.ones((3,3,3)));w=np.bincount(j.ravel());w[0]=0;return j==w.argmax() if f is None else (w>=f*w.max())[j]
def forma(B,o,r,sig=.35,tri=.1,mn=3000):
    m=plasa(B,o,H,sig,tri,max(len(r['f']) if len(r['f'])<30000 else 0,mn));v=ap(T,np.asarray(m['v'],float));Q=np.linalg.inv(np.asarray(T)[:3,:3]);N_=np.asarray(m['n'],float)@Q;N_/=np.maximum(np.linalg.norm(N_,axis=1,keepdims=True),1e-9);t_=np.asarray(m['f'],np.int64)
    if (np.cross(v[t_[:,1]]-v[t_[:,0]],v[t_[:,2]]-v[t_[:,0]])*N_[t_[:,0]]).sum()<0: t_=t_[:,::-1]
    d=dict(v=v.astype(np.float32),f=t_,n=N_.astype(np.float32),vol=round(float(B.sum()*H**3)));j=cKDTree(np.asarray(r['v'],float)).query(v)[1]
    for a in('ao','dist','lim'):
        if r.get(a) is not None and len(np.shape(r[a])): d[a]=np.asarray(r[a])[j]
    return d
def plin(la,l,o,n,rep=REP): r=ultima(la,l,rep);v,f=r['inch'] if r.get('inch') is not None else (r['v'],r['f']);return umple(ap(Ti,np.asarray(v,float)),np.asarray(f,np.int64),o,n,H)
S_=lambda m:round(float(m.sum()*H**3))
def cutie_(*rr): p=np.concatenate([ap(Ti,np.asarray(r['v'],float)) for r in rr]);return p.min(0),p.max(0)
def perforata(l):
    g='sd'['lr'.index(l)];r=ultima('Substantia perforata anterior',l,REP);s=-1 if g=='s' else 1;x=sorted((s*4.,s*34.));o,n,ax=grila((x[0],-9,-24),(x[1],14,-7),1.);L=etic(ax);E=L==nr('substantia-perforata-anterior-'+g);v0=S_(E);E=e(e(~E)<=.8)>.8;E=mare(e(~(e(E)>1.))<=1.02);B=gf(E.astype(np.float32),3.5)>.47;B=mare(B);return {('Substantia perforata anterior',l):forma(B,o,r,.5,.12)},f'perforata {g} eticheta {v0} -> {S_(B)}'
def reticular(l):
    g='sd'['lr'.index(l)];r=ultima('Nucleus reticularis thalami',l,REP);lo,hi=cutie_(r);o,n,ax=grila(lo,hi,1.);U=umple(ap(Ti,np.asarray(r['v'],float)),np.asarray(r['f'],np.int64),o,n,H);E=etic(ax)==nr('nucleus-reticularis-thalami-'+g);Z=ax[2][:,None,None];B=U&~((e(~E)>.5)&(Z<-5.2))&~(Z<-8.2)
    lat=e(~(e(B.any(2)[:,:,None].repeat(3,2))>1.5))[:,:,1:2]<=1.6;B&=lat|(Z>-3.);B=np.where(Z<-3.5,e(~(e(B)>.35))<=.37,B)&B;B=mare(B);f=gf(B.astype(np.float32),1.5)>.47;B=np.where(Z<-3.,f,B);B=mare(B);return {('Nucleus reticularis thalami',l):forma(B,o,r,.3,.1,9000)},f'reticular {g} {S_(U)} -> {S_(B)}' # limbile mai inguste de 3 mm de sub marginea de jos a foii se scot
def retrolent(l):
    k='Capsula interna, pars retrolentiformis'+MA;g='sd'['lr'.index(l)];r=ultima(k,l,REP);lo,hi=cutie_(r);o,n,ax=grila(lo-1,hi+1,1.);U=umple(ap(Ti,np.asarray(r['v'],float)),np.asarray(r['f'],np.int64),o,n,H);E=etic(ax)==nr('capsula-interna-pars-retrolentiformis-massa-alba-'+g);P=plin('Putamen',l,o,n)|plin('Globus pallidus lateralis',l,o,n)|plin('Nucleus reticularis thalami',l,o,n);v0=S_(U&P)
    E=e(~(e(E)>.4))<=.42;E=e(e(~E)<=.5)>.5;d=lambda m:np.clip(e(m)-e(~m),-4,4);B=gf(d(E),3.)>0;B&=~(e(~P)<=.1);B=mare(e(~(e(B)>.9))<=.95);B=gf(d(B),2.)>0;B&=~P;q=forma(B,o,r,.35,.1,6000);return {(k,l):q},f'retrolenticulara {g} {S_(U)} -> {S_(B)}, in putamen {v0} -> {S_(B&P)}'
def capsula(l): # intregul = cele patru parti, cu cusaturile dintre ele inchise
    g='sd'['lr'.index(l)];K=['Capsula interna, '+a+MA for a in('crus anterius','genu','crus posterius','pars retrolentiformis')];r=ultima('Capsula interna',l,REP);Q=[GATA.get((k,l)) or ultima(k,l,REP) for k in K];lo,hi=cutie_(*Q);o,n,ax=grila(lo,hi,1.5);B=np.zeros(n[::-1],bool)
    for q in Q: B|=umple(ap(Ti,np.asarray(q['v'],float)),np.asarray(q['f'],np.int64),o,n,H)
    v0=S_(B);E=np.isin(etic(ax),[k for k,i in enumerate(N['ID']) if i.startswith(('capsula-interna-','pontes-grisei')) and i.endswith('-'+g)]);B|=(e(~(e(E)>1.2))<=1.22)&(e(~B)<=1.5);C=e(e(~B)<=1.2)>1.2
    P=np.zeros_like(B)
    for a in('Putamen','Globus pallidus lateralis','Globus pallidus medialis','Nucleus caudatus','Thalamus','Nucleus reticularis thalami'): q=GATA.get((a,l)) or ultima(a,l,REP);P|=umple(ap(Ti,np.asarray(q['v'],float)),np.asarray(q['f'],np.int64),o,n,H)
    B|=C&~P;B=gf(np.clip(e(B)-e(~B),-3,3),3.)>0;B&=~(P&(e(P)>.15));B=mare(e(~(e(B)>.5))<=.52);B=np.where(e(~P)<.8,B,gf(B.astype(np.float32),2.5)>.5)&~(P&(e(P)>.15));B=mare(B);return {('Capsula interna',l):forma(B,o,r,.35,.12,14000)},f'capsula interna {g}: partile {v0} -> intreaga {S_(B)}'
def inchide(B,ax,hw=.34,r=1.,zb=None): # foaie asezata pe directia x: gaurile si crestaturile mai mici de 2r se umplu la x-ul marginii, iar locurile mai subtiri de 0,7 mm primesc aceasta grosime
    pr=B.any(2);nr_=B.sum(2);m=np.where(pr,(B*ax[0]).sum(2)/np.maximum(nr_,1),0);rar=pr&(nr_*H<1.6);t=gf(np.where(rar,m,0),4.)/np.maximum(gf(rar.astype(float),4.),1e-6);F_=binary_fill_holes(e(~pr)<=r);F_=e(F_)>r
    if zb is not None: G_=gf(F_.astype(np.float32),4.5)>.5;F_=np.where(zb,G_,F_);B=B&~(zb&~G_)[:,:,None];pr=B.any(2) # conturul foii, rotunjit in jurul locului redesenat
    gol=(F_|binary_fill_holes(pr))&~pr;j,c=label(gol);w=np.bincount(j.ravel())*H*H;w[0]=0;gol&=(w<30)[j];zona=(gol|(pr&(nr_*H<.7)))&(gf(rar.astype(float),4.)>.02)
    ob=np.sqrt(1+np.gradient(gf(t,2.),H,axis=0)**2);return B|(zona[:,:,None]&(np.abs(ax[0]-t[:,:,None])<=(hw*np.clip(ob,1,1.8))[:,:,None])),round(gol.sum()*H*H,1)
def foi(l): # claustrul si capsulele de langa el: eticheta in locurile redesenate; in rest forma, cu gaurile inchise
    g='sd'['lr'.index(l)];R_=[('Claustrum','claustrum-'+g),('Capsula externa'+MA,'capsula-externa-massa-alba-'+g),('Capsula extrema'+MA,'capsula-extrema-massa-alba-'+g)];Q=[ultima(a,l,REP) for a,_ in R_];lo,hi=cutie_(*Q);o,n,ax=grila(lo-1,hi+1,1.5);L=etic(ax);Z,Y,X=np.meshgrid(ax[2],ax[1],ax[0],indexing='ij')
    bx=(Y<-12.8)&(Y>-21.6)&(Z>-6.5)&(Z<9.) if g=='s' else (Y>4.)&(Y<21.6)&(Z<-2.8)&(Z>-13.6);F={};t='foi '+g;d=lambda m:np.clip(e(m)-e(~m),-2,2);CL=None;PU=plin('Putamen',l,o,n)
    for (a,i),r in zip(R_,Q):
        U=umple(ap(Ti,np.asarray(r['v'],float)),np.asarray(r['f'],np.int64),o,n,H);E=L==nr(i);cl=a=='Claustrum';sch=e(~bx)<1.4;f=gf(d(np.where(bx,E,U)),1.3)>-.06;B=np.where(sch,f,U)
        if 'externa' in a: B&=~((Z<-12.6)&(e(~E)>.5)&~bx)
        B=mare(B,.05);b2=bx.any(2);B,gm=inchide(B,ax,r=1. if cl else 1.6,zb=e(~b2)<2.5)
        if cl: CL=B=mare(B)
        else: B&=~(CL&(e(CL)>.1)&sch);B&=~(PU&(e(PU)>.7)&sch);B=mare(e(e(~B)<=.4)>.4,.3);B,_=inchide(B,ax,hw=.45)
        F[a,l]=forma(B,o,r,.28,.05,14000 if cl else 12000);t+=f' | {i[:-2]} {S_(U)} -> {S_(B)} (eticheta {S_(E)}) goluri {gm} mm2'
    return F,t
def palid(l): # o singura suprafata intre segmentul lateral si cel medial
    import neted as NT;h=NT.h;K=['Globus pallidus lateralis','Globus pallidus medialis'];Rr=[ultima(a,l,REP) for a in K];PP=[ap(Ti,np.asarray(r['v'],float)) for r in Rr];pc=np.concatenate(PP);o=pc.min(0)-5;n=np.ceil((pc.max(0)+5-o)/h).astype(int);n+=n%2;Mk=[NT.umple(p,np.asarray(r['f'],np.int64),o,n,h) for p,r in zip(PP,Rr)];com=(Mk[0]&Mk[1]).sum()*h**3;Mk[0]&=~Mk[1]
    ax=[o[a]+h*(np.arange(n[a])+.5) for a in range(3)];sd='sd'['lr'.index(l)];L=etic(ax);ad=(L==ID.index('globus-pallidus-lateralis-'+sd))&~Mk[0]&~Mk[1];ad=NT.E(~(NT.E(ad)>.4))<=.5;ad&=~(NT.E(Mk[0]|Mk[1]|ad)<=0);Mk[0]|=ad;v_ad=ad.sum()*h**3 # marginea pe care sectiunile o au deja
    B=Mk[0]|Mk[1];B=NT.E(NT.E(~B)<=.6)>.6;j,c=label(B);w=np.bincount(j.ravel());w[0]=0;B=j==w.argmax();phi=NT.net(B,.45,1)
    if v_ad>10: d_=NT.E(~ad);z=NT.E(NT.E(~B)<=1.5)>1.5;f2=NT.net(B|(z&(d_<2.5)),1.3,2);w_=np.clip((4.5-d_)/2.5,0,1);w_=w_*w_*(3-2*w_);phi=phi*(1-w_)+f2*w_ # unde s-a adaugat margine din sectiuni, suprafata se netezeste mai mult
    nm=['globus-pallidus-lateralis','globus-pallidus-medialis'];O_,_,_,_=NT.parti(nm,[m&B for m in Mk],phi,.8,2,o,2);F={};Q=np.linalg.inv(np.asarray(T)[:3,:3])
    for a,i,r in zip(K,nm,Rr):
        m=O_[i];v=ap(T,np.asarray(m['v'],float));N_=np.asarray(m['n'],float)@Q;N_/=np.maximum(np.linalg.norm(N_,axis=1,keepdims=True),1e-9);t_=np.asarray(m['f'],np.int64)
        if (np.cross(v[t_[:,1]]-v[t_[:,0]],v[t_[:,2]]-v[t_[:,0]])*N_[t_[:,0]]).sum()<0: t_=t_[:,::-1]
        F[a,l]=dict(v=v.astype(np.float32),f=t_,n=N_.astype(np.float32),vol=round(float(m['vol'])),ao=np.asarray(r['ao'])[cKDTree(np.asarray(r['v'],float)).query(v)[1]])
        if r.get('dist') is not None: F[a,l]['dist']=np.asarray(m['d'],np.float32) if 'd' in m else np.asarray(r['dist'])[cKDTree(np.asarray(r['v'],float)).query(v)[1]]
    return F,f'palid {l} adaugat {v_ad:.0f} mm3, comun inainte {com:.0f} mm3; '+str({a:(r.get("vol"),F[a,l]["vol"]) for a,r in zip(K,Rr)})
def in_hip(a,l,ax): # hotarele hipotalamusului: in spate capatul corpilor mamilari, lateral marginea palidului; corpul mamilar se opreste la capsula lui
    X=ax[0][None,None,:];Y=ax[1][None,:,None];Z=ax[2][:,None,None];k=(Y>-12.6-(Z+9)/8)&((np.abs(X)<9.5+.12*np.clip(Y+2,0,9)))
    if a=='Corpus mammillare': x=np.abs(X);k=k&((x<=2.6)|(((x-2.6)/2.75)**2+((Y+8.1)/3.6)**2+((Z+14.5)/3.)**2<=1))
    return k
def taie_hip(a,l):
    r=ultima(a,l,REP);lo,hi=cutie_(r);o,n,ax=grila(lo,hi,1.);U=umple(ap(Ti,np.asarray(r['v'],float)),np.asarray(r['f'],np.int64),o,n,H);k=in_hip(a,l,ax);B=U&k;w=e(k)<1.6;f=gf(B.astype(np.float32),2.5 if U.sum()*H**3>90 else 1.6)>.48;B=np.where(w,f,B)
    if a=='Hypothalamus': z=np.abs(ax[0][None,None,:])<3.2;B&=~z|(e(~(e(B)>1.1))<=1.15)
    return r,o,n,ax,U,mare(B,.25)
def hipotalamus(t):
    a,l=t;r,o,n,ax,U,B=taie_hip(a,l)
    if S_(U&~B)<=1: return {},f'{a} {l} {S_(U)} (ramane)'
    d=forma(B,o,r,.3,.06,min(6000,max(len(r['f']),1500)))
    if r.get('vol') is None: d.pop('vol') # cifra din fisa ramane cea a atlasului de origine; regiunile o iau din forma (pack)
    return {(a,l):d},f'{a} {l} {S_(U)} -> {S_(B)}'
def hip_intreg(_): # intregul = cele doua jumatati, unite prin podeaua ventriculului III (tuberul cinereu si corpii mamilari); ventriculul ramane gol
    Q=[taie_hip('Hypothalamus',l) for l in 'lr'];M=[taie_hip('Corpus mammillare',l) for l in 'lr'];r=ultima('Hypothalamus','m',REP);lo=np.min([q[1] for q in Q+M],0);hi=np.max([q[1]+q[2]*H for q in Q+M],0);lo[2]=min(lo[2],-24.5);o,n,ax=grila(lo,hi,1.);B=np.zeros(n[::-1],bool)
    for q in Q+M: a=np.round((q[1]-o)/H).astype(int);b=q[5];B[a[2]:a[2]+b.shape[0],a[1]:a[1]+b.shape[1],a[0]:a[0]+b.shape[2]]|=b
    L=etic(ax);K=[k for k,i in enumerate(ID) if i.startswith(('hypothalamus','corpus-mammillare')) or 'hypothalami' in i or i.startswith(('nucleus-tuberomam','nucleus-supraopt','area-hypothal'))];X=ax[0][None,None,:];Y=ax[1][None,:,None];Z=ax[2][:,None,None];V3=(L==nr('ventriculus-tertius'));pod=np.isin(L,K)&(np.abs(X)<4.5)&(Z<-9.)&in_hip('','',ax);S0=S_(B);C=B|pod;pj=(np.abs(X)<4)&(Z<-9);C|=(e(e(~C)<=1.3)>1.3)&pj;B=C&~(V3&(e(V3)>.15)&(Z>-19.));B=e(~(e(B)>.7))<=.75;B=gf(B.astype(np.float32),2.)>.5;B=mare(B);return {('Hypothalamus','m'):forma(B,o,r,.35,.08,9000)},f'Hypothalamus intreg {r.get("vol")} -> {S_(B)} (jumatatile {S0})'
def cenusiu(_): # structura noua: cenusiul periventricular din spatele hipotalamusului
    REZ=[]
    for l in 'lr':
        g='sd'['lr'.index(l)];s=-1 if g=='s' else 1;x=sorted((s*-1.,s*8.));o,n,ax=grila((x[0],-25,-14),(x[1],-10,1),1.);E=mare(etic(ax)==nr('substantia-grisea-periventricularis-'+g));B=gf(np.clip(e(E)-e(~E),-2,2),1.5)>0;B=mare(B);r=dict(v=np.zeros((1,3)),f=[]);d=forma(B,o,r,.35,.06,3000)
        REZ.append(dict(src='E',key='GPV',side=l,ro='Substanța cenușie periventriculară',la='Substantia grisea periventricularis',g='di',c='#c98f86',fid='S',vol=S_(B),nota='Peretele cenușiu al ventriculului III din spatele corpilor mamilari, continuat în jos cu substanța cenușie din jurul apeductului. Ține de diencefal, nu de hipotalamus. Face parte din calea care frânează durerea; aici se pot așeza electrozi de stimulare pentru durerea cronică.',ao=None,v=d['v'],f=d['f'],n=d['n']))
    f=W+'out/rep_zzzzzz_zec_lamina.pkl';L=pickle.load(open(f,'rb'))['noi'][:1];pickle.dump(dict(noi=L+REZ),open(f,'wb'));return {},'cenusiu periventricular '+str([(q['side'],q['vol'],len(q['f'])) for q in REZ])
def punti(l): # puntile cenusii citite de pe scanare (margini.py), in locul firelor de grosime egala
    g='sd'['lr'.index(l)];r=ultima('Pontes grisei caudolenticulares',l,REP);s=-1 if g=='s' else 1;x=sorted((s*6.,s*31.));o,n,ax=grila((x[0],-25,-10),(x[1],29,25),0.);B=etic(ax)==nr('pontes-grisei-caudolenticulares-'+g);j,c=label(B,np.ones((3,3,3)));w=np.bincount(j.ravel())*H**3;w[0]=0;B=(w>1.5)[j];q=forma(gf(B.astype(np.float32),.9)>.4,o,r,.2,.03,30000);return {('Pontes grisei caudolenticulares',l):q},f'punti {g} {r.get("vol")} -> {S_(B)}'
def crus(l): # bratul anterior fara marginea trecuta la caudat
    k='Capsula interna, crus anterius'+MA;g='sd'['lr'.index(l)];r=ultima(k,l,REP);lo,hi=cutie_(r);o,n,ax=grila(lo,hi,1.);U=umple(ap(Ti,np.asarray(r['v'],float)),np.asarray(r['f'],np.int64),o,n,H);C=etic(ax)==nr('nucleus-caudatus-'+g);C=e(~(e(C)>.5))<=.5;m=U&(e(C)>.25);w=e(~m)<1.5;B=U&~m;f=gf(B.astype(np.float32),2.5)>.5;B=mare(np.where(w,f,B));return ({(k,l):forma(B,o,r,.4,.1,8000)} if S_(m)>5 else {}),f'crus anterius {g} {S_(U)} -> {S_(B)}'
def lipeste(t): # forma primeste numai bucatile care ii lipsesc in cutie; in rest ramane neatinsa
    key,l,i,cu=t;r=ultima(key,l,REP);a,b=np.array(cu[0],float),np.array(cu[1],float);lo,hi=cutie_(r);o,n,ax=grila(np.minimum(lo,a),np.maximum(hi,b),1.);U=umple(ap(Ti,np.asarray(r['v'],float)),np.asarray(r['f'],np.int64),o,n,H);E=etic(ax)==nr(i);Z,Y,X=np.meshgrid(ax[2],ax[1],ax[0],indexing='ij');z=(X>a[0])&(X<b[0])&(Y>a[1])&(Y<b[1])&(Z>a[2])&(Z<b[2]);E=e(~(e(E)>.4))<=.4
    d=e(~U);p=(e(~(e(E|U)>.9))<=.95)&E&~U&z;p&=e(~comp(p&(d>.7),1.))<1.2;w=e(~p)<1.4;B=U|p;B=np.where(w,e(e(~B)<=.4)>.4,B);B=mare(np.where(w,gf(B.astype(np.float32),2.)>.5,B));return ({(key,l):forma(B,o,r,.35,.12,len(r['f']))} if S_(p)>5 else {}),f'{i} {S_(U)} + {S_(p)} -> {S_(B)}'
def eticheta(t): txt,x=PF.una(t);return ({x[0]:x[1]} if x else {}),txt
def amigdala(l): # ca parti_forme.amigdala, dar nucleii cortical, medial si aria de tranzitie se iau din taieturi, iar ce a trecut la substanta bazala se scoate din contur
    import neted as NT;h=NT.h;sd='sd'['lr'.index(l)];S=[x for x in json.load(open(W+'site/data/atlas.json'))['structuri'] if x['g']=='am' and x['id'].endswith('-'+sd) and not x['id'].startswith('corpus')];Rr=[ultima(x['la'],l,REP) for x in S];Rw=ultima('Corpus amygdaloideum',l,REP);PP=[ap(Ti,np.asarray(r['v'],float)) for r in Rr+[Rw]];pc=np.concatenate(PP);o=pc.min(0)-6;n=np.ceil((pc.max(0)+6-o)/h).astype(int);n+=n%2;Mk=[NT.umple(p,np.asarray(r['f'],np.int64),o,n,h) for p,r in zip(PP,Rr+[Rw])];U0=np.logical_or.reduce(Mk);Mk=Mk[:-1]
    ax=[o[a]+h*(np.arange(n[a])+.5) for a in range(3)];L=etic(ax);nn=[ID.index(x['id']) for x in S];ia=ID.index('corpus-amygdaloideum-'+sd);BZ=np.isin(L,[ID.index(i+sd) for i in('substantia-alba-basalis-massa-alba-','substantia-perforata-anterior-')]);BZ=NT.E(~(NT.E(BZ)>.3))<=.3;sc=U0&BZ&(ax[2][:,None,None]>-13);md=L==ID.index('nucleus-amygdalae-medialis-'+sd);U0|=NT.E(~(NT.E(md)>.3))<=.35;v0=[round(m.sum()*h**3) for m in Mk];ix=edt_ix(~np.isin(L,nn));Ln=L[tuple(ix)];cand=[k for k,x in enumerate(S) if re.match('nucleus-amygdalae-(corticalis|medialis)|area-transitionis-corticoam',x['id'])]
    B=U0&~sc;B=NT.E(~(NT.E(B)>.6))<=.6;B=NT.E(NT.E(~B)<=.8)>.8;B&=~(NT.E(sc)>.1)|md;j,c=label(B);w=np.bincount(j.ravel());w[0]=0;B=j==w.argmax();z=np.isin(Ln,[nn[k] for k in cand])|np.logical_or.reduce([Mk[k] for k in cand])
    for k in range(len(S)): Mk[k]=np.where(z,Ln==nn[k],Mk[k])&B
    phi=NT.net(B,.7,1);O_,_,_,_=NT.parti([x['id'] for x in S],Mk,phi,.8,3,o,3);O_['w']=NT.intreg(phi,o);F={};Q=np.linalg.inv(np.asarray(T)[:3,:3])
    for x,r in zip(S+[dict(id='w',la='Corpus amygdaloideum')],Rr+[Rw]):
        m=O_[x['id']];v=ap(T,np.asarray(m['v'],float));N_=np.asarray(m['n'],float)@Q;N_/=np.maximum(np.linalg.norm(N_,axis=1,keepdims=True),1e-9);t_=np.asarray(m['f'],np.int64)
        if (np.cross(v[t_[:,1]]-v[t_[:,0]],v[t_[:,2]]-v[t_[:,0]])*N_[t_[:,0]]).sum()<0: t_=t_[:,::-1]
        d_=dict(v=v.astype(np.float32),f=t_,n=N_.astype(np.float32),vol=round(float(m['vol']),1));q=cKDTree(np.asarray(r['v'],float)).query(v)[1];d_['ao']=np.asarray(r['ao'])[q]
        for a in('src','fid','fis'):
            if a in r: d_[a]=r[a]
        if 'd' in m: d_['dist']=np.asarray(m['d'],np.float32)
        F[x['la'],l]=d_
    return F,'amigdala '+sd+' scos '+str(round(sc.sum()*h**3))+' '+str({x['id'][:-2].replace('nucleus-amygdalae-',''):(a,round(O_[x['id']]['vol'])) for x,a in zip(S,v0)})
def lamina(_):
    q=np.load(W+'out/lama_terminala.npz');m=np.pad(q['m'],4);o=q['o']-4*H;k=2;h=H/k;from scipy.ndimage import zoom;m,_=inchide(m.transpose(0,2,1),[o[1]+H*np.arange(m.shape[1])],hw=.42,r=1.2);m=m.transpose(0,2,1);m=e(e(~m)<=.6)>.6;f=gf(m.astype(np.float32),1.);F=zoom(f,k,order=1,grid_mode=True,mode='nearest');o1=o-H/2+h/2;B=gf(F,1.)>.36;j,c=label(B);w=np.bincount(j.ravel());w[0]=0;B=j==w.argmax();p=plasa(B,o1,h,.16,.03,5000);v=ap(T,np.asarray(p['v'],float));Q=np.linalg.inv(np.asarray(T)[:3,:3]);N_=np.asarray(p['n'],float)@Q;N_/=np.maximum(np.linalg.norm(N_,axis=1,keepdims=True),1e-9);t_=np.asarray(p['f'],np.int64)
    if (np.cross(v[t_[:,1]]-v[t_[:,0]],v[t_[:,2]]-v[t_[:,0]])*N_[t_[:,0]]).sum()<0: t_=t_[:,::-1]
    r=dict(src='E',key='LTE',side='m',ro='Lama terminală',la='Lamina terminalis',g='di',c='#d9bfa3',fid='S',vol=round(float(B.sum()*h**3)),nota='Foaia subțire de țesut care închide în față ventriculul III, de la comisura anterioară până la chiasma optică. Este locul unde s-a închis capătul din față al tubului neural. Aici se află organul vasculos, care simte osmolaritatea sângelui.',ao=None,v=v.astype(np.float32),f=t_,n=N_.astype(np.float32))
    f=W+'out/rep_zzzzzz_zec_lamina.pkl';rest=pickle.load(open(f,'rb'))['noi'][1:] if os.path.exists(f) else [];pickle.dump(dict(noi=[r]+rest),open(f,'wb')) # cenusiul periventricular ramane
    return {},f'lama terminala {B.sum()*h**3:.1f} mm3, fete {len(t_)}'
def atinge(F,la,l,vecine): # fata refacuta din etichete se lipeste de vecinii ei: golurile sub 0,9 mm se inchid (dupa netezire ramanea o crapatura fina)
    r=F[la,l];v=np.asarray(r['v'],float).copy();f=np.asarray(r['f'],np.int64);n=np.asarray(r['n'],float);d=np.zeros(len(v))
    for q in vecine:
        m=F.get((q,l)) or ultima(q,l,REP);w=np.asarray(m['v'],float);u=np.asarray(m['n'],float);D,j=cKDTree(w).query(v,k=4);e=((w[j]-v[:,None])*n[:,None]).sum(2);lat=np.sqrt(np.maximum(D**2-e**2,0));g=np.exp(-lat**2/.3)*((u[j]*n[:,None]).sum(2)<-.25);h=(e*g).sum(1)/np.maximum(g.sum(1),1e-9);k=(g.sum(1)>.35)&(h>.03)&(h<.9);d=np.where(k,np.maximum(d,h-.02),d)
    e=np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]];A=sp.csr_matrix((np.ones(2*len(e)),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),(len(v),)*2);A.data[:]=1;g=np.asarray(A.sum(1)).ravel();d1=d.copy()
    for _ in range(10): d1=.5*d1+.5*(A@d1)/np.maximum(g,1)
    v+=d1[:,None]*n;c=np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]);N=np.zeros_like(v)
    for k in range(3): np.add.at(N,f[:,k],c)
    N/=np.maximum(np.linalg.norm(N,axis=1,keepdims=True),1e-9);w=np.clip(d1/.05,0,1)[:,None];N=n*(1-w)+N*w;N/=np.linalg.norm(N,axis=1,keepdims=True);r.update(v=v.astype(np.float32),n=N.astype(np.float32));print('lipit',la,l,(d>0).sum(),'varfuri, cel mult %.2f mm'%d.max())
def ruleaza(t): return globals()[t[0]](t[1])
GATA={}
if __name__=='__main__':
    f=W+'out/'+REP+'.pkl';F=pickle.load(open(f,'rb')) if CE and os.path.exists(f) else {}
    J=[('lamina',0)]+[(a,l) for a in('perforata','reticular','retrolent','foi','palid','punti','crus','amigdala') for l in 'lr']+[('hip_intreg',0)]+[('hipotalamus',t) for t in [(a,l) for l in 'lr' for a in('Hypothalamus','Hypothalamus, regio mammillaris','Hypothalamus, regio tuberalis','Hypothalamus, regio supraoptica','Area hypothalamica lateralis','Nucleus posterior hypothalami','Corpus mammillare','Nucleus supraopticus')]]
    J+=[('eticheta',(a+(MA if m else ''),l,b+(MA_ if m else '-')+'sd'['lr'.index(l)],cu)) for a,b,m,L_,cu in(('Substantia alba basalis','substantia-alba-basalis',1,'lr',None),('Corpus geniculatum laterale','corpus-geniculatum-laterale',0,'lr',None),('Tractus opticus','tractus-opticus',0,'lr',None),('Fasciculus uncinatus','fasciculus-uncinatus',1,'r',(((20,3,-15),(37,22,-2)),))) for l in L_]+[('lipeste',('Nucleus caudatus',l,'nucleus-caudatus-'+g,((x0,4,-9),(x1,27,20)))) for l,g,x0,x1 in(('l','s',-26,-7),('r','d',7,26))]
    with Pool(3) as p:
        for x,t in p.imap(ruleaza,[j for j in J if not CE or j[0] in CE]): print(t,flush=True);F.update(x)
    if not CE or 'cenusiu' in CE: print(cenusiu(0)[1],flush=True)
    if not CE or 'capsula' in CE:
        GATA.update(F)
        with Pool(2) as p:
            for x,t in p.imap(ruleaza,[('capsula',l) for l in 'lr']): print(t,flush=True);F.update(x)
    if not CE or 'eticheta' in CE or 'lipit' in CE:
        for l in 'lr': atinge(F,'Corpus geniculatum laterale',l,['Nucleus pulvinaris inferior','Nucleus pulvinaris lateralis','Nucleus ventralis posterolateralis thalami'])
        for l in 'lr': # capatul tractului optic intra in corpul geniculat lateral
            r=F.setdefault(('Tractus opticus',l),dict(ultima('Tractus opticus',l,REP)));v=np.asarray(r['v'],float);w=np.asarray(F['Corpus geniculatum laterale',l]['v'],float);D,j=cKDTree(w).query(v);k=D<1.;q=(w[j]-v)[k].mean(0) if k.any() else np.zeros(3);t=np.clip(1-D/2.5,0,1)[:,None];r['v']=(v+t*t*(3-2*t)*q/max(np.linalg.norm(q),1e-9)*.9).astype(np.float32);print('tract optic',l,D.min().round(2),k.sum())
    pickle.dump(F,open(f,'wb'))
