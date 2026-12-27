# Ultima trecere peste hartile de etichete, dupa final_tal.py: formele trasate pe scanarea la 0,2 mm (rep_zw_nuclei.pkl), numele noi ale scoartei din jurul santului lateral (insula.py),
# peretele ventriculului scos din scoarta, cadrul de pe margine, maduva pliata sub cerebel si, daca exista out/masa.npz (masa.py), regiunile substantei albe
import sys;sys.path.insert(0,'/home/user/w/scripts')
import os;os.environ['ATLAS']='/home/user/w/ex/atlas3/'
from hd_scrie import taietura
from common import *
import json,gzip,glob,re,poz_tal,vermis
from poz_tal import NR,SD,ID,G,S,D,AX,CUT,g,alb,BS,GOL,CX,vez,una,vol,cKDTree,edt
from scipy.ndimage import gaussian_filter as gf,label,binary_opening
from multiprocessing import Pool
F=pickle.load(open(W+'out/rep_zw_nuclei.pkl','rb'));inc=lambda n:pickle.load(open(W+f'out/{n}.pkl','rb'))
# formele refacute mai tarziu: chiasma si tracturile optice, nucleul dintat, ventriculul IV cu apeductul, claustrul
F.update({k:r for n,ce in(('rep_zz_chiasma',('Chiasma','Tractus opticus')),('rep_zzz_dintat',('Nucleus dentatus',)),('rep_zzz_v4',('Ventriculus quartus','Aqueductus')),('rep_zzz_forme',('Claustrum',)),('rep_zzzz_forme',('Ventriculus lateralis','Corpus callosum')),('rep_zzzzzz_z_ventri',('Ventriculus lateralis',)),('rep_zzzzzz_z_fimbria',('Fimbria',)),('rep_zzzzzz_z_oliva',('Nucleus olivaris','Formatio reticularis medullae')),('rep_zzzzzz_z_tectum',('Substantia grisea','Commissura posterior','Colliculus inferior')),('rep_zzzzzz_z_pineala',('Glandula pinealis',)),('rep_zzzzzz_z_columne',('Columna fornicis','Tractus mammillo','Fornix','Septum')),('rep_zzzzzz_z_habenula',('Habenula','Stria medullaris')),('rep_zzzzzz_z_terminala',('Stria terminalis','Nucleus interstitialis')),('rep_zzzzzz_z_tectfata',('Colliculus superior',)),('rep_zzzzzz_ze_zona',('Zona incerta',))) for k,r in inc(n).items() if isinstance(k,tuple) and k[0].startswith(ce)});INT=('Thalamus','Hippocampus','Corpus amygdaloideum');COMA=int(np.flatnonzero(ID=='commissura-anterior')[0]);Q=[]
PESTE=[i for i,n in enumerate(ID) if n=='substantia-grisea-centralis' or n.startswith('formatio-reticularis-medullae')];MICI=[i for i,n in enumerate(ID) if re.match('nucleus-(raphes|nervi|accessorius|ambiguus|dorsalis-nervi|motorius|tractus-solit)|nuclei-sensorii|locus-coer|area-tegm',n)] # nucleii mici din interiorul lor raman deasupra
NOI={k for q in glob.glob(W+'out/rep_zzzzzz_z_*.pkl') for k in inc(os.path.basename(q)[:-4])} # retrasate ultimele: conturul lor este cel bun, nu cel vechi din net_*.pkl
def rang(la):
    if la in INT: return 0
    if la in('Ventriculus lateralis','Ventriculus tertius','Ventriculus quartus','Aqueductus mesencephali'): return 1
    if la in('Nucleus caudatus','Septum pellucidum'): return 2
    if la.startswith('Colliculus'): return 3
    if la=='Substantia grisea centralis': return .5 # apeductul trece prin ea
    if la=='Commissura posterior': return .8
    s=[s for s in S if s['la'].replace(')','')==la];gr=s[0]['g'] if s else ''
    if gr in('th','hp','am'): return 4
    if la=='Commissura anterior': return 5.5
    return 6 if la in('Chiasma opticum','Tractus opticus','Columna fornicis','Glandula pinealis','Fimbria hippocampi','Fornix','Commissura fornicis') else 5
_i=json.load(open(D+'atlas.json'))['structuri'];INCH={}
for q in('net_s','net_d','tras_hp'):
    for k,r in pickle.load(open(W+f'out/{q}.pkl','rb')).items():
        if 'inch' in r: INCH[k]=r['inch']
LAN={(s['la'].replace(')',''),s['s']):i+1 for i,s in enumerate(S)}
for (la,sd),r in F.items():
    n=LAN.get((la,SD[sd]))
    if n is None: print('fara numar',la,sd);continue
    k=ID[n];P,f=(np.asarray(INCH[k][0],np.float32),np.asarray(INCH[k][1],np.int32)) if k in INCH and (la,sd) not in NOI else (ap(Ti,np.asarray(r['v'],float)).astype(np.float32),np.asarray(r['f'],np.int32));Q.append((n,P,f,rang(la),la))
Q.sort(key=lambda q:(q[3],-np.prod(np.ptp(q[1],0))));AF=np.array([q[0] for q in Q]);PLX=vez('plexus-chor');LVN=np.array([NR['Ventriculus lateralis',c] for c in 'sd']);TREI=NR['Ventriculus tertius',''];PATRU=np.array([NR['Ventriculus quartus',''],NR['Aqueductus mesencephali','']]);VENT=np.r_[LVN,TREI,PATRU];NUC=np.setdiff1d(AF,VENT);UM=np.r_[alb,BS,vez('corpus-callosum'),vez('capsula'),vez('forceps'),vez('tapetum'),vez('corpus-medullare'),g('hy','bg','bn')];UM=np.setdiff1d(UM,AF);PROT=np.setdiff1d(np.r_[g('bg'),vez('claustrum'),vez('nucleus-accumbens')],AF) # putamen, palid, claustru, accumbens raman cum sunt
# cerebelul: suprafata inchisa (lobulii si fetele albe ale pedunculilor) si lobulii noi ai fiecarui punct
CB=inc('rep_zzz_cerebel');CB.update({k:r for k,r in inc('rep_zzzzzz_zb_punte').items() if 'obul' in k[0]});_a=inc('cbl_alb2');LOB=np.array(sorted(NR[la,SD[s]] for la,s in CB if 'obul' in la));ALBC=int(vez('corpus-medullare')[0]);CBT=np.r_[LOB,ALBC];_p=[(NR[k[0],SD[k[1]]],r) for k,r in CB.items() if 'obul' in k[0]]+[(ALBC,_a)];_k=np.cumsum([0]+[len(r['v']) for _,r in _p]);CP=ap(Ti,np.concatenate([r['v'] for _,r in _p])).astype(np.float32);CF=np.concatenate([np.asarray(r['f'],np.int64)+a for (_,r),a in zip(_p,_k)]).astype(np.int32);CL=np.concatenate([np.full(len(r['v']),n) for n,r in _p]);CT={int(n):cKDTree(CP[CL==n]) for n in LOB};CTT=cKDTree(CP)
_c=np.load(W+'out/cordon.npz');CORD,CO=_c['c'],_c['o'] # maduva pliata a specimenului (cordon.py)
def cordon(ax,v,x0,y0,pas,h,w):
    i='xyz'.index(ax);a,b=AX[ax];k=int(round((v-CO[i])/.4));R=np.zeros((h,w),bool);d=CORD.shape[::-1]
    if not 0<=k<d[i]: return R
    A=CORD[k] if i==2 else CORD[:,k] if i==1 else CORD[:,:,k];p_=np.round((x0+pas*np.arange(w)-CO[a])/.4).astype(int);q_=np.round((y0+pas*np.arange(h)-CO[b])/.4).astype(int);p=(p_>=0)&(p_<d[a]);q=(q_>=0)&(q_<d[b]);R[np.ix_(q,p)]=A[np.ix_(q_[q],p_[p])];return R
LB=lambda q,s:NR['Lobulus '+q+' cerebelli',s]
# hotarele lobulilor asezate pe fisuri si scoarta regasita sub eticheta alba (lobuli_fisuri.py)
FIS=None
if os.path.exists(W+'out/cbl_lob.npz') and 'fara_fisuri' not in sys.argv:
    _z=np.load(W+'out/cbl_lob.npz');_n=tuple(_z['forma']);FIS=dict(C=_z['C'],V=np.unpackbits(_z['conv'])[:int(np.prod(_n))].reshape(_n).astype(bool),o=_z['o']);_c=[str(c) for c in _z['clase']];CLN=np.zeros(len(ID)+1,np.uint8)
    for n in LOB: CLN[n]=next(k+1 for k,c in enumerate(_c) if ID[n].startswith(c+'-cerebelli'))
    _v=CLN[CL];CTC={c:(cKDTree(CP[_v==c]),CL[_v==c]) for c in range(3,11)}
def fisuri(l,i,a,b,v,x0,y0,pas):
    y,x=np.nonzero(np.isin(l,CBT))
    if not len(y): return
    p=np.empty((len(y),3));p[:,i]=v;p[:,a]=x0+x*pas;p[:,b]=y0+y*pas;j=np.round((p-FIS['o'])/.2).astype(int)[:,::-1];ok=((j>=0)&(j<FIS['C'].shape)).all(1);y,x,p,j=y[ok],x[ok],p[ok],tuple(j[ok].T);q=l[y,x].astype(int);c=FIS['C'][j].astype(int);alb_=q==ALBC;c[alb_&~FIS['V'][j]]=0;c0=CLN[q];c[(c==10)!=(c0==10)]=0 # nodulul ramane cum este
    t=(c==1)|(c==2)
    for k_,la_ in((1,'Lobuli I-IV cerebelli'),(2,'Lobulus V cerebelli')): t=c==k_;q[t]=np.where(p[t,0]<-.05,NR[la_,'s'],NR[la_,'d'])
    for k_ in range(3,10):
        t=np.flatnonzero((c==k_)&((c0!=k_)|(abs(p[:,0])<16) if k_!=9 else c0!=9))
        if len(t): q[t]=CTC[k_][1][CTC[k_][0].query(p[t])[1]]
    l[y,x]=q
def cerebel(l,ax,v,x0,y0,pas,ims,nuc):
    h,w=l.shape;i='xyz'.index(ax);a,b=AX[ax]
    if not CP[:,i].min()-1<=v<=CP[:,i].max()+1: 
        m=np.isin(l,CBT);l[m]=0;return
    m=taietura(CP,CF,i,a,b,v,w,h,x0,y0,pas);cb=np.isin(l,CBT)
    if m is None: l[cb]=0;return
    if not cb.any() and not m.any(): return
    co=cordon(ax,v,x0,y0,pas,h,w);l[cb&co]=0
    if (i==2 and v<-45) or i!=2: t=(l==ALBC)&~m;t&=edt(~m)*pas>.45;(t.__setitem__(slice(max(0,int((-46-y0)/pas)),None),False) if i!=2 else None);l[t]=0
    y,x=np.nonzero(cb&~m&~co) # pinteni: la peste 0,7 mm de suprafata
    if len(y): p=np.empty((len(y),3));p[:,i]=v;p[:,a]=x0+x*pas;p[:,b]=y0+y*pas;t=~np.isfinite(CTT.query(p,distance_upper_bound=.7)[0]);l[y[t],x[t]]=0
    tr=(l==poz_tal.BULB)&m
    if tr.any():
        y,x=np.nonzero(tr);p=np.empty((len(y),3));p[:,i]=v;p[:,a]=x0+x*pas;p[:,b]=y0+y*pas;t=(p[:,1]<-43)&(p[:,2]>-42);tr[:]=0;tr[y[t],x[t]]=1;aproape(l,tr,CBT) # eticheta trunchiului taiata drept in pedunculul inferior
    y,x=np.nonzero(np.isin(l,LOB)) # numele lobulului: cel al suprafetei din dreptul punctului
    if len(y):
        p=np.empty((len(y),3));p[:,i]=v;p[:,a]=x0+x*pas;p[:,b]=y0+y*pas;q=l[y,x].astype(int);X,Y,Z=p.T;o=q.copy();xm=np.interp(Y,[-80,-68,-62,-56],[-2.2,-2.2,-1.,-1.])
        for n,zl in(('VIIIB',-49.5),('IX',-47.5)): t=(q==LB(n,'v'))&(Z<zl);q[t]=np.where(X[t]<xm[t],LB(n,'s'),LB(n,'d'))
        # nodulul fata de uvula: fisura posterolaterala, citita pe planurile sagitale ale scanarii de 0,2 mm (x -3...3)
        nod=Z>np.where(Y<-53.4,99,np.interp(Y,[-53.4,-52.9,-52.3,-50.5,-48.3,-45],[-28.5,-31,-33,-35,-36.9,-38.2]))-np.clip(.6*X,-1.3,1.6)
        t=np.isin(q,[LB('X',c) for c in 'sdv'])&(abs(X)<8)&(Y<-40);q[t]=np.where(nod[t],LB('X','v'),np.where(abs(X[t])<4,LB('IX','v'),np.where(X[t]<0,LB('IX','s'),LB('IX','d'))))
        t=(q==LB('IX','v'))&nod;q[t]=LB('X','v')
        dm,j=CTT.query(p,distance_upper_bound=4.);ok=np.isfinite(dm)
        for n in np.unique(q[ok]):
            t=np.flatnonzero(ok&(q==n));t=t[~np.isfinite(CT[int(n)].query(p[t],distance_upper_bound=6.)[0])|(CT[int(n)].query(p[t])[0]>dm[t]+1.2)];q[t]=CL[j[t]]
        # vermisul: fisurile citite pe planurile sagitale (vermis.py)
        t=np.flatnonzero((abs(X)<4.2)&(Y<-44)&(Y>-95)&(Z<-6)&(Z>-55))
        if len(t):
            P_=p[t];k=vermis.puncte(P_);qv=q[t];xs=np.clip(P_[:,0],-3,3);f9=np.empty(len(t))
            for u in np.unique(np.round(xs/.2)): z_=np.round(xs/.2)==u;L9=vermis.la(vermis.F9,float(np.clip(u*.2,-3,3)));f9[z_]=np.interp(P_[z_,1],L9[:,0],L9[:,1])
            ton=(P_[:,1]>-66.4)&(P_[:,2]<f9);st=P_[:,0]<xm[t];nv=qv.copy()
            for i_,n_ in enumerate(vermis.NUME):
                if i_: nv[(k==i_)&~ton]=LB(n_,'v')
            nv[(k==7)&~ton&nod[t]]=LB('X','v');vv=np.array([n for n in LOB if ID[n].endswith('-v')]);z_=ton&(np.isin(qv,vv)|(abs(P_[:,0])<1.6)&np.isin(qv,[LB('IX','s'),LB('IX','d')]));nv[z_]=np.where(st[z_],LB('IX','s'),LB('IX','d'))
            z_=(k==0)&np.isin(qv,[LB('VI',c) for c in 'sdv'])&(P_[:,1]>-67.5)&(P_[:,2]>-30);nv[z_]=np.where(P_[z_,0]<-.05,LB('V','s'),LB('V','d'));q[t]=nv
        t=(abs(X)<3)&np.isin(q,[NR['Lobulus V cerebelli',c] for c in 'sd']+[NR['Lobuli I-IV cerebelli',c] for c in 'sd'])
        for la_ in('Lobulus V cerebelli','Lobuli I-IV cerebelli'): z_=t&np.isin(q,[NR[la_,'s'],NR[la_,'d']]);q[z_]=np.where(X[z_]<-.05,NR[la_,'s'],NR[la_,'d'])
        l[y,x]=q
    # tesut fara eticheta in interiorul suprafetei: vecinul cel mai apropiat al cerebelului
    u=m&(l==0)&(ims>=75)&~co
    if u.any() and np.isin(l,CBT).any(): aproape(l,u,CBT)
MASA=np.flatnonzero(['-massa-alba-' in i or i.startswith('substantia-alba') for i in ID])
# scoarta: numele vechi -> numele nou, dupa cel mai apropiat punct cu acelasi nume vechi (ex/nume: suprafata dinaintea fetei mediale noi, cu aceleasi varfuri ca ex/vechi)
KX={(r['key'],r['side']):NR[r['la'],SD[r['side']]] for r in pickle.load(open(W+'out/b_cortex.pkl','rb'))};SC={}
for h in 'LR':
    a=np.load(W+f'ex/vechi/lab2_{h}.npz');b=np.load(W+f'ex/nume/lab2_{h}.npz');v=np.load(W+f'ex/nume/lab_{h}.npz')['v'];nv,nn=[np.array([KX.get((str(x),h.lower()),0) for x in z['names']])[z['lab']] for z in(a,b)]
    for k in np.unique(nv[nv!=nn]):
        if k: m=nv==k;SC[int(k)]=(cKDTree(v[m]),nn[m],cKDTree(v[m&(nn!=k)]))
MW_=dict(L=np.load(W+'out/masa.npz')['L']) if os.path.exists(W+'out/masa.npz') and 'fara_masa' not in sys.argv else None
COR=(lambda z:dict(nou=z['nou'],vechi=z['vechi']))(np.load(W+'out/corectii.npz')) if os.path.exists(W+'out/corectii.npz') and 'fara_corectii' not in sys.argv else None
def scoarta(l,ax,v,x0,y0,pas):
    i='xyz'.index(ax);a,b=AX[ax];c=0
    for k in np.unique(l):
        if int(k) not in SC: continue
        y,x=np.nonzero(l==k);p=np.empty((len(y),3));p[:,i]=v;p[:,a]=x0+x*pas;p[:,b]=y0+y*pas;T,n,T2=SC[int(k)];d=T2.query(p,distance_upper_bound=6.)[0];q=np.flatnonzero(np.isfinite(d))
        if not len(q): continue
        j=T.query(p[q])[1];nou=n[j];z=nou!=k;l[y[q[z]],x[q[z]]]=np.where(nou[z]>0,nou[z],60000);c+=int(z.sum())
    return c
def aproape(l,m,C):
    s=np.isin(l,C)&~m
    if m.any() and s.any(): ix=edt(~s,return_distances=False,return_indices=True);l[m]=l[tuple(ix)][m]
def linii(l): # linii de un pixel lasate de taierea prin planuri de triunghiuri
    for t in(l,l.T):
        u=np.zeros(t.shape,bool);u[1:-1]=(t[1:-1]!=t[:-2])&(t[1:-1]!=t[2:])&(t[:-2]==t[2:])
        if not u.any(): continue
        k,n=label(u,[[0,0,0],[1,1,1],[0,0,0]]);c=np.bincount(k.ravel());c[0]=0;q=c[k]>18;y,x=np.nonzero(q);t[y,x]=t[y-1,x]
def pune(l,ax,v,x0,y0,pas,im):
    h,w=l.shape;i='xyz'.index(ax);a,b=AX[ax];im=np.asarray(im).astype(np.float32);ims=gf(im,.35/pas);l0=l.copy()
    if pas<.3: # cadrul: marginea imaginii purta numele ventriculului
        q,k=label(np.isin(l,LVN));e=np.unique(np.r_[q[0],q[-1],q[:,0],q[:,-1]]);e=e[e>0];l[np.isin(q,e)]=0
    if pas<.3: linii(l)
    scoarta(l,ax,v,x0,y0,pas)
    # locul vechi al nucleilor si ventriculilor retrasati
    M=[]
    for n,P,f,r,la in Q:
        if not P[:,i].min()<=v<=P[:,i].max(): continue
        m=taietura(P,f,i,a,b,v,w,h,x0,y0,pas)
        if m is not None and m.any(): M.append((n,m,r))
    nou=np.zeros(l.shape,bool);[np.logical_or(nou,m,out=nou) for _,m,_ in M];s=np.isin(l,AF)&~nou;s|=l==60000;inch=ims<58
    if s.any():
        q4=s&~inch&np.isin(l0,PATRU);l[s&inch&np.isin(l0,np.r_[VENT,CX])]=0;s&=~(inch&np.isin(l0,np.r_[VENT,CX]));o=l.copy();sc=np.r_[CX] if False else np.array([],int)
        u=np.isin(l,np.r_[UM,g('cxf','cxp','cxt','cxo','cxi','cxl')])&~np.isin(l,AF);hp=np.isin(l0,g('hp','am'));u2=np.isin(l,UM)
        for m,z in((s&~hp&~q4,u2),(s&hp&~q4,u),(q4,u2|np.isin(l,LOB))):
            if m.any() and z.any(): ix=edt(~(z&~s),return_distances=False,return_indices=True);l[m]=o[tuple(ix)][m]
    plx=np.isin(l0,PLX);pr=np.isin(l0,PROT)
    for n,m,r in M:
        if n in VENT: m=m&~(np.isin(l0,PROT))
        elif n in PESTE: m=m&~np.isin(l0,MICI)
        elif n!=COMA: m=m&~pr # comisura anterioara trece prin globul palid
        l[m]=n
    vn=np.zeros(l.shape,bool);[np.logical_or(vn,m,out=vn) for n,m,_ in M if n in VENT];t=plx&(vn|np.isin(l,VENT));l[t]=l0[t]
    z=plx&~t&(l==l0)
    # plexul ramas in afara ventriculului nou: tesutul vecin
    if z.any() and vn.any(): d=edt(~vn)*pas;q=z&(d>1.2)&~inch&np.isin(l0,vez('plexus-choroideus-ventriculi-lateralis'));aproape(l,q,np.r_[UM,CX,NUC])
    cerebel(l,ax,v,x0,y0,pas,ims,None)
    if FIS is not None: fisuri(l,i,a,b,v,x0,y0,pas)
    if MW_ is not None: # regiunile substantei albe din masa.py
        A=plan(MW_['L'],ax,v,x0,y0,pas,h,w);r=(A>0)&np.isin(l,MASA)
        if r.any():
            if pas>.3: l[r]=A[r]
            else:
                y,x=np.nonzero(r);sl=np.s_[max(0,y.min()-12):y.max()+13,max(0,x.min()-12):x.max()+13];N=np.where(r[sl],A[sl],0);z=r[sl];best=np.zeros(N.shape,np.float32);out=l[sl].copy()
                for k in np.unique(N[z]): f_=gf((N==k).astype(np.float32),2.6);t=(f_>best)&z;out[t]=k;best[t]=f_[t]
                l[sl]=out
    if COR is not None: # etichete ratacite (insule_etichete.py)
        A=plan(COR['nou'],ax,v,x0,y0,pas,h,w)
        if A.any(): r=(A>0)&(l==plan(COR['vechi'],ax,v,x0,y0,pas,h,w));l[r]=np.where(A[r]==65535,0,A[r])
    if pas<.3: # firimituri
        zn=l!=l0
        if zn.any():
            y,x=np.nonzero(zn);sl=np.s_[max(0,y.min()-3):y.max()+4,max(0,x.min()-3):x.max()+4];c=l[sl].copy();mic=np.zeros(c.shape,bool)
            for n in np.unique(c[zn[sl]]):
                if n==0 or n in PLX: continue
                q,k=label(c==n);ar=np.bincount(q.ravel(),minlength=k+1);mic|=(q>0)&(ar[q]<9)
            if mic.any(): ix=edt(mic,return_distances=False,return_indices=True);l[sl]=np.where(mic,c[tuple(ix)],c)
    return int((l!=l0).sum())
_q=json.load(open(D+'irm.json'));DIM_=_q['dim'];O5=np.array(_q['org'],float)
def plan(A,ax,v,x0,y0,pas,h,w):
    i='xyz'.index(ax);a,b=AX[ax];k=int(round((v-O5[i])/.5));R=np.zeros((h,w),A.dtype)
    if not 0<=k<DIM_[i]: return R
    A=A[k] if i==2 else A[:,k] if i==1 else A[:,:,k];p_=np.round((x0+pas*np.arange(w)-O5[a])/.5).astype(int);q_=np.round((y0+pas*np.arange(h)-O5[b])/.5).astype(int);p=(p_>=0)&(p_<DIM_[a]);q=(q_>=0)&(q_<DIM_[b]);R[np.ix_(q,p)]=A[np.ix_(q_[q],p_[p])];return R
if __name__=='__main__':
    import time,shutil;from multiprocessing import Process;poz_tal.pune=pune;poz_tal.IM=lambda a:a;t0=time.time()
    J=[(k,v) for k in 'xyz' for v in range(-108,84) if os.path.exists(f'{D}sectiuni/{k}{v}.bin')]
    if 'vol' in sys.argv: J=[]
    if 'proba' in sys.argv: J=[tuple([a[0],int(a[1:])]) for a in sys.argv[sys.argv.index('proba')+1:] if a[0] in 'xyz']
    else: pr=Process(target=vol);pr.start()
    if J:
        with Pool(3) as p: r=p.map(una,J,chunksize=4)
        print('sectiuni',len(r),'pixeli',sum(r),round(time.time()-t0))
    'proba' in sys.argv or pr.join();print(round(time.time()-t0))
