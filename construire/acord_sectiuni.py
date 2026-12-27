# Ultimul pas dupa ultim_tal.py: numele din sectiunile fine (0,2 mm) se compara cu volumul de 0,5 mm deja corectat. O bucata al carei nume nu exista in volum la mai putin de 1,5 mm
# este un nume ramas dintr-o harta mai veche: primeste numele din volum. Lichidul ramane fara nume, iar tesutul din interior ramas fara nume il primeste pe cel din volum.
# Substanta alba dintre foliile cerebelului, plexurile si tracturile subtiri sunt mai fine decat volumul, deci raman cum sunt.      python3 acord_sectiuni.py [proba]
import sys,os,re,json,gzip;sys.path.insert(0,'/home/user/w/scripts');import numpy as np
from PIL import Image
from multiprocessing import Pool
from scipy.ndimage import distance_transform_edt as edt,label,gaussian_filter as gf,binary_dilation as dil
D='/home/user/w/site/data/';q_=json.load(open(D+'irm.json'));X,Y,Z=q_['dim'];O=np.array(q_['org'],float);AX={'x':(1,2),'y':(0,2),'z':(0,1)};CUT=[[-72.,72.],[-108.,77.],[-70.,83.]]
ID=['']+[s['id'] for s in json.load(open(D+'atlas.json'))['structuri']];ID+=[n for n in('campi-perizonales-s','campi-perizonales-d','lamina-terminalis','substantia-grisea-periventricularis-s','substantia-grisea-periventricularis-d') if n not in ID];FIN=np.array([bool(re.match(r'corpus-medullare|plexus|stria-|fornix|fimbria|lamina|pontes|ventric|aqued|tractus|nervus|arteri|vena|dura|canalis|septum|habenula|commissura|sulcus-medianus|substantia-grisea',i)) or not i for i in ID])
SCO=np.array([bool(re.match(r'gyr|sulc|lobulus-par|cuneus|precun|polus|planum|area-subc|incis|operc|isthmus|limen',i)) for i in ID]);LOB=np.array([i.startswith(('substantia-alba-lobi','substantia-alba-insulae')) for i in ID]);ADC=np.array(['massa-alba' in i or i.startswith(('substantia-alba','pons','mesenc','medulla-ob','pedunc','corpus-med','basis-ped','nucleus-ruber','substantia-nigra')) for i in ID])
LIC=np.array([not i or bool(re.match(r'ventric|aqued|canalis|plexus|recess|arteri|vena|dura|sinus|nervus',i)) for i in ID]);VEN=np.array([bool(re.match(r'ventric|aqued',i)) for i in ID]);INC=np.array([bool(re.match(r'substantia-alba-lobi|stratum-sag|forceps-major|globus|septum-pell',i)) for i in ID]) # INC: tesut inchis la culoare pe scanare
PI=json.load(open('/home/user/w/scripts/prag_imagine.json'));KX=np.array([k in PI and (PI[k][0]>=40 or PI[k][1]>=110 or bool(re.match(r'gyr|sulc|lobul(us|i)-|polus|planum|(pre)?cuneus|insula',k)) and 'massa-alba' not in k) for k in ID]) # structuri al caror interior este mai luminos decat lichidul pe imaginea curatata (prag_imagine.py); gelul din jurul creierului are 85-125 pe scanarea bruta, dar pe imagine arata ca lichidul
CB=np.array([k.startswith('lobul') and 'cerebelli' in k for k in ID]);RA=np.load('/home/user/w/out/ramuri_albe.npz');RA=(RA['m'],RA['o'])
PED=np.array([bool(re.match(r'basis-ped|substantia-nigra',k)) for k in ID])
UNC=np.array([bool(re.match(r'gyrus-(para|dent)|cornu-amm|subic|parasub|presub|area-trans|hippoc|area-ent|nucle.*-amygd|planum-pol',k)) for k in ID])
POL=np.array([bool(re.match(r'(gyrus|sulcus)-(et-sulcus-)?front',i)) for i in ID]) # la polul frontal scoarta are semnal slab
PL=json.load(open('/home/user/w/scripts/prag_lichid.json'));PRL=np.array([80. if LIC[i] else np.clip(46+.6*(PL.get(k,100)-46),57,90) for i,k in enumerate(ID)]) # pragul de lichid: intre lichid (46) si partea cea mai inchisa a structurii (percentila 1 a interiorului ei)
import mezencefal_nume as MZ
MZH={k:v for k,v in np.load('/home/user/w/out/mezencefal_nume.npz').items() if k[:2] in('A_','B_','C_','o_') or k[:3]=='fl_'} if os.path.exists('/home/user/w/out/mezencefal_nume.npz') else {} # piciorul si acoperisul mezencefalului, marginea laterala a talamusului, uncusul (mezencefal_nume.py)
def mezencefal(l,c): # c = coordonatele MNI (x, y, z) ale liniilor, pe axele lui l; pune hartile de 0,2 mm peste etichete
    for g in 'sd' if MZH else '':
        o,A,fl,B=(MZH[k+'_'+g] for k in('o','A','fl','B'));ix=[np.round((np.atleast_1d(np.asarray(c[e],float))-o[e])/.2).astype(int) for e in range(3)];ok=[(ix[e]>=0)&(ix[e]<A.shape[2-e]) for e in range(3)]
        if not all(q.any() for q in ok): continue
        k=np.ix_(*[ix[e][ok[e]] for e in(2,1,0)]);d=np.ix_(*[np.flatnonzero(ok[e]) for e in(2,1,0)]);u=l.reshape([len(q) for q in ok[::-1]]);w_=MZ.aplica(u[d],A[k],fl[k],B[k],g)
        if 'C_'+g in MZH: q=MZH['C_'+g][k];q=np.where(MZ.FIX[w_],0,q);w_=np.where(q==65535,0,np.where(q>0,q,w_)).astype(w_.dtype) # geniculati.py
        u[d]=w_
    return l
MBR=dict(np.load('/home/user/w/out/membrane.npz')) if os.path.exists('/home/user/w/out/membrane.npz') else {} # membrane.py
VRF=dict(np.load('/home/user/w/out/varfuri.npz')) if os.path.exists('/home/user/w/out/varfuri.npz') else {};ALB_=np.array(['massa-alba' in i or i.startswith('pontes-grisei') for i in ID])
CAP=np.array([i.startswith(('claustrum-','capsula-externa-massa','capsula-extrema-massa','substantia-alba-insulae-massa')) for i in ID]);CPS=dict(np.load('/home/user/w/out/capsule.npz')) if os.path.exists('/home/user/w/out/capsule.npz') else {}
FOR_=dict(np.load('/home/user/w/out/forel.npz')) if os.path.exists('/home/user/w/out/forel.npz') else {}
RST_=dict(np.load('/home/user/w/out/resturi.npz')) if os.path.exists('/home/user/w/out/resturi.npz') else {}
PLD,PDC,CEN=(dict(np.load(f)) if os.path.exists(f) else {} for f in('/home/user/w/out/palid.npz','/home/user/w/out/pedunculi.npz','/home/user/w/out/cenusiu.npz'));PAL_=np.array(['massa-alba' in i or i.startswith(('pontes-grisei','globus-pallidus','nuclei-cholinergici-prosencephali-basalis')) for i in ID]);GP_=np.array([i.startswith('globus-pallidus') for i in ID]);RTT_=np.array([i.startswith('nucleus-reticularis-thalami') for i in ID]);PDA_=np.array(['massa-alba' in i or i.startswith(('basis-pedunculi','tractus-opticus','mesencephalon')) for i in ID]);GRP={s_['id']:s_['g'] for s_ in json.load(open('/home/user/w/site/data/atlas.json'))['structuri']};NFA=np.array([GRP.get(i,'di' if i else '') in('th','bg','di','bn','am','wm') and not i.startswith('pontes-grisei') for i in ID])
CBL_=np.array([bool(re.match('lobul(us|i)-.*cerebelli',i)) for i in ID]);PZ=dict(np.load('/home/user/w/out/panze.npz')) if os.path.exists('/home/user/w/out/panze.npz') else {} # panze.py: cisternele cerebelului
def membrane(l,c): # ca mezencefal: membranele de sub polul temporal drept si din fata lobulului VIIIB drept raman fara nume
    for j in range(len(MBR)//3):
        o,m,n_=MBR['o%d'%j],MBR['m%d'%j],int(MBR['n%d'%j]);ix=[np.round((np.atleast_1d(np.asarray(c[e],float))-o[e])/.2).astype(int) for e in range(3)];ok=[(ix[e]>=0)&(ix[e]<m.shape[2-e]) for e in range(3)]
        if not all(q.any() for q in ok): continue
        d=np.ix_(*[np.flatnonzero(ok[e]) for e in(2,1,0)]);u=l.reshape([len(q) for q in ok[::-1]]);k=u[d];k[m[np.ix_(*[ix[e][ok[e]] for e in(2,1,0)])]&(k==n_)]=0;u[d]=k
    for g in 'sd' if VRF else '': # varfuri.py: varfurile putamenului (peste fibre) si marginea lui de jos (peste putamen)
        o,m=VRF['o_p'+g],VRF['C_p'+g];ix=[np.round((np.atleast_1d(np.asarray(c[e],float))-o[e])/.2).astype(int) for e in range(3)];ok=[(ix[e]>=0)&(ix[e]<m.shape[2-e]) for e in range(3)]
        if all(q.any() for q in ok): PU=ID.index('putamen-'+g);d=np.ix_(*[np.flatnonzero(ok[e]) for e in(2,1,0)]);u=l.reshape([len(q) for q in ok[::-1]]);k=u[d];q=m[np.ix_(*[ix[e][ok[e]] for e in(2,1,0)])];z=(q>0)&np.where(q==PU,ALB_[k],k==PU);k[z]=q[z];u[d]=k
    for D_ in(PLD,PDC): # palid.py: globul palid trasat pe scanare (peste fibre; vechile lui margini trec la vecini); pedunculi.py: pedunculul, capsula interna si tractul optic la trecere
        for g in 'sd' if D_ else '':
            o,m=D_['o_'+g],D_['C_'+g];ix=[np.round((np.atleast_1d(np.asarray(c[e],float))-o[e])/.2).astype(int) for e in range(3)];ok=[(ix[e]>=0)&(ix[e]<m.shape[2-e]) for e in range(3)]
            if not all(q.any() for q in ok): continue
            d=np.ix_(*[np.flatnonzero(ok[e]) for e in(2,1,0)]);h=np.ix_(*[ix[e][ok[e]] for e in(2,1,0)]);u=l.reshape([len(q) for q in ok[::-1]]);k=u[d];q=m[h];z=(q>0)&(np.where(GP_[q],PAL_[k],GP_[k]) if D_ is PLD else np.where(D_['I_'+g][h],PDA_[k]|RTT_[k],np.where(np.isin(q,D_['P_'+g][:3])|D_['S_'+g][h],PDA_[k],np.isin(k,D_['P_'+g][:3]))));k[z]=q[z];u[d]=k
    for g in 'sd' if FOR_ else '': # forel.py: campurile lui Forel, intre talamus, zona incerta si nucleul rosu
        o,m=FOR_['o_'+g],FOR_['C_'+g];ix=[np.round((np.atleast_1d(np.asarray(c[e],float))-o[e])/.2).astype(int) for e in range(3)];ok=[(ix[e]>=0)&(ix[e]<m.shape[2-e]) for e in range(3)]
        if all(q.any() for q in ok): d=np.ix_(*[np.flatnonzero(ok[e]) for e in(2,1,0)]);u=l.reshape([len(q) for q in ok[::-1]]);k=u[d];q=m[np.ix_(*[ix[e][ok[e]] for e in(2,1,0)])];z=(q>0)&np.isin(k,FOR_['P']);k[z]=q[z];u[d]=k
    for g in 'sd' if CPS else '': # capsule.py: claustrul, capsula externa, capsula extrema si substanta alba a insulei isi impart din nou aceiasi pixeli
        o,m=CPS['o_'+g],CPS['C_'+g];ix=[np.round((np.atleast_1d(np.asarray(c[e],float))-o[e])/.2).astype(int) for e in range(3)];ok=[(ix[e]>=0)&(ix[e]<m.shape[2-e]) for e in range(3)]
        if all(q.any() for q in ok): d=np.ix_(*[np.flatnonzero(ok[e]) for e in(2,1,0)]);u=l.reshape([len(q) for q in ok[::-1]]);k=u[d];q=m[np.ix_(*[ix[e][ok[e]] for e in(2,1,0)])];z=(q>0)&CAP[k];k[z]=q[z];u[d]=k
    for j in range(len(CEN)//3): # cenusiu.py: bucati de tesut cenusiu care purtau nume de substanta alba
        o,m=CEN['o%d'%j],CEN['C%d'%j];ix=[np.round((np.atleast_1d(np.asarray(c[e],float))-o[e])/.2).astype(int) for e in range(3)];ok=[(ix[e]>=0)&(ix[e]<m.shape[2-e]) for e in range(3)]
        if all(q.any() for q in ok): d=np.ix_(*[np.flatnonzero(ok[e]) for e in(2,1,0)]);u=l.reshape([len(q) for q in ok[::-1]]);k=u[d];q=m[np.ix_(*[ix[e][ok[e]] for e in(2,1,0)])];z=(q>0)&ALB_[k];k[z]=q[z];u[d]=k
    for j in range(len(RST_)//3): # resturi.py: resturi de nume departe de structura lor (capsula externa sub putamen, reticularul in spatele geniculatilor)
        o,m=RST_['o%d'%j],RST_['C%d'%j];ix=[np.round((np.atleast_1d(np.asarray(c[e],float))-o[e])/.2).astype(int) for e in range(3)];ok=[(ix[e]>=0)&(ix[e]<m.shape[2-e]) for e in range(3)]
        if all(q.any() for q in ok): d=np.ix_(*[np.flatnonzero(ok[e]) for e in(2,1,0)]);u=l.reshape([len(q) for q in ok[::-1]]);k=u[d];q=m[np.ix_(*[ix[e][ok[e]] for e in(2,1,0)])];z=(q>0)&np.isin(k,RST_['P%d'%j]);k[z]=q[z]-1;u[d]=k
    if PZ:
        o,m=PZ['o'],PZ['m'];ix=[np.round((np.atleast_1d(np.asarray(c[e],float))-o[e])/.2).astype(int) for e in range(3)];ok=[(ix[e]>=0)&(ix[e]<m.shape[2-e]) for e in range(3)]
        if all(q.any() for q in ok): d=np.ix_(*[np.flatnonzero(ok[e]) for e in(2,1,0)]);u=l.reshape([len(q) for q in ok[::-1]]);k=u[d];k[m[np.ix_(*[ix[e][ok[e]] for e in(2,1,0)])]&CBL_[k]]=0;u[d]=k
    return l
OU=(-98.05,-134.05,-72.05) # originea scanarii brute, 0,2 mm
off=sorted(((a,b,c) for a in range(-3,4) for b in range(-3,4) for c in range(-3,4) if a*a+b*b+c*c<=9.5),key=lambda t:sum(q*q for q in t))
def una(t):
    ax,v=t;a,b=AX[ax];i='xyz'.index(ax);n=f'{D}sectiuni/{ax}{v}.bin';B=np.frombuffer(gzip.decompress(open(n,'rb').read()),np.uint8);w,h,k=(int(q) for q in B[:6].view('<u2'));pal=B[6:6+2*k].view('<u2');l=pal[np.bitwise_xor.accumulate(B[6+2*k:].reshape(h,w),0)].astype(np.uint16)[::-1].copy()
    s=int(round((v-O[i])/.5));N=[Z,Y,X][2-i]
    if not 0<=s<N: return ax,v,0,0,0,0,[]
    c_=[None]*3;c_[i]=v;c_[a]=CUT[a][0]+.2*np.arange(w);c_[b]=CUT[b][1]-.2*(h-1)+.2*np.arange(h);lb0=l.copy();l=membrane(mezencefal(l,c_),c_)
    I7=np.clip(np.arange(s-3,s+4),0,N-1)
    L=np.load('/tmp/acord_vol.npy',mmap_mode='r');LM=np.load('/tmp/acord_lama.npy',mmap_mode='r');P=np.pad(np.moveaxis(np.asarray(L[I7] if i==2 else L[:,I7] if i==1 else L[:,:,I7]),2-i,0),((0,0),(3,4),(3,4)));im=np.asarray(Image.open(n[:-3]+'webp').convert('L').resize((w,h),Image.BOX))[::-1].astype(np.float32);ims=gf(im,1.2)
    X0,Y0=CUT[a][0],CUT[b][1]-.2*(h-1);px=np.clip(np.round((X0+.2*np.arange(w)-O[a])/.5).astype(int),-1,P.shape[2]-7)+3;qy=np.clip(np.round((Y0+.2*np.arange(h)-O[b])/.5).astype(int),-1,P.shape[1]-7)+3
    V=P[3][np.ix_(qy,px)];y,x=np.nonzero((l>0)&(l!=V)&~FIN[l]);t_=l[y,x]
    for da,db,dc in off:
        r=P[3+da,qy[y]+db,px[x]+dc]!=t_;y,x,t_=y[r],x[r],t_[r]
        if not len(y): break
    rau=np.zeros(l.shape,bool);rau[y,x]=True;l0=l.copy()
    La=np.pad(np.moveaxis(np.asarray(LM[s] if i==2 else LM[:,s] if i==1 else LM[:,:,s]),0,0),3)[np.ix_(qy,px)];rau|=(La>0)&LOB[l]&~LOB[V]&((V==0)|(ims>=88)|(La==2));rau|=(La==3)&(l!=V)&(V>0)&(l>0)&(SCO[l]|(LOB[l]&(ims>=90))) # locurile schimbate de etichete_fin.py: lamele dintre malurile santurilor, pliurile stranse, numele pieselor 3D
    gol=(l==0)&((ims>=62)|(ims>=36)&ADC[V])&(V>0);y,x=np.nonzero(gol);ok=np.ones(len(y),bool)
    for da,db,dc in off[:27]: ok&=P[3+da,qy[y]+db,px[x]+dc]>0
    gol[:]=False;gol[y[ok],x[ok]]=True;c,_=label(gol);ar=np.bincount(c.ravel());gol&=ar[c]>12
    Q=np.load('/tmp/acord_jos.npy',mmap_mode='r');gol|=np.pad(np.asarray(Q[s] if i==2 else Q[:,s] if i==1 else Q[:,:,s]),3)[np.ix_(qy,px)]&(l==0)&(V>0)&(ims>=85) # marginea corpului calos si a fornixului: tesut numit in volum, ramas fara nume in sectiune
    if rau.any():
        l[rau]=V[rau];z=rau&(V==0)&(ims>=62) # tesut la margine, unde volumul se opreste: numele vecinului din plan
        if z.any(): d,ix=edt((l==0)|rau,return_indices=True);l[z]=np.where(d[z]<=12,l[tuple(ix)][z],0)
    l[gol]=V[gol];m=rau|gol
    if m.any(): # firimituri
        y,x=np.nonzero(m);sl=np.s_[max(0,y.min()-3):y.max()+4,max(0,x.min()-3):x.max()+4];c=l[sl];mic=np.zeros(c.shape,bool)
        for n_ in np.unique(c[m[sl]]):
            if n_==0: continue
            q,_=label(c==n_);ar=np.bincount(q.ravel());mic|=(q>0)&(ar[q]<9)&m[sl]
        if mic.any(): ix=edt(mic,return_distances=False,return_indices=True);l[sl]=np.where(mic,c[tuple(ix)],c)
    if rau.any(): # hotarele luate din volumul de 0,5 mm au trepte: se netezesc in planul sectiunii, doar intre structuri groase
        r_=dil(rau,iterations=3)&(l>0)&~FIN[l];y,x=np.nonzero(r_);sl=np.s_[max(0,y.min()-10):y.max()+11,max(0,x.min()-10):x.max()+11] if len(y) else np.s_[:1,:1];c=l[sl];z=r_[sl];best=np.zeros(c.shape,np.float32);al_=c.copy()
        for n_ in np.unique(c[dil(z,iterations=4)]):
            if FIN[n_]: continue
            q=c==n_;yy_,xx_=np.nonzero(q);k_=np.s_[max(0,yy_.min()-9):yy_.max()+10,max(0,xx_.min()-9):xx_.max()+10];g=gf(q[k_].astype(np.float32),2.);u_=(g>best[k_])&z[k_];al_[k_][u_]=n_;best[k_][u_]=g[u_]
        l[sl]=np.where(z,al_,c)
    SP=ID.index('septum-pellucidum')
    if (l==SP).any(): # o linie de un pixel din corpul calos, prinsa intre doua parti ale septului
        for k_ in(0,1): t=np.char.startswith(np.array(ID),'corpus-callosum')[l]&(np.roll(l,1,k_)==SP)&(np.roll(l,-1,k_)==SP);l[t]=SP
    # firimituri: bucati mici de nume aflate cu totul in lichid si santuri subtiri dintre folii trecute la arborele vietii (semnalul din scanarea bruta)
    f=lambda n_,c_,o:np.round((c_+.2*np.arange(n_)-o)/.2).astype(int);oa,ob,oi=(OU[k_] for k_ in(a,b,i));ra=f(w,X0,oa);rb=f(h,Y0,ob);R_=np.load('/home/user/w/ex/u200.npy',mmap_mode='r');k_=int(round((v-oi)/.2));R_=np.asarray(R_[k_] if i==2 else R_[:,k_] if i==1 else R_[:,:,k_])[np.ix_(np.clip(rb,0,R_.shape[2-b]-1),np.clip(ra,0,R_.shape[2-a]-1))]
    # pedunculii cerebelosi superiori si lingula: aici volumul este corectat pe scanare (nume_fine.py), deci si substanta alba a cerebelului se ia din el, la mai putin de un voxel (lamele albe subtiri dintre folii raman)
    BX=((-14.,14.),(-47.,-36.),(-33.,-13.));ap4=0
    if BX[i][0]<=v<=BX[i][1]:
        ca,cb=X0+.2*np.arange(w),Y0+.2*np.arange(h);K=np.ix_((cb>=BX[b][0])&(cb<=BX[b][1]),(ca>=BX[a][0])&(ca<=BX[a][1]));T4=np.array([ID.index(q) for q in('corpus-medullare-cerebelli-arbor-vitae','pons','lobuli-i-iv-cerebelli-s','lobuli-i-iv-cerebelli-d')]);c=l[K];Vk=V[K];yy_,xx_=np.meshgrid(qy[(cb>=BX[b][0])&(cb<=BX[b][1])],px[(ca>=BX[a][0])&(ca<=BX[a][1])],indexing='ij');ap_=np.zeros(c.shape,bool)
        for da,db,dc in off[:19]: ap_|=P[3+da,yy_+db,xx_+dc]==c
        rw=gf(R_,.7)[K];z=np.isin(c,T4)&~ap_&(np.isin(Vk,T4)|(Vk==0)&(rw<75))&~((c==T4[0])&np.isin(Vk,T4[2:])&(rw>=90)&(rw<=146))|(c==0)&np.isin(Vk,T4)&(rw>=95)|(c==T4[1])&np.isin(Vk,T4[2:])&(rw>148);lat=np.full(c.shape,abs(v)>7) if i==0 else np.broadcast_to(np.abs(ca[(ca>=BX[a][0])&(ca<=BX[a][1])])[None]>7,c.shape);z&=~lat|(c==T4[1]);ap4=int(z.sum())
        if ap4: c[z]=Vk[z];r_=dil(z,iterations=3)&np.isin(c,T4);g=np.stack([gf((c==n_).astype(np.float32),1.6) for n_ in T4]);c[r_]=T4[g.argmax(0)][r_];l[K]=c
    CM=ID.index('corpus-medullare-cerebelli-arbor-vitae');mic=np.zeros(l.shape,bool);A0=(P[2:5]==CM).any(0);A0=dil(A0)[np.ix_(qy,px)]
    for n_ in np.unique(l):
        if n_==0 or SCO[n_] or re.match('lobul|ventric|aqued|canalis|plexus|recess|nodul|floccul',ID[n_]): continue
        yy_,xx_=np.nonzero(l==n_);k_=np.s_[yy_.min():yy_.max()+1,xx_.min():xx_.max()+1];q,j=label(l[k_]==n_)
        if j<2: continue
        ar=np.bincount(q.ravel());ar[0]=0;t=R_[k_];u_=(ar<=150)&(ar>0)
        if n_==CM: x_=np.bincount(q.ravel(),(A0[k_]).ravel(),j+1)<=.2*ar;M_=((l==CM)&A0).astype(np.float32);B_=(gf(M_*R_,25.)/np.maximum(gf(M_,25.),1e-3))[k_];z_=np.bincount(q.ravel(),(t<.82*np.where(B_>60,B_,110)).ravel(),j+1);z=z_>=.25*ar;c_=np.bincount(q.ravel(),(edt(t>=62)<=3).ravel(),j+1)>=.45*ar;u_&=x_&(z|c_)|(z_>=.5*ar)&c_ # o ramura adevarata nu ajunge la lichid, are cortex la capat
        else: u_&=np.bincount(q.ravel(),(t<62).ravel(),j+1)>=.9*ar
        mic[k_]|=u_[q]
    if mic.any():
        q,j=label(mic);ix=edt(mic,return_distances=False,return_indices=True);z=l[tuple(ix)];g=np.bincount(q.ravel(),(z==0).ravel(),j+1)>.5*np.bincount(q.ravel(),minlength=j+1);l[mic]=np.where(g[q],0,z)[mic]
    # ramuri ale arborelui vietii care purtau numele lobulului (ramuri_albe.py), la 0,2 mm
    if RA[1][i]-.1<=v<=RA[1][i]+.2*RA[0].shape[2-i]-.1:
        f=lambda n_,c_,o:np.round((c_+.2*np.arange(n_)-o)/.2).astype(int)+1;k_=int(round((v-RA[1][i])/.2));z=np.pad(np.asarray(RA[0][k_] if i==2 else RA[0][:,k_] if i==1 else RA[0][:,:,k_]),1);z=z[np.ix_(np.clip(f(h,Y0,RA[1][b]),0,z.shape[0]-1),np.clip(f(w,X0,RA[1][a]),0,z.shape[1]-1))]
        if z.any(): r_=dil(z,iterations=1)&(CB[l]|(l==CM));g=gf((z|(l==CM)).astype(np.float32),.8)>.5;l[r_&g&CB[l]]=CM
    # lichidul (46 pe scanarea bruta) nu poarta nume de tesut: pixelii intunecati legati de lichidul din jur isi pierd numele sau il iau pe cel al ventriculului
    for g_ in 'sd': # fimbria: volumul este corectat pe scanare, resturile de capsula retrolentiforma de pe marginea ei ii iau numele
        k_=(l==ID.index('capsula-interna-pars-retrolentiformis-massa-alba-'+g_))&(V==ID.index('fimbria-hippocampi-'+g_))
        if k_.any(): l[k_]=ID.index('fimbria-hippocampi-'+g_)
    LQ=np.load('/tmp/acord_lichid.npy',mmap_mode='r');k_=np.pad(np.asarray(LQ[s] if i==2 else LQ[:,s] if i==1 else LQ[:,:,s]),3)[np.ix_(qy,px)] # cisternele golite de nume in volum (nume_fine.py)
    if k_.any(): k_=(gf(k_.astype(np.float32),1.2)>.5)&~LIC[l]&LIC[V];l[k_]=V[k_]
    r_=gf(R_.astype(np.float32),.7);dk=((r_<PRL[l])|(KX[l]|LIC[l])&(gf(im,.7)<=32))&(R_>0);q,j=label(dk);bun=np.bincount(q.ravel(),LIC[l].ravel(),j+1)>=3;bun[0]=False;gl=np.bincount(q.ravel(),LIC[l].ravel(),j+1)>=10;gl[0]=False;gl&=(np.bincount(q.ravel(),LIC[l].ravel(),j+1)>=300)|(np.bincount(q.ravel(),CB[l].ravel(),j+1)<10);t=bun[q]&((r_<PRL[l])|gl[q])&~LIC[l]&~INC[l]&(im<=36);yy_=np.full(l.shape,float(v)) if i==1 else np.broadcast_to(((X0+.2*np.arange(w))[None] if a==1 else (Y0+.2*np.arange(h))[:,None]),l.shape);t&=~(POL[l]&(yy_>56));d_=edt(~LIC[l]);k_=t&((d_>=3)|(gl[q]&KX[l]&(gf(im,.7)<=32)&(d_>=2.2)));t&=edt(~k_)<=5 if k_.any() else False;lic=int(t.sum()) # doar unde stratul are cel putin 0,6 mm; marginea de un pixel ramane; scoarta cu semnal slab de la polul frontal nu este lichid (im)
    if lic:
        ix=edt(~(dk&LIC[l]),return_distances=False,return_indices=True);l[t]=l[tuple(ix)][t];c,j=label(~LIC[l]);ar=np.bincount(c.ravel());c=np.unique(c[dil(t)&(c>0)&(ar[c]<=40)]) # firele si vasele mici ramase singure in lichid
        if len(c): c_=np.isin(label(~LIC[l])[0],c);l[c_]=l[tuple(ix)][c_]
    # artera cerebrala posterioara stanga lipita de peduncul: tub luminos pe tesut inchis, ramane fara nume; varful posterior al ariei subcalosale stangi are nume pe toata pata
    G3=[None]*3;G3[i]=np.full(l.shape,float(v));G3[a]=np.broadcast_to((X0+.2*np.arange(w))[None],l.shape);G3[b]=np.broadcast_to((Y0+.2*np.arange(h))[:,None],l.shape);cut=lambda B_:np.logical_and.reduce([(G3[e]>=B_[e][0])&(G3[e]<=B_[e][1]) for e in range(3)])
    for BP in(ID.index('basis-pedunculi-s'),ID.index('basis-pedunculi-d')): # fata mediala a uncusului purta numele bazei pedunculului: petele luminoase inconjurate de cortexul temporal iau numele lui
        q,j=label(l==BP)
        if not j: continue
        nu=np.zeros(j+1);no=np.zeros(j+1);ar=np.bincount(q.ravel());lu=np.bincount(q.ravel(),(im>80).ravel(),j+1)/ar
        for e_,sh in((0,1),(0,-1),(1,1),(1,-1)): k_=np.roll(l,sh,e_);z=(q>0)&(k_!=BP)&(k_>0);np.add.at(nu,q[z&UNC[k_]],1);np.add.at(no,q[z&~UNC[k_]],1)
        k_=(nu>=4)&(nu>=.7*(nu+no))&(lu>=.4);k_[0]=False
        if k_.any(): t=k_[q];ix=edt(~UNC[l],return_distances=False,return_indices=True);l[t]=l[tuple(ix)][t]
    z=cut(((-17.6,-5.6),(-17.4,-8.4),(-22.4,-17.4)))&((G3[0]<-7.5)|(G3[1]>-12))&(l==ID.index('basis-pedunculi-s'))
    if z.any(): t=z&(gf(im,.7)>42);q,j=label(t);ar=np.bincount(q.ravel());k_=np.bincount(q.ravel(),dil(l==0).ravel(),j+1)>=3;k_&=ar>=8;k_[0]=False;t=k_[q];t&=edt(~(z&(im>85)|(l==0)&(im>85)))<=2.3;l[t]=0
    z=cut(((-10.8,-7.2),(4.,6.2),(-20.2,-15.4)))
    if z.any(): SC=ID.index('area-subcallosa-s');q,j=label(z&((l==0)|(l==SC))&(r_>84)&(im>40));k_=np.bincount(q.ravel(),(l==SC).ravel(),j+1)>=8;k_[0]=False;l[k_[q]]=SC;l[z&(l==SC)&(im<=36)]=0
    # pedunculii cerebrali: tesutul inchis (85-95 pe scanarea bruta, lichidul are 46-60) dintre substanta neagra, baza pedunculului si pia primeste numele vecinului
    z=cut(((-22.,22.),(-21.,-6.),(-24.,-7.)))
    if z.any():
        DN=PED[l]&z;t=z&(l==0)&(r_>=72)&(im<=40);u_=t|DN;t&=edt(~(edt(u_)>=3.7))<=3.7
        if t.any() and DN.any(): q,j=label(t);k_=np.bincount(q.ravel(),dil(DN).ravel(),j+1)>=4;k_[0]=False;t=k_[q];q,j=label((l==0)&~t);k_=np.bincount(q.ravel())<=160;k_[0]=False;t|=k_[q]&z&(r_>=58)&(edt(~(DN|t))<=5);ix=edt(~DN,return_distances=False,return_indices=True);l[t]=l[tuple(ix)][t]
    # goluri fara nume in tesutul inchis la culoare (substanta alba, pedunculi, nucleii bazali): numele vecinului
    q,j=label((l==0)&(r_>=68))
    if j:
        n0=np.zeros(j+1);n1=np.zeros(j+1)
        for e_,sh in((0,1),(0,-1),(1,1),(1,-1)): z=np.roll(q,sh,e_);k_=(z>0)&(q!=z);np.add.at(n1,z[k_],1);k_&=(l>0)&~KX[l]&~LIC[l];np.add.at(n0,z[k_],1)
        ar=np.bincount(q.ravel());k_=(n0>=.95*n1)&(ar<=600)&(n1>0);k_[0]=False
        if k_.any(): t=k_[q];ix=edt(l==0,return_distances=False,return_indices=True);l[t]=l[tuple(ix)][t]
    mic=np.zeros(l.shape,bool) # firimituri de cel mult 6 pixeli din nuclei si din substanta alba, cand aceeasi structura are o bucata mai mare in sectiune
    for n_ in np.unique(l):
        if n_==0 or not NFA[n_]: continue
        yy_,xx_=np.nonzero(l==n_);k_=np.s_[yy_.min():yy_.max()+1,xx_.min():xx_.max()+1];q,j=label(l[k_]==n_)
        if j>1: ar=np.bincount(q.ravel());ar[0]=0;mic[k_]|=((ar<=6)&(ar>0)&(ar.max()>=60))[q]
    if mic.any(): ix=edt(mic,return_distances=False,return_indices=True);z=l[tuple(ix)];l[mic]=np.where(z>0,z,l)[mic]
    c,j=label(l==0) # goluri mici, fara nume, pe peretele ventriculilor
    if j>1:
        ar=np.bincount(c.ravel());mic_=(ar[c]<=40)&(c>0);d1=dil(mic_)&~mic_;ix=edt(~mic_,return_distances=False,return_indices=True)if mic_.any() else None
        if mic_.any():
            own=c[tuple(ix)];nb=np.bincount(own[d1],minlength=j+1);nv=np.bincount(own[d1],VEN[l[d1]],minlength=j+1);g=mic_&(nv>=.4*np.maximum(nb,1))[c]
            if g.any():
                iv=edt(~VEN[l],return_distances=False,return_indices=True);it=edt((l==0)|VEN[l],return_distances=False,return_indices=True);l[g]=np.where(dk[g],l[tuple(iv)][g],l[tuple(it)][g])
    if 'proba' not in sys.argv and (l!=lb0).any():
        l=l[::-1];u,x=np.unique(l,return_inverse=True);assert len(u)<257;x=x.reshape(l.shape).astype(np.uint8);x[1:]^=x[:-1].copy();open(n,'wb').write(gzip.compress(np.array([w,h,len(u)],'<u2').tobytes()+u.astype('<u2').tobytes()+x.tobytes(),9,mtime=0))
    u,c=np.unique(np.c_[l0[rau],(l if 'proba' in sys.argv else l[::-1])[rau]],axis=0,return_counts=True) if rau.any() else ([],[]);return ax,v,int(rau.sum()),int(gol.sum()),int(mic.sum()),lic,[(int(p[0]),int(p[1]),int(k_)) for p,k_ in zip(u,c)]
if __name__=='__main__':
    import collections
    b=np.frombuffer(gzip.decompress(open(D+'etichete.bin','rb').read()),np.uint8);N=X*Y*Z;V=(b[:N].astype(np.uint16)|b[N:].astype(np.uint16)<<8).reshape(Z,Y,X);del b
    V0_=V.copy();c_=[O[e]+.5*np.arange(n_) for e,n_ in enumerate((X,Y,Z))];V=membrane(mezencefal(V,c_),c_);mz_=V!=V0_;del V0_;print('mezencefal, talamus, uncus, membrane',mz_.sum()/8,'mm3')
    # marginea septului pelucid, ramasa fara nume intre forma lui si cea a ventriculului
    from scipy.ndimage import binary_dilation as dil3;SP=ID.index('septum-pellucidum');q=(V==0)&(np.load('/home/user/w/ex/u5.npy',mmap_mode='r')>90);w=np.zeros(V.shape,bool);w[tuple(slice(int(2*(a-O[i])),int(2*(c-O[i]))+1) for i,a,c in((2,-1.,20.),(1,1.,21.),(0,-2.5,2.5)))]=True;q&=w;q&=dil3(V==SP,np.ones((3,3,3)));V[q]=SP;print('sept completat',q.sum()/8,'mm3')
    # marginea de jos a corpului calos si a fornixului: tesut fara nume cu majoritatea vecinilor numiti (firele de pie si vasele de dedesubt raman fara nume)
    from scipy.ndimage import uniform_filter as uf,distance_transform_edt as edt3
    et=lambda r:np.array([bool(re.match(r,i)) for i in ID]);S3=tuple(slice(int(2*(a-O[i])),int(2*(c-O[i]))+1) for i,a,c in((2,-5.,32.),(1,-46.,24.),(0,-16.,16.)));v=V[S3];t=(v==0)&(np.asarray(np.load('/home/user/w/ex/u5.npy',mmap_mode='r')[S3])>=98)&~dil3(et(r'gyr(?!us-dent)|sulc|lobul|cuneus|precun|isthmus')[v],iterations=3)
    F=et('ventric|aqued|plexus|arteri|vena|sinus');F[0]=True;W=(~F[v]).astype(np.float32);q2=np.zeros(v.shape,bool)
    for _ in range(3): z=t&~q2&(uf(W,3)*27>=8.5);q2|=z;W[z]=1
    d,ix=edt3(~et('corpus-callosum|commissura-fornicis|fornix$|septum-pell')[v],sampling=.5,return_indices=True);q2&=d<=1.2;v[q2]=v[tuple(ix)][q2];Q=np.zeros(V.shape,bool);Q[S3]=et('corpus-callosum|commissura-fornicis|fornix$')[v];print('sub corpul calos si fornix',q2.sum()/8,'mm3')
    # ramurile arborelui vietii care purtau numele lobulului (ramuri_albe.py), la 0,5 mm; la 0,2 mm sunt puse in fiecare sectiune
    w=np.argwhere(RA[0]);j=np.round((w[:,::-1]*.2+RA[1]-np.array(O))/.5).astype(int)[:,::-1];k=np.bincount(np.ravel_multi_index(j.T,V.shape),minlength=V.size).reshape(V.shape);k=(k>=6)&CB[V];V[k]=ID.index('corpus-medullare-cerebelli-arbor-vitae');print('ramuri ale arborelui vietii',k.sum()/8,'mm3')
    if q.any() or q2.any() or k.any() or mz_.any(): open(D+'etichete.bin','wb').write(gzip.compress((V&255).astype(np.uint8).tobytes()+(V>>8).astype(np.uint8).tobytes(),9,mtime=0))
    np.save('/tmp/acord_vol.npy',V);np.save('/tmp/acord_lichid.npy',np.load('/home/user/w/out/lichid_vol.npz')['m']);np.save('/tmp/acord_jos.npy',Q);del V,Q;from scipy.ndimage import grey_dilation as gd;np.save('/tmp/acord_lama.npy',gd(np.load('/home/user/w/out/lama.npz')['m'].astype(np.uint8),size=(3,3,3))) # lama.npz: etichete_fin.py
    J=[(k,v) for k in 'xyz' for v in range(-108,84) if os.path.exists(f'{D}sectiuni/{k}{v}.bin')]
    with Pool(3) as p: r=p.map(una,J,chunksize=8)
    print('sectiuni',len(r),'nume straine mm2',round(sum(q[2] for q in r)*.04),'tesut fara nume mm2',round(sum(q[3] for q in r)*.04),'firimituri mm2',round(sum(q[4] for q in r)*.04),'lichid cu nume mm2',round(sum(q[5] for q in r)*.04));c=collections.Counter()
    for q in r:
        for a,b,k in q[6]: c[ID[a],ID[b]]+=k
    [print('  ',round(k*.04,1),a,'->',b or 'fara nume') for (a,b),k in c.most_common(40)]
