# Formele 3D ale nucleilor mici aduse la numele din taieturi (a cincisprezecea verificare): acolo unde eticheta si forma se despart cu mai mult de 0,8 mm, forma primeste bucata lipsa sau pierde bucata in plus; in rest ramane cum era.
#   python3 parti_forme.py VOLUM_0,5mm.npy [proba] -> out/rep_zzzzzz_zi_parti.pkl      (dupa acord_sectiuni.py; hartile se iau din membrane())
import sys,os,json,pickle;VOL=sys.argv[1];PROBA='proba' in sys.argv;sys.path.insert(0,'/home/user/w/scripts');import numpy as np;from multiprocessing import Pool
os.environ['ATLAS']='/home/user/w/ex/atlas7/';sys.argv=['x','proba'];W='/home/user/w/';s_=open(W+'scripts/rep_n.py').read();exec(s_[:s_.index('def plasa(')]);exec('def plasa('+s_.split('def plasa(')[1].split('\ndef ')[0].split('\nif ')[0])
from fibre_forme import ultima;from common import ap,T,Ti;from scipy.ndimage import gaussian_filter as gf,label;from scipy.spatial import cKDTree;from scipy.ndimage import distance_transform_edt as _dt;edt_ix=lambda m:_dt(m,return_distances=False,return_indices=True)
ID=['']+[s['id'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']];OA=np.array([-72,-107.5,-69.]);OU=np.array([-98.05,-134.05,-72.05]);H=.2;REP='rep_zzzzzz_zi_parti';s0=open(W+'scripts/acord_sectiuni.py').read();N={'__name__':'ac'};exec(compile(s0[:s0.index('def una(')],'ac','exec'),N)
e=lambda m:edt_.edt(np.ascontiguousarray(m),parallel=1)*H
# cheia formei, partea, etichetele care o alcatuiesc, cutia in care se compara (None = toata structura)
Q_=[(k,l,i+('' if l=='m' else '-'+'sd'['lr'.index(l)]),None) for k,l,i in[('Nuclei septales','m','nuclei-septales'),('Hypothalamus','m','hypothalamus')]+[(k,l,i) for l in 'lr' for k,i in(('Stria diagonalis','stria-diagonalis'),('Nucleus accumbens','nucleus-accumbens'),('Hypothalamus, regio mammillaris','hypothalamus-regio-mammillaris'),('Hypothalamus','hypothalamus'),*[(a+' (massa alba',b+'-massa-alba') for a,b in(('Capsula interna, genu','capsula-interna-genu'),('Capsula interna, crus posterius','capsula-interna-crus-posterius'),('Substantia alba basalis','substantia-alba-basalis'))])]]
# la caudat si putamen, pe dreapta, se schimba numai locurile gasite nepotrivite: fata de jos a capului, varful cozii, coltul din spate-jos al putamenului
Q_+=[('Nucleus caudatus','r','nucleus-caudatus-d',(((8,17,-12),(21,28,-2)),((29,-17,-20),(38,-3,-6)))),('Putamen','r','putamen-d',(((26,-18,-13),(36,-4,-4)),)),('Putamen','l','putamen-s',(((-36,-18,-14),(-26,-4,-4)),))]
def comp(m,v): j,c=label(m);w=np.bincount(j.ravel())*H**3;w[0]=0;return (w>=v)[j]
def una(t):
    key,l,i,CU=t;r=ultima(key,l,REP);p=ap(Ti,np.asarray(r['v'],float));V=np.load(VOL,mmap_mode='r');tot=i.startswith('hypothalamus');K=np.array([k for k,x in enumerate(ID) if x==i or (tot and x.startswith('hypothalamus-regio-mammillaris') and x.startswith(('hypothalamus-regio-mammillaris'+i[-2:]) if l!='m' else 'h'))]);w=np.argwhere(np.isin(np.asarray(V),K));lo=np.minimum(p.min(0),w.min(0)[::-1]*.5+OA)-2.5;hi=np.maximum(p.max(0),w.max(0)[::-1]*.5+OA)+2.5;q=np.round((lo-OU)/H).astype(int);o=OU+q*H;n=np.ceil((hi-lo)/H).astype(int)
    P=umple(p,np.asarray(r['f'],np.int64),o,n,H);ax=[o[c]+H*np.arange(n[c]) for c in range(3)];L=N['membrane'](np.asarray(V[np.ix_(*[np.clip(np.round((ax[c]-OA[c])*2).astype(int),0,V.shape[2-c]-1) for c in(2,1,0)])]).copy(),ax);E=np.isin(L,K)
    E=e(~(e(E)>.3))<=.3;E=e(e(~E)<=.4)>.4;dP,dE=e(~P),e(~E);sam=lambda m,d,v:m&(e(~comp(m&(d>.8),v))<1.6);plus=sam(E&~P,dP,1.);mi=sam(P&~E&(L>0),dE,1.)&(not tot);Z_,Y_,X_=np.meshgrid(ax[2],ax[1],ax[0],indexing='ij')
    if CU==(): plus[:]=False;mi[:]=False
    elif CU: z=np.logical_or.reduce([(X_>a[0])&(X_<b[0])&(Y_>a[1])&(Y_<b[1])&(Z_>a[2])&(Z_<b[2]) for a,b in CU]);plus&=z;mi&=z
    apr=gf((e(~(plus|mi))<=2.5).astype(np.float32),3.)>.5 # netezirea se face numai langa locul schimbat
    B0=(P|plus)&~mi;B=e(~(e(B0)>.5))<=.52;B=e(e(~B)<=.6)>.6;B=np.where(apr,B,B0);j,c=label(B);w=np.bincount(j.ravel());w[0]=0;B=(w*H**3>=(8 if tot or 'massa' in i else 1e9))[j]|(j==w.argmax());S_=lambda m:round(m.sum()*H**3,1);txt=f'{i} forma {S_(P)} eticheta {S_(E)} plus {S_(plus)} minus {S_(mi)} -> {S_(B)}'
    if i.startswith('nucleus-caudatus'): # varful cozii se termina plin, fara gaura intre cele doua brate; capul primeste o netezire mai larga
        z=(np.abs(X_)>25)&(Y_>-17)&(Y_<0)&(Z_<-4);B|=z&(e(e(~B)<=1.6)>1.6);cap=gf(B.astype(np.float32),4.)>.5;B=np.where(apr&(Y_>4),cap,B)
    if S_(plus)+S_(mi)<6 and not i.startswith('putamen'): return txt+' (ramane)',None
    if i.startswith('putamen'): lat=gf(B.astype(np.float32),5.)>.455;gr=e(~(e(B)>1.4))<=1.5;B=lat|(B&(e(~gr)>.3));print(i,'netezit',S_(B),flush=True) # cutele de sub 1 mm se sterg, varfurile raman
    B=gf(B.astype(np.float32),2.)
    f=1/ (1 if (B>.5).sum()*H**3>40 else 1);m=plasa(B>.5,o,H,.35 if S_(P)<900 else .45,.12,max(len(r['f']),4000));v=ap(T,np.asarray(m['v'],float));Q=np.linalg.inv(np.asarray(T)[:3,:3]);N_=np.asarray(m['n'],float)@Q;N_/=np.maximum(np.linalg.norm(N_,axis=1,keepdims=True),1e-9);t_=np.asarray(m['f'],np.int64)
    if (np.cross(v[t_[:,1]]-v[t_[:,0]],v[t_[:,2]]-v[t_[:,0]])*N_[t_[:,0]]).sum()<0: t_=t_[:,::-1]
    d=dict(v=v.astype(np.float32),f=t_,n=N_.astype(np.float32),vol=round(float((B>.5).sum()*H**3)));j=cKDTree(np.asarray(r['v'],float)).query(v)[1]
    for a in('ao','dist','lim'):
        if r.get(a) is not None: d[a]=np.asarray(r[a])[j]
    return txt+f' final {S_(B>.5)}',((key,l),d)
def amigdala(l): # nucleii amigdalei se taie din acelasi contur (neted.parti), ca hotarele dintre ei sa ramana comune si liniile lor sa fie netede
    import neted as NT;h=NT.h;sd='sd'['lr'.index(l)];S=[x for x in json.load(open(W+'site/data/atlas.json'))['structuri'] if x['g']=='am' and x['id'].endswith('-'+sd)];S=[x for x in S if not x['id'].startswith('corpus')];Rr=[ultima(x['la'],l,REP) for x in S];Rw=ultima('Corpus amygdaloideum',l,REP);PP=[ap(Ti,np.asarray(r['v'],float)) for r in Rr+[Rw]]
    pc=np.concatenate(PP);o=pc.min(0)-6;n=np.ceil((pc.max(0)+6-o)/h).astype(int);n+=n%2;Mk=[NT.umple(p,np.asarray(r['f'],np.int64),o,n,h) for p,r in zip(PP,Rr+[Rw])];U0=np.logical_or.reduce(Mk);Mk=Mk[:-1];V=np.load(VOL,mmap_mode='r');c_=[o[a]+h*(np.arange(n[a])+.5) for a in range(3)]
    L=N['membrane'](np.asarray(V[np.ix_(*[np.clip(np.round((c_[a]-OA[a])*2).astype(int),0,V.shape[2-a]-1) for a in(2,1,0)])]).copy(),c_);nr=[ID.index(x['id']) for x in S];E=np.isin(L,nr);E=NT.E(NT.E(~E)<=.5)>.5;d=NT.E(~U0);far=E&(d>.8);j,c=label(far);w=np.bincount(j.ravel())*h**3;w[0]=0;far=(w>=2)[j];plus=E&~U0&(NT.E(~far)<1.6)
    ix=edt_ix(~np.isin(L,nr));Ln=L[tuple(ix)];v0=[round(m.sum()*h**3) for m in Mk]
    for k,x in enumerate(nr): Mk[k]=Mk[k]|(plus&(Ln==x))
    B=U0|plus;B=NT.E(~(NT.E(B)>.6))<=.6;B=NT.E(NT.E(~B)<=.8)>.8;j,c=label(B);w=np.bincount(j.ravel());w[0]=0;B=j==w.argmax();phi=NT.net(B,.7,1);O_,_,_,_=NT.parti([x['id'] for x in S],[m&B for m in Mk],phi,1.,3,o,3);O_['w']=NT.intreg(phi,o);F={};Q=np.linalg.inv(np.asarray(T)[:3,:3])
    for x,r in zip(S+[dict(id='w',la='Corpus amygdaloideum')],Rr+[Rw]):
        m=O_[x['id']];v=ap(T,np.asarray(m['v'],float));N_=np.asarray(m['n'],float)@Q;N_/=np.maximum(np.linalg.norm(N_,axis=1,keepdims=True),1e-9);t_=np.asarray(m['f'],np.int64)
        if (np.cross(v[t_[:,1]]-v[t_[:,0]],v[t_[:,2]]-v[t_[:,0]])*N_[t_[:,0]]).sum()<0: t_=t_[:,::-1]
        d_=dict(v=v.astype(np.float32),f=t_,n=N_.astype(np.float32),vol=round(float(m['vol']),1));q=cKDTree(np.asarray(r['v'],float)).query(v)[1];d_['ao']=np.asarray(r['ao'])[q]
        for a in('src','fid','fis'):
            if a in r: d_[a]=r[a]
        if 'd' in m: d_['dist']=np.asarray(m['d'],np.float32)
        F[x['la'],l]=d_
    return 'amigdala '+sd+' plus '+str(round(plus.sum()*h**3))+' '+str({x['id'][:-2].replace('nucleus-amygdalae-',''):(a,round(O_[x['id']]['vol'])) for x,a in zip(S,v0)}),F
if __name__=='__main__':
    F={}
    with Pool(3) as p:
        for txt,x in p.imap(una,Q_):
            print(txt,flush=True)
            if x: F[x[0]]=x[1]
        for txt,x in p.imap(amigdala,'lr'): print(txt,flush=True);F.update(x)
    if not PROBA: pickle.dump(F,open(W+'out/'+REP+'.pkl','wb'))
