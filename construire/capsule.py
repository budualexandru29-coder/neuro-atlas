# Capsula externa si capsula extrema, dupa ce le margineste (a cincisprezecea verificare): externa = fasia alba dintre putamen si claustru, extrema = fasia alba dintre claustru si scoarta insulei.
# Formele vechi erau foi de grosime fixa care intrau in putamen, claustru si scoarta, iar in sectiuni hotarul extremei cu substanta alba a insulei era zdrentuit.
#   -> out/capsule.npz (o_s, C_s, o_d, C_d: harti de 0,2 mm; 0 = neschimbat), citite de acord_sectiuni.py doar peste numele externa / extrema / insula
#   -> out/rep_zzzzzz_zh_capsule.pkl (formele 3D, aceleasi campuri).      python3 capsule.py VOLUM_ETICHETE.npy
import sys,os,json,pickle,glob;VOL=sys.argv[1];sys.path.insert(0,'/home/user/w/scripts');import numpy as np;from multiprocessing import Pool
os.environ['ATLAS']='/home/user/w/ex/atlas7/';sys.argv=['x','proba'];W='/home/user/w/';s_=open(W+'scripts/rep_n.py').read();exec(s_[:s_.index('def plasa(')]);exec('def plasa('+s_.split('def plasa(')[1].split('\ndef ')[0].split('\nif ')[0])
from fibre_forme import ultima;from common import ap,T,Ti;from scipy.ndimage import map_coordinates as mc,gaussian_filter as gf,label,distance_transform_edt as edt;import scipy.ndimage as ndi
S=json.load(open(W+'site/data/atlas.json'))['structuri'];ID=['']+[s['id'] for s in S];GR=['']+[s['g'] for s in S];OA=np.array([-72,-107.5,-69.]);H=.2;REP='rep_zzzzzz_zh_capsule'
GROS=2.2 # mm: cat tine de capsula extrema fasia alba de langa claustru; restul este substanta alba a girusurilor insulei
def e(m): return edt_.edt(np.ascontiguousarray(m),parallel=1)*H
def sd(m): return (e(m)-e(~m)).astype(np.float32) # pozitiv inauntru
def ste(q): return np.where(q>=0,1.,-1.).astype(np.float32)
def e2(m): return edt_.edt(np.ascontiguousarray(m),parallel=1)*H
def intreaga(U,ro,rc,gros=.55,sub=1): # foaia vazuta din lateral: varfurile mai inguste de 2*ro se rotunjesc, gaurile si crestaturile mai mici de 2*rc se acopera cu foaia dintre malurile lor
    s=U.any(2);b=np.pad(U.sum(2)>=sub,30);b=e2(e2(~b)<=rc)>rc if rc else b;b=ndi.binary_fill_holes(b);b=e2(~(e2(b)>ro))<=ro;b=gf(b.astype(np.float32),.6/H)>.5;b=b[30:-30,30:-30];q,_=label(b);c=np.bincount(q.ravel());c[0]=0;b=q==c.argmax()
    X=np.arange(U.shape[2]);t=U.sum(2);xm=np.where(s,(U*X).sum(2)/np.maximum(t,1),0);xg=np.zeros(s.shape);w=np.zeros(s.shape)
    for z in(1.,2.,4.): k=gf(s.astype(float),z/H);v=gf(xm,z/H)/np.maximum(k,1e-6);n_=(w==0)&(k>.12);xg[n_]=v[n_];w[n_]=1
    U=U&b[...,None];gol=b&(U.sum(2)<min(sub,3))&(w>0);U=U|(gol[...,None]&(np.abs(X-xg[...,None])*H<=gros/2+.01));return U,int(gol.sum()*H*H)
def parte(g):
    l='lr'['sd'.index(g)];k=-1 if g=='s' else 1;o=np.array([-48. if g=='s' else 8.,-34.,-24.]);n=np.array([201,291,261]);r={}
    for la in('Putamen','Claustrum'):
        q=ultima(la,l,REP);r[la]=umple(ap(Ti,np.asarray(q['v'],float)),np.asarray(q['f'],np.int64),o,n,H)
    p=e(~(e(r['Putamen'])>.7))<=.7;q,_=label(p);c=np.bincount(q.ravel());c[0]=0;r['Putamen']=q==c.argmax() # putamenul este deschis spre accumbens: dungile lasate de umplere se scot
    V=np.load(VOL,mmap_mode='r');a=np.floor((o-OA)/.5).astype(int)-3;b=np.ceil((o+n*H-OA)/.5).astype(int)+4;V=np.asarray(V[a[2]:b[2],a[1]:b[1],a[0]:b[0]]);ax=[((o[c]+H*np.arange(n[c])-OA[c])/.5-a[c]).astype(np.float32) for c in(2,1,0)]
    def fin(m,s): # masca de 0,5 mm -> camp neted pe grila fina
        f=gf(m.astype(np.float32),s/.5);out=np.empty(n[::-1],np.float32);yy,xx=np.meshgrid(ax[1],ax[2],indexing='ij')
        for z,zz in enumerate(ax[0]): out[z]=mc(f,[np.full(yy.shape,zz),yy,xx],order=1,mode='nearest')
        return out
    nr=lambda i:ID.index(i+g);EX,XT,IN=nr('capsula-externa-massa-alba-'),nr('capsula-extrema-massa-alba-'),nr('substantia-alba-insulae-massa-alba-');UN=nr('fasciculus-uncinatus-massa-alba-')
    scoarta=np.isin(V,[i for i,q in enumerate(GR) if q[:2]=='cx']);w=-sd(fin(scoarta,.35)>.5);w=gf(w,1.2) # adancimea in substanta alba, masurata de la scoarta
    # claustrul: foaia luminoasa de pe scanare (prag local, intre ea si fasiile intunecate din jur); forma veche cuprindea si o parte din capsula externa
    OU=np.array([-98.05,-134.05,-72.05]);q=np.round((o-OU)/.2).astype(int);I=gf(np.asarray(np.load(W+'ex/u200.npy',mmap_mode='r')[q[2]:q[2]+n[2],q[1]:q[1]+n[1],q[0]:q[0]+n[0]]).astype(np.float32),1.2)
    V0=r['Claustrum'];d0=e(~V0);dP=e(~r['Putamen']);st=~r['Putamen']&(dP>.35)&(w>.5)&(d0<3);g_=lambda q:gf(q.astype(np.float32),1.6/H);k0=np.maximum(g_(st),1e-3);m=g_(np.where(st,I,0))/k0;s2=np.sqrt(np.maximum(g_(np.where(st,I*I,0))/k0-m*m,0));N=(I>m+.15*s2)&st&(d0<=.6)
    q,_=label(N,np.ones((3,3,3)));c=np.bincount(q.ravel());c[0]=0;N=c[q]>1.5/H**3
    # acolo unde foaia este prea subtire ca sa se vada, ramane mijlocul formei vechi, gros de 0,5 mm
    di=e(V0);cr=V0&(di>=ndi.maximum_filter(di,5)-.12);fir=(e(~cr)<=.25)&V0&(e(~N)>.4);C=N|fir;C=C|(e(e(~C)<=.7)>.7)&(d0<=.2);C=gf(C.astype(np.float32),.3/H)>.47;q,_=label(~C);c=np.bincount(q.ravel());c[0]=0;C=q!=c.argmax();q,_=label(C,np.ones((3,3,3)));c=np.bincount(q.ravel());c[0]=0;C=c[q]>1.5/H**3
    C,gl=intreaga(C,1.6,2.,.95);C=gf(C.astype(np.float32),.3/H)>.42;q,_=label(C,np.ones((3,3,3)));c=np.bincount(q.ravel());c[0]=0;C=q==c.argmax();q,_=label(~C);c=np.bincount(q.ravel());c[0]=0;C=q!=c.argmax();inc=C.sum()*H**3;print('  goluri acoperite, mm2',gl);print('claustru',g,'vechi',round(V0.sum()*H**3),'nou',round(inc),'legaturi',round(fir.sum()*H**3),'bucati',(c>1.5/H**3).sum()-1,flush=True);del I,m,s2,k0,st,di,cr;CLA=C
    P=~r['Putamen'];C=~CLA;dP=(e(P)-e(~P)).astype(np.float32);d_,ix=edt(C,return_indices=True);dC=(d_*H-e(~C)).astype(np.float32) # pozitive in afara
    lat=gf(dP-dP[tuple(ix)],1.5).astype(np.float32);del ix,d_ # >0: pe fata dinspre insula a claustrului; <0: pe cea dinspre putamen
    alb=np.isin(V,[EX,XT]);ing=np.isin(V,[i for i,q in enumerate(ID) if q.startswith(('nucleus-','corpus-amygd','globus','capsula-interna','pontes','substantia-perf','ventric','fornix','stria'))])
    # harta pentru sectiuni
    M=np.zeros(n[::-1],np.uint16);ap_=(dC<=GROS)&(lat>.35*dC);M[(lat>0)&ap_]=XT;M[(lat>0)&~ap_]=IN;M[(lat<=0)&((dP<=2.5)&(dC<=3)|(dC<=1))]=EX;M[CLA]=nr('claustrum-')
    # formele
    foaie=lambda p,q:np.maximum(np.minimum(p,q),.36-np.abs(p-q)/2) # intre doua fete; unde ele se ating ramane o foaie de 0,7 mm
    ob=sd(fin(ing,.35)>.5)
    m=fin(V==EX,.4)>.32;apr=np.maximum(2.-e(~m),1.3-dC);fe=np.minimum(np.minimum(foaie(dP,dC),1.7-dP),np.minimum(np.minimum(.1-lat,-ob),apr))
    unc=sd(fin(V==UN,.5)>.5);fx=np.minimum(np.minimum(np.maximum(np.minimum(dC,w),.45-np.abs(dC-w)/2),GROS-dC),np.minimum(lat-.6*dC+.1,-unc)) # peste toata fata laterala a claustrului; fasciculul uncinat, care trece prin partea ei de jos, ramane separat
    R={}
    for nume,f in(('Claustrum',np.where(CLA,1,-1)),('Capsula externa (massa alba',fe),('Capsula extrema (massa alba',fx)):
        U=f>0
        if nume!='Claustrum': U,gl=intreaga(U,2.2,.8,.9);print('  ',nume,l,'goluri acoperite, mm2',gl)
        q,_=label(U,np.ones((3,3,3)));c=np.bincount(q.ravel());c[0]=0;U=q==c.argmax();rest=(c.sum()-c.max())*H**3;m=plasa(U,o,H,.25 if nume=='Claustrum' else .3,.05,12000 if nume=='Claustrum' else 9000);v=ap(T,np.asarray(m['v'],float));A=np.asarray(T)[:3,:3];N_=np.asarray(m['n'],float)@np.linalg.inv(A);N_/=np.maximum(np.linalg.norm(N_,axis=1,keepdims=True),1e-9);t=np.asarray(m['f'],np.int64)
        if (np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]])*N_[t[:,0]]).sum()<0: t=t[:,::-1]
        R[nume,l]=dict(v=v.astype(np.float32),f=t,n=N_.astype(np.float32),vol=round(float(U.sum()*H**3)));gol=len(v)-len(t)//2
        print(nume,l,'volum',round(U.sum()*H**3),'bucati scoase',round(rest,1),'euler',gol,'in putamen/claustru/scoarta',*(round((U&z).sum()*H**3) for z in(~P,~C,w<0)),flush=True)
    return g,o,M,R
if __name__=='__main__':
    [ultima(a,l,REP) for a in('Putamen','Claustrum') for l in 'lr'];Z={};F={}
    with Pool(2) as p:
        for g,o,M,R in p.map(parte,'sd'): Z['o_'+g]=o;Z['C_'+g]=M;F.update(R)
    np.savez_compressed(W+'out/capsule.npz',**Z);pickle.dump(F,open(W+'out/'+REP+'.pkl','wb'));os.path.isdir('/tmp/f') and np.savez('/tmp/f/cx_nou.npz',**{{'Claustrum':'claustrum-','Capsula externa (massa alba':'capsula-externa-massa-alba-','Capsula extrema (massa alba':'capsula-extrema-massa-alba-'}[a]+'sd'['lr'.index(l)]:np.array(r,object) for (a,l),r in F.items()})
