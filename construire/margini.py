# Margini de tesut fara nume, nume pe lichid si foi subtiri (a saisprezecea verificare). Harti de 0,2 mm adaugate la out/resturi.npz, dupa petice.py: python3 margini.py VOLUM_0,5mm.npy
#   tesut lipit de o structura, ramas fara nume: aria subcalosa la y = 8, polul temporal drept, fata dreapta a puntii          lichid si vase cu nume de tesut: pulvinarul inferior intre geniculati, lacunele de sub putamen
#   claustrul: foaia din spate-stanga (y < -13) si partea de jos din dreapta (z < -3), trasate pe scanare                      lamina terminalis: structura noua, foaia dintre ventriculul III si cisterna
#   hipotalamusul se opreste in spatele corpilor mamilari, dupa el cenusiul periventricular (structura noua); amigdala dreapta sub santul endorinal; nucleul cortical; puntile cenusii ale bratului anterior; limba putamenului de pe marginea palidului; insule desprinse
import sys,json,re;VOL=sys.argv[1];import numpy as np;from scipy.ndimage import distance_transform_edt as edt,label,gaussian_filter as gf,binary_dilation as dil,find_objects
W='/home/user/w/';OA=np.array([-72,-107.5,-69.]);OU=np.array([-98.05,-134.05,-72.05]);H=.2;V=np.load(VOL,mmap_mode='r');U=np.load(W+'ex/u200.npy',mmap_mode='r');s0=open(W+'scripts/acord_sectiuni.py').read();N={'__name__':'ac'};sys.argv=['x'];exec(compile(s0[:s0.index('def una(')],'ac','exec'),N);ID=N['ID']
nr=lambda r:np.array([k for k,i in enumerate(ID) if i and re.match('(?:'+r+')$',i)]);MA='-massa-alba-';e=lambda m:edt(m)*H;R=dict(np.load(W+'out/resturi.npz'))
class Cutie:
    def __init__(s,lo,hi,m=3.):
        s.lo,s.hi=np.array(lo,float),np.array(hi,float);a=np.round((s.lo-m-OU)/H).astype(int);b=np.round((s.hi+m-OU)/H).astype(int);s.o=OU+a*H;s.ax=[s.o[k]+H*np.arange(b[k]-a[k]) for k in range(3)];s.L=N['membrane'](np.asarray(V[np.ix_(*[np.round((s.ax[k]-OA[k])*2).astype(int) for k in(2,1,0)])]).copy(),s.ax).astype(np.int64);s.L0=s.L.copy()
        s.u=np.asarray(U[a[2]:b[2],a[1]:b[1],a[0]:b[0]]).astype(np.float32);s.Z,s.Y,s.X=np.meshgrid(s.ax[2],s.ax[1],s.ax[0],indexing='ij');s.in_=(s.X>=lo[0])&(s.X<=hi[0])&(s.Y>=lo[1])&(s.Y<=hi[1])&(s.Z>=lo[2])&(s.Z<=hi[2])
    def gata(s,t):
        d=s.L!=s.L0;C=np.where(dil(d,iterations=2),s.L+1,0).astype(np.uint16) # si vecinatatea, ca randurile de pixeli de la rotunjirea grilei de 0,5 mm sa primeasca acelasi nume
        j=len(R)//3;R['o%d'%j],R['C%d'%j],R['P%d'%j]=s.o,C,np.unique(s.L0[d]);N['RST_'].clear();N['RST_'].update(R)
        print(t,round(d.sum()*H**3,1),{(ID[a//4096]+' > '+ID[a%4096]).replace('massa-alba-',''):round(c*H**3,1) for a,c in zip(*np.unique(s.L0[d]*4096+s.L[d],return_counts=True)) if c*H**3>.4},flush=True)
def tesut(q,t,ct,pr=88,r=.35,dm=1.6,gol=True): # tesutul fara nume legat de structura ct printr-un miez mai gros de 2r ii ia numele; numele ei de pe lichid se sterge
    T=gf(q.u,.6)>pr;S=np.isin(q.L,ct);M=e(~(e(T)>r))<=r+.02;M&=T;k=q.in_&(q.L==0)&M;j,c=label(k|(S&T));bun=np.unique(j[S&T&(j>0)]);k&=np.isin(j,bun)&(e(~(S&T))<=dm);ix=edt(~(S&T),return_distances=False,return_indices=True);q.L[k]=q.L[tuple(ix)][k]
    if gol: q.L[q.in_&S&(gf(q.u,.6)<72)&(e(gf(q.u,.6)>=72)>.25)]=0
def majoritar(q,m): # numele vecinului cu cea mai lunga margine comuna
    b=(e(~m)<=.3)&~m&(q.L>0)&~np.isin(q.L,nr('ventriculus.*|aquaeductus.*'));u,c=np.unique(q.L[b],return_counts=True);return u[c.argmax()]
if __name__=='__main__':
    q=Cutie((-6,5.8,-15),(6,10,-2));tesut(q,'',nr('area-subcallosa-[sd]'),r=.7,dm=2.);q.gata('aria subcalosa')
    q=Cutie((13,-7,-51),(28,4,-42));tesut(q,'',nr('polus-temporalis-d|gyrus-parahippocampalis-d'),dm=2.2);q.gata('polul temporal drept')
    q=Cutie((5,-28,-46),(20,-12,-28));tesut(q,'',nr('pons'),r=1.5,dm=1.6,gol=False);q.gata('fata dreapta a puntii')
    q=Cutie((-20,-28,-46),(-5,-12,-28));tesut(q,'',nr('pons'),r=.5,dm=1.6,gol=False);q.gata('fata stanga a puntii')
    for g,s in(('s',-1),('d',1)):
        x=sorted((s*12.,s*26.));q=Cutie((x[0],-33,-10),(x[1],-26,-3));P=nr('nucleus-pulvinaris-inferior-'+g)[0];T=gf(q.u,.5)>112;M=e(T)>.95;j,c=label(M);w=np.bincount(j.ravel());w[0]=0;M=e(~(j==w.argmax()))<=1.05;k=q.in_&(q.L==P)&~(M&(gf(q.u,.5)>88))&(np.abs(q.X)<21);q.L[k]=0;q.gata('pulvinar inferior '+g)
        # hipotalamusul se opreste la capatul din spate al corpilor mamilari (Schindler 2013): planul y = -12,6 (z = -9) ... -13,3 (z = -3); peretele ventriculului III din spatele lui este tot diencefal, cenusiul periventricular
        x=sorted((s*0.,s*7.));q=Cutie((x[0],-26,-13),(x[1],-11.5,0),2.);k=q.in_&np.isin(q.L,nr('(hypothalamus[a-z-]*|nucleus-posterior-hypothalami|area-hypothalamica-[a-z-]*)-[sd]|hypothalamus'))&(q.Y< -12.6-(q.Z+9)/8);G_=nr('substantia-grisea-periventricularis-'+g)[0];q.L[k]=G_;k=q.L==G_;f=gf(k.astype(np.float32),1.5)>.5;ix=edt(k,return_distances=False,return_indices=True);d=k&~f;q.L[d]=q.L[tuple(ix)][d];j,c=label(q.L==G_);w=np.bincount(j.ravel())*H**3;w[0]=9e9;d=(w<2.)[j];q.L[d]=q.L0[d];q.L[d&k]=majoritar(q,d) if d.any() else 0;q.gata('hipotalamus '+g)
        # limba putamenului de pe marginea palidului: ce este mai subtire de 1,8 mm trece la capsula
        x=sorted((s*19.,s*31.));q=Cutie((x[0],-22,-3),(x[1],-4,11),4.);P=nr('putamen-'+g)[0];B=q.L==P;D=e(~(e(B)>.9))<=1.;k=q.in_&B&~D&(np.abs(q.X)<30.5);d=e(~np.isin(q.L,nr('globus-pallidus-lateralis-'+g)));k&=d<2.2;j,c=label(k);w=np.bincount(j.ravel())*H**3;k&=(w>1.)[j];al=nr('capsula-interna-[a-z-]*'+MA+g);ix=edt(~np.isin(q.L,al),return_distances=False,return_indices=True);q.L[k]=q.L[tuple(ix)][k];q.gata('limba putamenului '+g)
    # linia de pe planul median ramasa intre cele doua jumatati
    q=Cutie((-7,-26,-13),(7,-11.5,0),2.);k=q.in_&np.isin(q.L,nr('(hypothalamus[a-z-]*|nucleus-posterior-hypothalami|area-hypothalamica-[a-z-]*)-[sd]|hypothalamus'))&(q.Y< -12.6-(q.Z+9)/8);GP_=nr('substantia-grisea-periventricularis-[sd]');dd=[e(q.L!=t) for t in GP_];q.L[k]=np.where(dd[0]<dd[1],GP_[0],GP_[1])[k];q.gata('linia mediana')
    # hipotalamusul lateral, dreapta: dincolo de x = 9,4 tesutul de sub palid este substanta bazala, ca in stanga
    q=Cutie((9.3,-10,-14.5),(16,6,-7.5),2.);k=q.in_&np.isin(q.L,nr('(hypothalamus[a-z-]*|area-hypothalamica-lateralis)-d'))&(q.X>9.5+.12*np.clip(q.Y+2,0,9));q.L[k]=nr('substantia-alba-basalis'+MA+'d')[0];q.gata('hipotalamus lateral d')
    # amigdala dreapta: deasupra santului endorinal este substanta bazala; mai in spate, unde tesutul se continua cu amigdala, locul este al nucleului medial
    q=Cutie((13,-9.5,-13.6),(24.5,-.6,-6.4),2.);am=np.isin(q.L,nr('(nucleus-amygdalae-(corticalis|medialis)|area-transitionis-corticoamygdaloidea)-d'))&q.in_;zs=np.interp(q.Y,[-9.5,-8,-6,-4.6,-4.2],[-6.6,-8,-9.6,-11.2,-13.6]);k=am&(q.Z>zs)&~((q.L==nr('area-transitionis-corticoamygdaloidea-d')[0])&(q.Z<-12.4));q.L[k]=nr('substantia-alba-basalis'+MA+'d')[0];pj=k&(gf(q.u,.6)>70);jos=pj&(e(gf(q.u,.6)>75)<=1.3)&(q.X<19.);q.L[jos]=nr('substantia-perforata-anterior-d')[0]
    k=q.in_&(q.L==nr('nucleus-amygdalae-corticalis-d')[0]);q.L[k]=nr('nucleus-amygdalae-medialis-d')[0];k=q.in_&(q.L==nr('substantia-perforata-anterior-d')[0])&(q.Z>-10.4)&(q.Y<-.8);q.L[k]=nr('substantia-alba-basalis'+MA+'d')[0];q.gata('amigdala d')
    for g,s in(('s',-1),('d',1)):
        # nucleul cortical: fata mediala a amigdalei, imediat sub nucleul medial, deasupra ariei de tranzitie (Saygin 2017)
        x=sorted((s*13.,s*22.));q=Cutie((x[0],-9.5,-19),(x[1],-1.5,-9),2.);A_,C_=(nr(i+'-'+g)[0] for i in('area-transitionis-corticoamygdaloidea','nucleus-amygdalae-corticalis'));q.L[q.in_&(q.L==C_)]=nr('nucleus-amygdalae-medialis-'+g)[0];B=q.L==A_;T=gf(q.u,.6)>88;sf=np.where(B.any(0),B.shape[0]-1-B[::-1].argmax(0),0);vf=np.where(B.any((0,2)),(B.any(2)*np.arange(B.shape[0])[:,None]).max(0),0);vf=gf(vf.astype(float),4)[None,:,None]
        k=B&(np.arange(B.shape[0])[:,None,None]>vf-2.7/H)&(e(T)<=2.4)&q.in_&(q.Y<-2.2);k=gf(k.astype(np.float32),1.5)>.5;k&=B;q.L[k]=C_;q.gata('nucleul cortical '+g)
        # corpii mamilari: marginea laterala este capsula alba a corpului
        x=sorted((s*.0,s*8.));q=Cutie((x[0],-13,-18),(x[1],-4,-10.5),2.);M=nr('corpus-mammillare-'+g)[0];X=q.X*s;k=(q.L==M)&(X>2.6)&(((X-2.6)/2.75)**2+((q.Y+8.1)/3.6)**2+((q.Z+14.5)/3.)**2>1);q.L[k]=nr('area-hypothalamica-lateralis-'+g)[0];q.gata('corp mamilar '+g)
        # puntile cenusii dintre caudat si putamen: dungile luminoase din capsula interna si din baza coroanei radiate, citite pe scanarea la 0,2 mm
        x=sorted((s*7.,s*30.));q=Cutie((x[0],-24,-9),(x[1],28,24),1.);P=nr('pontes-grisei-caudolenticulares-'+g)[0];AL=nr('(capsula-interna-(crus-anterius|genu|crus-posterius)|corona-radiata-(anterior|superior))'+MA+g);K0=np.isin(q.L,AL);PV=q.L==P;K=K0|PV;u=gf(q.u,.6);cn=np.isin(q.L,nr('(nucleus-caudatus|putamen)-'+g));alt=~K&~cn&(q.L>0)
        md=lambda m,v,z_:gf(np.where(m,v,0),z_)/np.maximum(gf(m.astype(np.float32),z_),1e-4);alb=K&(u<np.percentile(u[K],60));w_=md(alb,u,8.);g_=md(cn&(u>np.percentile(u[cn],30)),u,12.);g_=np.where(gf(cn.astype(np.float32),12.)>.002,g_,np.percentile(u[cn],60));t=(u-w_)/np.maximum(g_-w_,15);k=K&(t>np.interp(q.Y,[-8,2,19,22],[.55,.45,.45,.75]))&((q.Y>=2)|(e(~alt)>.9));cz=(q.L==nr('nucleus-caudatus-'+g)[0]).any(2);zt=np.where(cz.any(0),q.ax[2][len(cz)-1-cz[::-1].argmax(0)],99.);zt=gf(zt,3);k&=~(q.Z>zt[None,:,None]-2.5) # banda luminoasa de pe marginea de sus a caudatului (fasciculul subcalosal) nu este punte
        j,c=label(k,np.ones((3,3,3)));w=np.bincount(j.ravel())*H**3;w[0]=0;k=(w>1.5)[j]&q.in_
        dn,ix=edt(~cn,return_indices=True);dn=dn*H;j,c=label(k&(dn>.7),np.ones((3,3,3)));w=np.bincount(j.ravel())*H**3;w[0]=0;tin=k&(e(~(w>.8)[j])<=.9)&((q.Y<20.5)|(dn>3.));mg=k&~tin&(dn<=np.where(q.Y<20.5,1.2,3.));ia=edt(~K0,return_distances=False,return_indices=True);q.L[PV]=q.L0[tuple(ia)][PV];q.L[tin]=P;q.L[mg]=q.L[tuple(ix)][mg];k=tin # fasiile lipite de nucleu, fara punte, sunt marginea nucleului
        for n in('nucleus-caudatus-','putamen-'): NC=nr(n+g)[0];M=k|(q.L==NC);D=e(~(e(M)>1.1))<=1.1;q.L[k&D&(e(~(q.L==NC))<2.)]=NC # marginea groasa, lipita de nucleu, este chiar nucleul
        q.gata('punti cenusii '+g)
    # lacunele de sub putamenul stang
    q=Cutie((-31,-3,-14),(-17,5,-8));I=gf(q.u,.6);j,c=label(I<68);w=np.bincount(j.ravel())*H**3;w[0]=0;k=q.in_&(w>1.2)[j]&(q.L>0);q.L[k]=0;q.gata('lacune')
    # claustrul din spate, stanga, si partea de jos a celui drept: linia de mijloc (z, x, jumatate de grosime) in sectiuni coronale
    CS={-14:[(8.4,-34.1,.35),(4.1,-34.9,.35),(1.1,-35.35,.4),(-1.1,-35,.4),(-3.1,-34.6,.35),(-5.5,-34.5,.3)],-15:[(9,-33.1,.35),(4.1,-34.4,.35),(1.1,-35.1,.4),(-2.1,-34.75,.35),(-5.5,-35,.3)],-16:[(9,-33,.35),(5.1,-33.95,.35),(2.8,-34.8,.4),(-.2,-34.9,.4),(-1.8,-34.9,.35),(-5.4,-36.2,.3)],
        -17:[(9,-32.4,.3),(3.8,-33.8,.35),(2.5,-34.4,.35),(.2,-34.8,.4),(-2.1,-35.3,.35),(-4.4,-36.2,.3)],-18:[(9,-32.2,.3),(3.8,-34.1,.35),(1.8,-34.9,.35),(-.8,-35.3,.35),(-2.8,-35.75,.3),(-5,-36.5,.3)],-19:[(9,-31.8,.3),(3.9,-33.8,.35),(1.6,-34.9,.35),(-.7,-35.4,.35),(-2.7,-36.,.3),(-5,-36.8,.3)],-20:[(9,-31.6,.3),(3.9,-33.6,.3),(1.9,-34.4,.35),(-.1,-35.1,.35),(-2,-35.75,.3),(-5,-36.8,.3)]}
    CD={4:[(0,34.2,.35),(-2,34.2,.6),(-4,33.8,.75),(-6,33.25,.8),(-8,32.65,.8),(-9.6,32.3,.6)],6:[(0,33.9,.3),(-2,34.05,.5),(-4,33.9,.7),(-6,33.2,.8),(-8,32.5,.8),(-10.2,31.8,.7)],8:[(0,33.1,.35),(-2,33.35,.4),(-4,33.35,.6),(-6,32.65,.75),(-8,31.6,.8),(-10,31.05,.8),(-12,29.65,.5)],10:[(0,32.2,.35),(-3,32.4,.45),(-5,32.2,.55),(-6.5,32.1,.8),(-8,31.5,.9),(-10,30.2,.9),(-11.8,28.9,.6)],
        12:[(0,31.2,.35),(-3,31.6,.4),(-5,31.6,.5),(-7,31.4,.6),(-9,30.4,.6),(-11,28.9,.55),(-12.7,27.2,.45)],14:[(0,30.3,.35),(-3,31.1,.35),(-5,31.3,.4),(-6.5,30.5,.5),(-8,29.5,.5),(-10,28.5,.5),(-12.4,26.6,.45)],16:[(0,29.9,.33),(-3,30.45,.33),(-4.5,30,.4),(-5.5,29.4,.4),(-7.5,27.9,.4),(-10,26.7,.4),(-12.4,25.1,.35)],18:[(0,29.2,.33),(-3,28.8,.33),(-5,27.6,.35),(-7,26.5,.35),(-9,25.8,.35),(-11.4,24.4,.33)],20:[(0,28.3,.3),(-3,27.6,.32),(-5,26.35,.32),(-7,25.65,.32),(-9,24.9,.32),(-11.2,24,.3)]}
    for g,s,D,(y0,y1),(z0,z1) in(('s',-1,CS,(-20.6,-13.2),(-5.4,8.6)),('d',1,CD,(4.5,20.6),(-12.6,-3.2))):
        xs=[p[1] for v in D.values() for p in v];q=Cutie((min(xs)-3.5,y0,z0),(max(xs)+3.5,y1,z1),2.);ys=sorted(D);zz=q.ax[2]
        f=lambda c:np.array([np.interp(zz,[p[0] for p in D[y]][::-1],[p[c] for p in D[y]][::-1]) for y in ys]) # np.interp cere z crescator
        jos=np.interp(q.ax[1],*(((-20.6,-19.6,-18.5,-17,-15.5,-13),(1.5,-2.,-4.,-5.1,-5.5,-5.5)) if g=='s' else ((4,5,6.5,8,10,12,14,16,18,19.6,20.6),(-5,-8.6,-10.6,-11.8,-12,-12.4,-12.3,-11.8,-10,-7.4,-4.6))));xc,hw=(np.stack([np.interp(q.ax[1],ys,a[:,k]) for k in range(len(zz))]) for a in(f(1),f(2)));xc=gf(xc,(2.5,4));K=nr('claustrum-'+g)[0];KB=q.L==K;zg,yy=np.meshgrid(zz,q.ax[1],indexing='ij');inn=(yy>=y0)&(yy<=y1)&(zg>=z0)&(zg<=z1);cl=KB.sum(2);cx=np.where(KB,q.X,0).sum(2)/np.maximum(cl,1);rg=(cl>0)&~inn&(e(~inn)<=1.4)&(np.abs(cx-xc)<2.2);co=gf(np.where(rg,cx-xc,0),5.)/np.maximum(gf(rg.astype(float),5.),1e-3);xc=xc+np.where(gf(rg.astype(float),5.)>.004,co,0)*np.exp(-(e(~rg)/2.2)**2) # foaia noua continua foaia veche la marginea cutiei
        pa=np.gradient(xc,H,axis=0);d=(q.X-xc[:,:,None])/np.sqrt(1+pa**2)[:,:,None];K=nr('claustrum-'+g)[0];EX,XT,IN=(nr(i+MA+g)[0] for i in('capsula-externa','capsula-extrema','substantia-alba-insulae'))
        sus=np.clip((zz-(z0-.0))/.8,0,1);nou=q.in_&(np.abs(d)<=hw[:,:,None])&(q.Z>=jos[None,:,None]);alb=np.isin(q.L,[EX,XT,IN,K,*nr('(fasciculus-uncinatus|substantia-alba-lobi-(frontalis|temporalis)|capsula-interna-[a-z-]*)'+MA+g)]);med=d*s<0
        dP=e(~(q.L==nr('putamen-'+g)[0]));q.L[q.in_&alb&(q.L==K)&med]=EX;q.L[q.in_&alb&(q.L==K)&~med]=XT;q.L[nou&alb]=K
        ix=edt(~(q.L==nr('putamen-'+g)[0]),return_distances=False,return_indices=True)[2];lat=(q.X-q.ax[0][ix])*s>.25;t=q.in_&alb&~nou&med&(q.Z>=jos[None,:,None]);q.L[t&(np.abs(d)<=3.2)&(dP<=3.2)&(lat|~np.isin(q.L,nr('capsula-interna-[a-z-]*'+MA+g)))]=EX;t=q.in_&alb&~nou&~med&(q.L==EX);q.L[t]=XT;q.gata('claustrul '+g)
    # lamina terminalis: tesutul subtire din fata ventriculului III, de sub comisura anterioara pana la chiasma
    q=Cutie((-6,1.5,-20.4),(6,8,-5.2),2.);I=gf(q.u,.5);LT=nr('lamina-terminalis')[0]
    # fata dinainte a ventriculului (z, y la mijloc, coltul stang x y, coltul drept x y), citita pe sectiuni axiale; lama = tesutul de cel mult 1,1 mm din fata ei
    LA=np.array([(-20,6.3,-4.4,4.6,4.2,4.6),(-19,5.95,-4.8,4,4.35,4),(-17.5,6,-5.1,3.4,4.35,3.4),(-16,5.9,-4.2,3.4,3.8,3.5),(-14.5,5.3,-3.2,4.3,2.8,4.5),(-13,5.35,-2.65,4.6,2.25,4.6),(-11.5,5.5,-2.1,4.9,2.05,4.9),(-10,5.4,-2.1,4.6,2,4.5),(-8.5,4.9,-1.9,4.2,1.7,4.2),(-7.6,4.65,-1.5,4.3,1.3,4.3),(-6.8,4.4,-1.2,4.2,1.1,4.2),(-5.6,4.1,-1.,4,1,4)])
    f=lambda c:np.interp(q.ax[2],LA[:,0],LA[:,c])[:,None];x_=q.ax[0][None];t=np.where(x_<0,x_/f(2),x_/f(4));yf=f(1)+(np.where(x_<0,f(3),f(5))-f(1))*np.abs(t)**2.4;V3=(I<92)&(q.Y<yf[:,None]+.25)&(np.abs(t)<1.15)[:,None]&(q.Y>yf[:,None]-1.6);gros=np.interp(q.ax[2],[-9,-7.6],[.95,1.15])[:,None,None]
    k=(e(~V3)<=gros)&(I>=92)&(q.Y>yf[:,None]-.35)&(np.abs(t)<=1.)[:,None]&(q.Z<-5.4)&(q.Z>-19.7)&(q.L!=nr('chiasma-opticum')[0])&(q.L!=nr('commissura-anterior[a-z-]*')[0]);g_=gf(k.astype(np.float32),.7)>.42;k=g_&(I>80)&(q.L!=nr('chiasma-opticum')[0]);j,c=label(k,np.ones((3,3,3)));w=np.bincount(j.ravel());w[0]=0;k=j==w.argmax()
    q.in_[:]=True;q.L[k]=LT;q.gata('lama terminala');np.savez_compressed(W+'out/lama_terminala.npz',o=q.o,m=k)
    # tesutul de deasupra nervului optic, lateral de nucleul supraoptic, este substanta perforata, nu aria subcaloasa
    for g,s in(('s',-1),('d',1)):
        x=sorted((s*5.4,s*12.));q=Cutie((x[0],-1.5,-18.5),(x[1],6.6,-13.4),2.);k=q.in_&(q.L==nr('area-subcallosa-'+g)[0]);q.L[k]=nr('substantia-perforata-anterior-'+g)[0];q.gata('deasupra nervului optic '+g)
    # insule desprinse: iau numele vecinului cu cea mai lunga margine comuna
    for c0,v,*nv in(((-31.5,-.4,-5.8),'gyrus-longus-et-sulcus-centralis-insulae-s','putamen-s'),((14.9,-.3,-13.2),'area-transitionis-corticoamygdaloidea-d','substantia-perforata-anterior-d'),((30.4,-9.4,-10.1),'claustrum-d'),((10,-10.8,-2.2),'substantia-alba-basalis'+MA+'d'),((-35,-10,0),'capsula-externa'+MA+'s'),((-31,-2,-10),'substantia-alba-insulae'+MA+'s'),((3,-22,-1),'thalamus-d'),((-19,-5,-10),'substantia-alba-lobi-temporalis'+MA+'s')):
        q=Cutie(np.array(c0)-6.,np.array(c0)+6.,2.);j,c=label(q.L==nr(v)[0]);d=np.sqrt((q.X-c0[0])**2+(q.Y-c0[1])**2+(q.Z-c0[2])**2);dm=np.full(c+1,99.);np.minimum.at(dm,j.ravel(),d.ravel());dm[0]=99;w=np.bincount(j.ravel())*H**3;b=np.flatnonzero((dm<3)&(w<45))
        for t in b: m=j==t;q.L[m]=nr(nv[0])[0] if nv else majoritar(q,m)
        q.gata('insula '+str(c0)+' '+v)
    # insulele mici (0,4 - 5 mm3) de substanta alba, campuri perizonale, claustru sau picior peduncular din mijlocul altei structuri iau numele vecinului
    import types;q=Cutie((-31,-26,-22),(31,27,21),.4);tot=0
    for v in nr('(basis-pedunculi|campi-perizonales|area-subcallosa|claustrum|capsula-(externa|extrema|interna-(genu|crus-posterius|pars-retrolentiformis))-massa-alba|fasciculus-uncinatus-massa-alba|substantia-alba-[a-z-]*|substantia-perforata-anterior|corpus-amygdaloideum|area-transitionis-corticoamygdaloidea)-[sd]'):
        j,c=label(q.L==v);w=np.bincount(j.ravel())*H**3;b=[t for t in range(1,c+1) if .4<w[t]<(5 if 'corpus-am' not in ID[v] else 7)];sl=find_objects(j)
        for t in b:
            s_=sl[t-1]
            if any(a.start<3 or a.stop>n-3 for a,n in zip(s_,q.L.shape)): continue
            s_=tuple(slice(max(a.start-8,0),a.stop+8) for a in s_);p=types.SimpleNamespace(L=q.L[s_].copy(),L0=q.L0[s_].copy(),o=q.o+H*np.array([s_[2].start,s_[1].start,s_[0].start]));m=j[s_]==t;p.L[m]=majoritar(p,m);q.L[s_]=p.L;tot+=1
            d=p.L!=p.L0;C=np.where(dil(d,iterations=2),p.L+1,0).astype(np.uint16);k=len(R)//3;R['o%d'%k],R['C%d'%k],R['P%d'%k]=p.o,C,np.unique(p.L0[d])
    d=q.L!=q.L0;print('insule mici',tot,round(d.sum()*H**3,1),{(ID[a//4096]+' > '+ID[a%4096]).replace('massa-alba-',''):round(c*H**3,1) for a,c in zip(*np.unique(q.L0[d]*4096+q.L[d],return_counts=True)) if c*H**3>.8})
    np.savez_compressed(W+'out/resturi.npz',**R)
