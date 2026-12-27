# Petice de nume in jurul nucleilor profunzi (a cincisprezecea verificare). In zona dintre amigdala si coada putamenului, si medial de palidum, numele veneau din patratele ale mai multor harti.
# In fiecare cutie tesutul se imparte dupa scanare in cenusiu si alb (pragul = jumatatea dintre mediile celor doua clase in cutie); un voxel al carui nume e din clasa gresita primeste numele vecin din clasa buna,
# apoi hotarele dintre numele aceleiasi clase se netezesc prin vot local.   python3 petice.py VOLUM_0,5mm.npy -> adauga harti in out/resturi.npz (dupa septal.py si resturi.py)
import sys,json,re;VOL=sys.argv[1];import numpy as np;from scipy.ndimage import distance_transform_edt as edt,label,gaussian_filter as gf
W='/home/user/w/';ID=['']+[s['id'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']];OA=np.array([-72,-107.5,-69.]);H=.2;V=np.load(VOL,mmap_mode='r');s0=open(W+'scripts/acord_sectiuni.py').read();N={'__name__':'ac'};sys.argv=['x'];exec(compile(s0[:s0.index('def una(')],'ac','exec'),N)
U=np.load(W+'ex/u200.npy',mmap_mode='r');OU=np.array([-98.05,-134.05,-72.05]);nr=lambda r:np.array([k for k,i in enumerate(ID) if i and re.match('(?:'+r+')$',i)])
MA='-massa-alba-';LOC=[] # cutia, numele cenusii, numele albe, sigma votului (mm), redenumiri fixe (conditie, nume vechi, nume nou)
for g in 'sd':
    s=-1 if g=='s' else 1;x=sorted((s*23.5,s*38.));y=sorted((s*3.5,s*17.))
    LOC.append(((x[0],-14.6,-18),(x[1],-4,-6.5),'(putamen|nucleus-caudatus|nucleus-amygdalae-[a-z-]*|corpus-amygdaloideum)-'+g,'(substantia-alba-(basalis|lobi-temporalis)|fasciculus-uncinatus|stratum-sagittale)'+MA+g+'|stria-terminalis-'+g,.7,[(lambda X,Y,Z:Z>-90,'corpus-amygdaloideum-'+g,'nucleus-amygdalae-centralis-'+g,0)]))
    LOC.append(((y[0],-6,-11),(y[1],7,13),None,'(capsula-interna-[a-z-]*|substantia-alba-basalis)'+MA+g,1.,[(lambda X,Y,Z:(Y>=-1)&(Z>-1),'capsula-interna-crus-posterius'+MA+g,'capsula-interna-genu'+MA+g,.0),(lambda X,Y,Z:(Y>=-2.5)&(Z<=-1),'capsula-interna-(crus-posterius|genu)'+MA+g,'substantia-alba-basalis'+MA+g,.0),(lambda X,Y,Z:Z<-6,'capsula-interna-crus-posterius'+MA+g,'substantia-alba-basalis'+MA+g,.0)]))
    x=sorted((s*13.,s*24.));LOC.append(((x[0],-31,-40.5),(x[1],-22,-22),None,'pons|corpus-medullare-cerebelli-arbor-vitae',.6,[(lambda X,Y,Z:Z>-90,'corpus-medullare-cerebelli-arbor-vitae','pons',0)])) # fasii pe fata laterala a puntii
    x=sorted((s*0.,s*7.));LOC.append(((x[0],-24,-9),(x[1],-5,0),None,'(hypothalamus-regio-mammillaris|nucleus-posterior-hypothalami|nucleus-dorsomedialis-hypothalami|area-hypothalamica-lateralis|campi-perizonales|hypothalamus|thalamus|nucleus-mediodorsalis-thalami-pars-medialis)-'+g,.8,[])) # peretele ventriculului III sub talamus
# insule: bucati mici desprinse de structura lor (centru, nume, numele care le ia locul)
INS=[((-13,-3,-12),'capsula-interna-crus-posterius'+MA+'s','substantia-alba-basalis'+MA+'s'),((10,-5,-11),'capsula-interna-crus-posterius'+MA+'d','substantia-alba-basalis'+MA+'d'),((-34,-15,-9),'capsula-interna-crus-posterius'+MA+'s','substantia-alba-lobi-temporalis'+MA+'s'),((-33,-29,-8),'substantia-alba-lobi-temporalis'+MA+'s','capsula-interna-pars-retrolentiformis'+MA+'s'),
 ((22,-12,-9),'substantia-alba-basalis'+MA+'d','substantia-alba-lobi-temporalis'+MA+'d'),((1,-12,-11),'campi-perizonales-d','hypothalamus-regio-mammillaris-d'),((-13,-5,-10),'hypothalamus-regio-tuberalis-s','substantia-alba-basalis'+MA+'s'),((0,-8,-11),'substantia-alba-basalis'+MA+'s','nucleus-posterior-hypothalami-s')]
def vot(L,B,m,s): # numele cu cea mai mare pondere in jur, numai printre cele din B
    best=np.full(L.shape,-1.,np.float32);n=L.copy()
    for u_ in np.unique(L[m]):
        if u_ in B: w=gf((L==u_).astype(np.float32),s/H);k=m&(w>best);best[k]=w[k];n[k]=u_
    return n
if __name__=='__main__':
    R=dict(np.load(W+'out/resturi.npz'));i0=len(R)//3
    for i,(lo,hi,ce,al,s,rd) in enumerate(LOC):
        m_=4.;a=np.round((np.array(lo)-m_-OU)/H).astype(int);b=np.round((np.array(hi)+m_-OU)/H).astype(int);o=OU+a*H;ax=[o[e]+H*np.arange(b[e]-a[e]) for e in range(3)];L=N['membrane'](np.asarray(V[np.ix_(*[np.round((ax[k]-OA[k])*2).astype(int) for k in(2,1,0)])]).copy(),ax);L0=L.copy()
        Z,Y,X=np.meshgrid(ax[2],ax[1],ax[0],indexing='ij');in_=(X>=lo[0])&(X<=hi[0])&(Y>=lo[1])&(Y<=hi[1])&(Z>=lo[2])&(Z<=hi[2]);A=nr(al);r=gf(np.asarray(U[a[2]:b[2],a[1]:b[1],a[0]:b[0]]).astype(np.float32),1.5)
        for f,v,n,_ in rd: L[in_&f(X,Y,Z)&np.isin(L,nr(v))]=nr(n)[0]
        if ce:
            G=nr(ce);ad=lambda B:(edt(np.isin(L,B))*H>.8)&in_;AM=nr('nucleus-(amygdalae|caudatus)[a-z-]*');mg,ma=np.median(r[ad(AM)]),np.median(r[ad(A)]);T=mg*.6+ma*.4;print('praguri',mg,ma,T)
            # numai tesutul deschis la culoare, lipit de un nucleu si departe de claustru si capsule, trece la cenusiu; ce poarta deja nume cenusiu ramane cenusiu
            g_=np.isin(L,G);cl=edt(~np.isin(L,nr('(claustrum|capsula-(externa|extrema)|substantia-alba-insulae)[a-z-]*')))*H>1.2;j,c=label((g_|(r>T))&in_&(g_|(np.isin(L,A)&cl)));nou=(j>0)&~g_&(np.isin(j,np.unique(j[g_]))) ;j,c=label(gf((g_|nou).astype(np.float32),2.)>.5);nou&=j>0;j,c=label(nou);w=np.bincount(j.ravel())*H**3;nou&=(w>=1.5)[j]
            ix=edt(~g_,return_distances=False,return_indices=True);L[nou]=L[tuple(ix)][nou];n=vot(L,G,in_&(g_|nou),s);k=in_&(g_|nou);L[k]=n[k];k=in_&np.isin(L,A);n=vot(L,A,k,s);L[k]=n[k]
        else: q=in_&np.isin(L,A);n=vot(L,A,q,s);L[q]=n[q]
        C=np.where(L!=L0,L+1,0).astype(np.uint16);print(i,round((C>0).sum()*H**3,1),{(ID[u//4096]+' > '+ID[u%4096]).replace('massa-alba-',''):round(c_*H**3,1) for u,c_ in zip(*np.unique(L0[C>0].astype(np.int64)*4096+L[C>0],return_counts=True)) if c_*H**3>4},flush=True)
        R['o%d'%(i0+i)],R['C%d'%(i0+i)],R['P%d'%(i0+i)]=o,C,np.unique(L0[C>0])
    N['RST_'].clear();N['RST_'].update(R);k0=len(R)//3
    for i,(c0,v,n) in enumerate(INS):
        a=np.round((np.array(c0)-8.-OU)/H).astype(int);o=OU+a*H;ax=[o[e]+H*np.arange(81) for e in range(3)];L=N['membrane'](np.asarray(V[np.ix_(*[np.round((ax[k]-OA[k])*2).astype(int) for k in(2,1,0)])]).copy(),ax);j,c=label(L==nr(v)[0]);w=np.bincount(j.ravel())*H**3;w[0]=0
        d=np.sqrt(sum((q-x)**2 for q,x in zip(np.meshgrid(ax[2],ax[1],ax[0],indexing='ij'),c0[::-1])));mg=np.zeros(c+1,bool)
        for e in range(3): mg[np.unique(np.take(j,[0,80],e))]=True
        dm=np.full(c+1,99.);np.minimum.at(dm,j.ravel(),d.ravel());bun=(w<60)&~mg&(dm<3.5);bun[0]=False;C=np.where(bun[j],nr(n)[0]+1,0).astype(np.uint16);print('insula',c0,v,'->',n,round((C>0).sum()*H**3,1),flush=True);R['o%d'%(k0+i)],R['C%d'%(k0+i)],R['P%d'%(k0+i)]=o,C,nr(v)
    np.savez_compressed(W+'out/resturi.npz',**R)
