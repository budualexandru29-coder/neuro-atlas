# Regiunea septala (a cincisprezecea verificare): nucleii septali, banda diagonala Broca, aria subcalosa si nucleul accumbens, desenate pe scanarea de 0,2 mm in sectiuni coronale (y = 4…14).
# Pe scanare se vad: arcul septal de deasupra girului paraterminal, banda inchisa care coboara lateral spre substanta perforata (banda diagonala in dreptul comisurii anterioare, substanta alba subcalosa in fata ei),
# girul deschis la culoare medial si accumbensul lateral. In harta veche locul era impartit in petice (substanta alba bazala, frontala, aria subcalosa).
#   python3 septal.py VOLUM_0,5mm.npy -> out/septal.npz (o, C la 0,2 mm: eticheta noua + 1 sau 0, P)
import sys,json,re;VOL=sys.argv[1];import numpy as np;from scipy.ndimage import distance_transform_edt as edt,label,gaussian_filter as gf;from PIL import Image,ImageDraw
W='/home/user/w/';ID=['']+[s['id'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']];OA=np.array([-72,-107.5,-69.]);H=.2;V=np.load(VOL,mmap_mode='r');s0=open(W+'scripts/acord_sectiuni.py').read();N={'__name__':'ac'};sys.argv=['x'];exec(compile(s0[:s0.index('def una(')],'ac','exec'),N);N['RST_'].clear()
U=np.load(W+'ex/u200.npy',mmap_mode='r');OU=np.array([-98.05,-134.05,-72.05]);nr=lambda r:np.array([k for k,i in enumerate(ID) if i and re.match('(?:'+r+')$',i)])
# marginea laterala a benzii (spre accumbens / nucleul patului striei terminale), de sus in jos
E={'s':{4:[(-3.6,0),(-3.8,-2),(-4.5,-5),(-6,-7),(-7.3,-9),(-8.3,-12),(-8.6,-14)],5:[(-4.6,0),(-5.,-1.6),(-4.8,-3),(-5.2,-5),(-6.2,-7),(-7.4,-9),(-8.2,-11),(-8.6,-14)],6:[(-5.5,0),(-5.9,-2.6),(-4.9,-3.6),(-4.8,-4.8),(-5.5,-6.8),(-6.5,-8.5),(-7.3,-10.5),(-8.3,-14)],
 7:[(-6.2,0),(-6.2,-3.9),(-5.2,-4.3),(-5.3,-5.8),(-6,-7.5),(-7,-9.5),(-7.8,-11.5),(-8.6,-14)],8:[(-6.1,0),(-6.1,-4.2),(-5.8,-5.4),(-6.2,-7),(-6.8,-8.7),(-7.7,-10.8),(-9.2,-14)],10:[(-5.8,0),(-5.7,-4.7),(-6.2,-6),(-6.9,-8),(-7.5,-10),(-8.3,-12),(-9.4,-14)],12:[(-5.5,0),(-5.5,-4.5),(-6.2,-6.3),(-7,-8),(-8,-10.2),(-9.2,-12.5),(-10,-14)],14:[(-5.6,0),(-5.6,-4.5),(-6.4,-6.4),(-7.2,-8.5),(-8.6,-11),(-10,-12),(-12,-14)]},
 'd':{4:[(3.2,0),(3.4,-2),(4.5,-5.5),(6,-8),(7.5,-11),(8.2,-14)],5:[(4,0),(4.4,-1.4),(4.2,-2.6),(4.3,-4),(5,-5.5),(6,-7.5),(7.2,-9.5),(7.8,-11.5),(8.3,-14)],6:[(5,0),(5,-2.5),(4.2,-3.2),(4.3,-4.6),(5.2,-6.5),(6.2,-8.5),(7.1,-10.5),(7.9,-14)],7:[(5.7,0),(5.6,-3.5),(4.4,-4.1),(4.5,-5.8),(5.3,-7.8),(6.4,-9.7),(7,-11.5),(7.4,-14)],
 8:[(5.6,0),(5.5,-4.6),(4.9,-5.2),(5.1,-6.5),(5.8,-8.2),(6.6,-9.8),(6.9,-11.2),(7,-14)],10:[(5.2,0),(5.2,-5),(5.6,-7),(6.2,-9),(7,-11),(8.3,-14)],12:[(4.9,0),(4.9,-4.2),(5.4,-6),(6.1,-8),(6.9,-10),(7.6,-11.7),(9,-14)],14:[(5,0),(5,-4.5),(5.5,-6),(6.4,-8),(7.5,-10),(8.6,-11.7),(11,-14)]}}
# marginea girului paraterminal / ariei subcalose (sub si medial de linie), de la mijloc in jos
G={'s':{6:[(0,-9),(-3,-13.9),(-3.1,-14)],7:[(0,-6),(-1.5,-6),(-3.2,-6.3),(-4.2,-7.5),(-5,-9),(-6,-11),(-7.4,-14)],8:[(0,-2.7),(-1.2,-2.9),(-2.5,-3.2),(-3.6,-4.3),(-4.1,-6),(-4.8,-8),(-5.9,-10.3),(-7.6,-14)],10:[(0,-2.3),(-1.5,-2.2),(-2.8,-2.4),(-3.9,-3.4),(-4.5,-5),(-4.8,-7),(-5.3,-9),(-5.9,-11),(-6.9,-14)],
 12:[(0,-1.8),(-.8,-1.8),(-2.5,-2.1),(-3.7,-3.2),(-4.6,-5),(-5.1,-6.5),(-5.7,-8.5),(-6.4,-10.5),(-7.7,-14)],14:[(0,-1.6),(-.8,-1.6),(-2.4,-1.9),(-3.7,-3),(-4.5,-5),(-5.1,-7),(-5.7,-9),(-6.4,-11),(-7.4,-14)]},
 'd':{7:[(0,-12),(3,-13.9),(3.1,-14)],8:[(0,-2.7),(1.2,-2.9),(2.4,-3.2),(3,-4.3),(3.6,-6),(4.3,-8),(5.1,-10),(6.1,-11.9),(7,-14)],10:[(0,-2.3),(1.4,-2),(2.6,-2.3),(3.6,-3.4),(4.2,-5),(4.6,-7),(4.9,-9),(5.2,-11),(6,-14)],12:[(0,-1.8),(.8,-1.9),(2,-2),(3.2,-3),(4,-4.4),(4.5,-6),(5,-8),(5.4,-10),(6.5,-14)],14:[(0,-1.6),(.8,-1.6),(2,-2),(3.2,-3),(4,-4.5),(4.5,-6.5),(5,-8.5),(5.8,-10.5),(8,-14)]}}
# santul dintre emisfere, unde sunt doar vase si pie
M={5.6:[(0,-4.6),(-.2,-5.4),(.2,-5.4)],6:[(0,-4),(-.3,-6.5),(-1.1,-7.9),(-2.8,-9.2),(-4.3,-10.7),(-6.5,-12.3),(-7.4,-14),(5.3,-14),(3,-10.7),(1.7,-8.3),(.7,-6),(.1,-4.3)],7:[(-.1,-3),(-.9,-4.5),(-1.6,-6),(-2.9,-8),(-4.3,-10),(-4.2,-14),(6.2,-14),(3.4,-10.2),(2.2,-8),(1.4,-6),(.7,-4.3)],8:[(0,-3.7),(-.5,-4.2),(-.8,-6),(-1.5,-8.5),(-2.1,-11),(-3.4,-14),(4.6,-14),(3,-12.5),(1.8,-10.5),(.8,-8.5),(.4,-6),(.2,-4.2)]}
ZS=([3,5,6,7,8,10,12,14],[-3.5,-4.2,-4.2,-4.6,-4.6,-4.9,-4.4,-4.4]) # hotarul de jos al septului
lo,hi=np.array([-14,2.6,-13.6]),np.array([14,14.,3.4])
if __name__=='__main__':
    m_=2.;a=np.round((lo-m_-OU)/H).astype(int);b=np.round((hi+m_-OU)/H).astype(int);o=OU+a*H;ax=[o[e]+H*np.arange(b[e]-a[e]) for e in range(3)];L=N['membrane'](np.asarray(V[np.ix_(*[np.round((ax[k]-OA[k])*2).astype(int) for k in(2,1,0)])]).copy(),ax)
    Z,Y,X=np.meshgrid(ax[2],ax[1],ax[0],indexing='ij');in_=(X>=lo[0])&(X<=hi[0])&(Y>=lo[1])&(Y<=hi[1])&(Z>=lo[2])&(Z<=hi[2]);nz,ny,nx=L.shape;K=4
    def camp(D,poli): # distante cu semn in plan, interpolate de la o sectiune la alta
        ys=sorted(D);F=[]
        for y in ys:
            im=Image.new('L',(nx*K,nz*K));p=[((x-o[0])/H*K+K/2,(z-o[2])/H*K+K/2) for x,z in poli(D[y])];ImageDraw.Draw(im).polygon(p,fill=1);q=np.asarray(im)>0;F.append(((edt(q)-edt(~q))*H/K).reshape(nz,K,nx,K).mean((1,3)))
        F=np.array(F);j=np.clip(np.searchsorted(ys,ax[1])-1,0,len(ys)-2);t=np.clip((ax[1]-np.array(ys)[j])/(np.array(ys)[j+1]-np.array(ys)[j]),0,1);return gf((F[j]*(1-t)[:,None,None]+F[j+1]*t[:,None,None]).transpose(1,0,2),(.8,2.,.8))
    C=np.zeros(L.shape,np.uint16);T=gf(np.asarray(U[a[2]:b[2],a[1]:b[1],a[0]:b[0]]).astype(np.float32),.5)>78;R={};zs=np.interp(Y,*ZS)
    Pm=nr('area-subcallosa-[sd]|stria-diagonalis-[sd]|nuclei-septales|nucleus-accumbens-[sd]|substantia-alba-(basalis|lobi-frontalis)-massa-alba-[sd]|capsula-interna-[a-z-]*-massa-alba-[sd]|forceps-minor-massa-alba-[sd]|corpus-callosum-[a-z-]*|commissura-anterior-massa-alba-[sd]');m=in_&np.isin(L,Pm)
    mij=(camp({5:[(0,8),(0,-16)],14:[(0,8),(0,-16)]},lambda p:p+[(-30,-16),(-30,8)]))
    for g,s in(('s',-1),('d',1)):
        ap=(X<0) if g=='s' else(X>=0);lat=camp(E[g],lambda p:[(p[0][0],8)]+p+[(p[-1][0],-20),(s*40,-20),(s*40,8)])>0;gir=camp(G[g],lambda p:p+[(p[-1][0],-20),(-s*3,-20),(-s*3,p[0][1])])>0;i_=lambda n:nr(n)[0]
        med=m&ap&~lat;F_=i_('substantia-alba-lobi-frontalis-massa-alba-'+g);n=np.where(Z>zs,i_('nuclei-septales'),np.where(Y<7.5,i_('stria-diagonalis-'+g),F_));n[gir]=i_('area-subcallosa-'+g);n[(Y>13.6)&(n==i_('nuclei-septales'))]=0;n[gir&np.isin(L,nr('area-subcallosa-[sd]'))]=0
        C[med&(n>0)]=n[med&(n>0)]+1
        # lateral: peticele primesc numele vecin; ce era deja accumbens ramane
        q=m&ap&lat&(Y<14)&~np.isin(L,nr('nucleus-accumbens-[sd]|capsula-interna-[a-z-]*-massa-alba-[sd]|corpus-callosum-[a-z-]*|commissura-anterior-massa-alba-[sd]|forceps-minor-massa-alba-[sd]'))&(np.abs(X)<9.5)&(Z<1)&(Z>-12.5)
        q&=np.isin(L,nr('area-subcallosa-[sd]|stria-diagonalis-[sd]|nuclei-septales|substantia-alba-(basalis|lobi-frontalis)-massa-alba-[sd]'))
        v=np.isin(L,nr('nucleus-(accumbens|interstitialis-striae-terminalis)-%s|nuclei-cholinergici-prosencephali-basalis-%s|area-hypothalamica-lateralis-%s|commissura-anterior|substantia-perforata-anterior-%s|putamen-%s'%((g,)*5)));d,ix=edt(~v,return_indices=True);k=L[tuple(ix)];q&=d*H<2.2;C[q]=k[q]+1
    sant=(camp(M,lambda p:p)>0)&(Y>5.8)&(Y<8.6)&in_&np.isin(L,nr('area-subcallosa-[sd]|stria-diagonalis-[sd]|nuclei-septales|substantia-alba-basalis-massa-alba-[sd]'));C[sant]=1
    C[~T&(C>0)&(C!=1)&(edt(T)*0==0)&(C-1==L)]=0;C[C==L+1]=0
    for u_ in np.unique(C[C>0]): print(ID[u_-1] or '(lichid)',round((C==u_).sum()*H**3,1),{ID[k]:round(c_*H**3,1) for k,c_ in zip(*np.unique(L[C==u_],return_counts=True)) if c_*H**3>1},flush=True)
    np.savez_compressed(W+'out/septal.npz',o=o,C=C,P=Pm)
