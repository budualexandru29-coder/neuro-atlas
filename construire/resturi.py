# Resturi de nume (a cincisprezecea verificare), gasite cautand voxeli aflati departe de structura de care tin: capsula externa sub putamen, la mai mult de 2,5 mm de claustru, unde este tesut cenusiu (putamen, substanta
# perforata, cortexul insulei), si nucleul reticular in spatele corpilor geniculati, in jurul vaselor. Fiecare loc primeste numele vecinului cel mai apropiat din lista lui.
#   python3 resturi.py VOLUM_0,5mm.npy -> out/resturi.npz (o_i, C_i la 0,2 mm: eticheta noua + 1 sau 0; P_i = etichetele care pot fi inlocuite)
import sys,json,re;VOL=sys.argv[1];import numpy as np;from scipy.ndimage import distance_transform_edt as edt,label,gaussian_filter as gf
W='/home/user/w/';ID=['']+[s['id'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']];OA=np.array([-72,-107.5,-69.]);H=.2;V=np.load(VOL,mmap_mode='r');s0=open(W+'scripts/acord_sectiuni.py').read();N={'__name__':'ac'};sys.argv=['x'];exec(compile(s0[:s0.index('def una(')],'ac','exec'),N);N['RST_'].clear()
U=np.load(W+'ex/u200.npy',mmap_mode='r');OU=np.array([-98.05,-134.05,-72.05]);nr=lambda r:np.array([k for k,i in enumerate(ID) if i and re.match(r,i)])
CX='(capsula-externa|substantia-alba-insulae|capsula-extrema)-massa-alba-';CN='(putamen|nucleus-accumbens|commissura-anterior|globus-pallidus-lateralis|substantia-perforata-anterior|sulcus-circularis-insulae-pars-anterior|gyri-orbitales|area-amygdaloidea-anterior|nucleus-amygdalae-[a-z-]*|area-transitionis-corticoamygdaloidea|nuclei-cholinergici-prosencephali-basalis)(-[sd])?$'
# cutia, ce se inlocuieste, de ce trebuie sa fie departe (nume, mm), numele care se intind (None = orice, si lichidul)
LOC=[]
for g,x0,x1 in(('s',-33.,-13.),('d',13.,33.)):
    LOC+=[((x0,-7,-16),(x1,9,-3),CX+g,('claustrum-'+g,2.5),CN),((x0,9,-16),(x1,21,-3),'capsula-externa-massa-alba-'+g,('claustrum-'+g,4.),'(substantia-alba-lobi-frontalis|substantia-alba-insulae|fasciculus-uncinatus)-massa-alba-'+g),((min(x0,-26) if g=='s' else 13,-34,-14),(-13 if g=='s' else 26,-25.2,-3.5),'nucleus-reticularis-thalami-'+g,None,None)]
if __name__=='__main__':
    R={}
    for i,(lo,hi,ce,dep,cine) in enumerate(LOC):
        m_=4.;a=np.round((np.array(lo)-m_-OU)/H).astype(int);b=np.round((np.array(hi)+m_-OU)/H).astype(int);o=OU+a*H;ax=[o[e]+H*np.arange(b[e]-a[e]) for e in range(3)];L=N['membrane'](np.asarray(V[np.ix_(*[np.round((ax[k]-OA[k])*2).astype(int) for k in(2,1,0)])]).copy(),ax)
        Z,Y,X=np.meshgrid(ax[2],ax[1],ax[0],indexing='ij');in_=(X>=lo[0])&(X<=hi[0])&(Y>=lo[1])&(Y<=hi[1])&(Z>=lo[2])&(Z<=hi[2]);B=nr(ce);m=np.isin(L,B)&in_
        if dep: # departarea se masoara in harta de 0,5 mm, pe o cutie mai mare
            q=[np.arange(max(int((o[e]-OA[e])*2)-30,0),min(int((ax[e][-1]-OA[e])*2)+30,V.shape[2-e])) for e in range(3)];D=edt(~np.isin(np.asarray(V[np.ix_(q[2],q[1],q[0])]),nr(dep[0]+'$')))*.5;k=[np.round((ax[e]-OA[e])*2).astype(int)-q[e][0] for e in range(3)];m&=gf(D[np.ix_(k[2],k[1],k[0])],1.5)>dep[1]
        j,t=label(m,np.ones((3,3,3)));c=np.bincount(j.ravel())*H**3;c[0]=0;m=(c>=(1.5 if dep else .2))[j]
        v=np.isin(L,nr(cine)) if cine else ~np.isin(L,B);d,ix=edt(~v,return_indices=True);n=L[tuple(ix)];
        if cine is None: r=gf(np.asarray(U[a[2]:b[2],a[1]:b[1],a[0]:b[0]]).astype(np.float32),.6);n=np.where((r<70),0,n) # vasele din cisterna
        # hotarul dintre doi vecini se netezeste
        us=np.unique(n[m]);best=np.full(L.shape,-1.,np.float32);nn=n.copy()
        for u_ in us: w=gf((n==u_).astype(np.float32),2.);k=w>best;best[k]=w[k];nn[k]=u_
        C=np.where(m,nn+1,0).astype(np.uint16);print(ce,round(m.sum()*H**3,1),{ID[a_-1]:round(c_*H**3,1) for a_,c_ in zip(*np.unique(C[m],return_counts=True))},flush=True);R['o%d'%i],R['C%d'%i],R['P%d'%i]=o,C,B
    q=np.load(W+'out/septal.npz');i=len(LOC);R['o%d'%i],R['C%d'%i],R['P%d'%i]=q['o'],q['C'],q['P'] # septal.py
    np.savez_compressed(W+'out/resturi.npz',**R)
