# Tesut cenusiu ramas cu nume de substanta alba (si invers), gasit comparand luminozitatea scanarii cu numele (a cincisprezecea verificare). Fiecare loc din lista a fost vazut pe sectiuni.
#   python3 cenusiu.py VOLUM_ETICHETE.npy -> out/cenusiu.npz (o_i, C_i pentru fiecare loc, la 0,2 mm: eticheta noua sau 0; se aplica numai peste substanta alba, respectiv numai peste scoarta pentru A_i)
import sys,json;import numpy as np;from scipy.ndimage import gaussian_filter as gf,label,zoom,distance_transform_edt as edt
W='/home/user/w/';S=json.load(open(W+'site/data/atlas.json'))['structuri'];ID=['']+[s['id'] for s in S];G=['']+[s['g'] for s in S];OA=np.array([-72,-107.5,-69.]);OU=np.array([-98.05,-134.05,-72.05]);V=np.load(sys.argv[1],mmap_mode='r');U=np.load(W+'ex/u200.npy',mmap_mode='r')
ALB=np.array(['massa-alba' in i for i in ID]);import re;este=lambda r:np.array([bool(i) and bool(re.match(r,i)) for i in ID])
# loc: cutia (MNI mm), numele care se intinde (vecinul cel mai apropiat dintre ele), pragul dintre alb (0) si cenusiu (1), volumul minim al unei bucati, felul: 1 = cenusiu peste alb, -1 = alb peste scoarta; optional, singurul nume de la care se ia
LOC=[((-40,-18,-10),(-32,0,13),r'gyrus-longus.*-s|gyri-breves.*-s',.62,3,1),((34,-14,-7),(40,-5,1),r'gyrus-longus.*-d|gyri-breves.*-d',.62,3,1), # fundul santului central al insulei, trecut la capsula extrema; ultimele trei locuri sunt pliuri de scoarta
((27,-18,-16),(36,-6,-5),r'putamen-d|nucleus-caudatus-d|nucleus-amygdalae-(basalis-medialis|centralis)-d',.6,1.5,1),((-36,-18,-16),(-27,-6,-5),r'putamen-s|nucleus-caudatus-s|nucleus-amygdalae-(basalis-medialis|centralis)-s',.6,1.5,1), # insulele de jos ale putamenului, spre coada nucleului caudat
((20,-15,-13),(27.5,-7,-6.5),r'nucleus-amygdalae-(basalis-medialis|centralis)-d',.6,4,1),((-27.5,-16,-13),(-20,-7,-6.5),r'nucleus-amygdalae-(basalis-medialis|centralis)-s',.6,4,1), # polul din spate al amigdalei
((4,3,-10),(12,13,-1),r'(nucleus-(accumbens|caudatus)|area-subcallosa)-d',.6,2,1),((-12,3,-10),(-4,13,-1),r'(nucleus-(accumbens|caudatus)|area-subcallosa)-s',.6,2,1), # puntea dintre nucleul caudat si accumbens; marginea ariei subcalosale
((-37,-18,-9),(-31.5,-7,4),r'claustrum-s',.52,2,1,r'capsula-externa-massa-alba-s'),
((-22,-70,-14.5),(-14.5,-60,-7.5),r'(gyrus|sulcus)-.*-s',.62,3,1),((-34,-55,-5),(-28,-46,1),r'(gyrus|sulcus)-.*-s',.62,3,1),((-51.5,4.5,24),(-42.5,10.5,31.5),r'(gyrus|sulcus)-.*-s',.62,3,1)]
def fund(): # mediile locale ale substantei albe si cenusii, pe grila de 0,5 mm
    lo,hi=np.array([-60.,-76.,-30.]),np.array([46.,32.,40.]);a=np.round((lo-OA)*2).astype(int);b=np.round((hi-OA)*2).astype(int);L=np.asarray(V[a[2]:b[2],a[1]:b[1],a[0]:b[0]]);ix=[np.round((lo[e]+.5*np.arange(b[e]-a[e])-OU[e])/.2).astype(int) for e in range(3)]
    I=sum(np.asarray(U[np.ix_(ix[2]+d,ix[1]+f,ix[0]+g)]).astype(np.float32) for d in(-1,1) for f in(-1,1) for g in(-1,1))/8;gr=np.array([g in('bg','th','am','hp') or g.startswith('cx') for g in G])&~este('globus|pontes|lamina|nuclei-chol')
    w,n=ALB[L],gr[L];e=lambda m:edt(m)*.5;mi=lambda m,s:gf(np.where(m,I,0),s*2)/np.maximum(gf(m.astype(np.float32),s*2),1e-3);return lo,mi(w&(e(w)>1.2),3.),mi(n&(e(n)>1.2),3.)
if __name__=='__main__':
    lo0,mw,mn=fund();R={}
    for i,(lo,hi,ce,p,vm,fel,*din) in enumerate(LOC):
        a=np.round((np.array(lo)-OU)/.2).astype(int)-10;b=np.round((np.array(hi)-OU)/.2).astype(int)+10;o=OU+a*.2;ax=[o[e]+.2*np.arange(b[e]-a[e]) for e in range(3)];I=gf(np.asarray(U[a[2]:b[2],a[1]:b[1],a[0]:b[0]]).astype(np.float32),1.2);k=[np.clip(np.round((ax[e]-OA[e])*2).astype(int),0,V.shape[2-e]-1) for e in range(3)];L=np.asarray(V[np.ix_(k[2],k[1],k[0])])
        k=[np.clip(np.round((ax[e]-lo0[e])*2).astype(int),0,mw.shape[2-e]-1) for e in range(3)];w,n=mw[np.ix_(k[2],k[1],k[0])],mn[np.ix_(k[2],k[1],k[0])];f=(I-w)/np.maximum(n-w,12);c=este(ce);baza=ALB[L] if fel==1 else np.array([g.startswith('cx') for g in G])[L];baza=baza&este(din[0])[L] if din else baza;m=baza&((f>p) if fel==1 else (f<p))
        in_=np.ones(L.shape,bool)
        for e in range(3): q=(ax[e]>=lo[e])&(ax[e]<=hi[e]);in_&=q.reshape([-1 if 2-e==t else 1 for t in range(3)])
        m&=in_;m=edt(~(edt(m)>1.6))<=1.8;m&=baza&in_;j,t=label(m);s=np.bincount(j.ravel())*.008;s[0]=0;m=(s>=vm)[j];v=c[L];d,ix=edt(~v,return_indices=True);vec=L[tuple(ix)];dm=np.full(t+1,99.);np.minimum.at(dm,j.ravel(),d.ravel());bun=(s>=vm)&(dm<=2.5);m=bun[j];s=s[bun] # bucata trebuie sa atinga structura al carei nume il ia
        # marginea trece cu 0,4 mm peste resturile subtiri dintre bucata si vecinul ei
        r=baza&~m&(edt(~m)<=4)&(d<=4);m|=r&((f>p-.15) if fel==1 else (f<p+.1));C=np.where(m,vec,0).astype(np.uint16);print(lo,ce[:40],'bucati',np.round(sorted(s)[::-1][:6],1),'mm3',round(m.sum()*.008,1),{ID[a_]:round(c_*.008,1) for a_,c_ in zip(*np.unique(C[m],return_counts=True))},'din',{ID[a_][:40]:round(c_*.008,1) for a_,c_ in zip(*np.unique(L[m],return_counts=True)) if c_>200},flush=True)
        R['o%d'%i]=o;R['C%d'%i]=C;R['f%d'%i]=np.array(fel)
    np.savez_compressed(W+'out/cenusiu.npz',**R)
