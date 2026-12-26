# Etichete ratacite: bucati desprinse ale unei structuri, aflate departe de forma ei 3D, trec la structura vecina a carei forma este cea mai apropiata (sau la „fara eticheta”, daca sunt lichid ori tesut strain).
# Se citeste volumul de 0,5 mm facut de ultim_tal.py -> out/corectii.npz (folosit apoi de ultim_tal.py pe toate sectiunile)
import sys;sys.path.insert(0,'/home/user/w/scripts')
import os;os.environ['ATLAS']='/home/user/w/site/data/'
from common import *
import json,gzip
from citire import S,ia
from scipy.ndimage import label,find_objects,distance_transform_edt as edt,binary_dilation as dil
from scipy.spatial import cKDTree as KD
D=W+'site/data/';q=json.load(open(D+'irm.json'));X,Y,Z=q['dim'];O=np.array(q['org'],float);N=X*Y*Z;b=np.frombuffer(gzip.decompress(open(D+'etichete.bin','rb').read()),np.uint8);L=(b[:N].astype(np.uint16)|b[N:].astype(np.uint16)<<8).reshape(Z,Y,X)
if os.environ.get('VOLUM'): L=np.load(os.environ['VOLUM']) # a doua trecere, peste volumul corectat de etichete_fin.py
g5=np.load(W+'ex/g5.npy',mmap_mode='r');ob=find_objects(L.astype(np.int32));ARB={};GR=np.array(['']+[s['g'] for s in S]);ID=['']+[s['id'] for s in S]
def arb(n):
    if n not in ARB: P=ia(S[n-1])[0];ARB[n]=KD(ap(Ti,np.asarray(P,float))) if P is not None and len(P) else None
    return ARB[n]
VENT={i for i,k in enumerate(ID) if k.startswith(('ventriculus','aqueductus'))};PLX={i for i,k in enumerate(ID) if k.startswith('plexus')};CX=lambda n:GR[n].startswith('cx');ALB=lambda n:'massa-alba' in ID[n] or ID[n].startswith('substantia-alba')
CBL={i for i,k in enumerate(ID) if k.startswith(('lobulus-','lobuli-i-iv')) and 'cerebelli' in k}
nou=np.zeros(L.shape,np.uint16);vechi=np.zeros(L.shape,np.uint16);R=[];x26=np.ones((3,3,3))
for n in np.unique(L[L>0]):
    n=int(n);sl=tuple(slice(max(a.start-2,0),a.stop+2) for a in ob[n-1]);m=L[sl]==n;l,k=label(m,x26)
    if k<2 or arb(n) is None: continue
    c=np.bincount(l.ravel());c[0]=0;o=np.array([a.start for a in sl]);vx=np.argwhere(m);lv=l[tuple(vx.T)];xyz=(vx+o)[:,::-1]*.5+O;d=arb(n).query(xyz)[0];oz=find_objects(l)
    lob=ID[n].startswith('substantia-alba-lobi')
    for j in range(1,k+1):
        t=lv==j;dm=float(np.median(d[t]))
        if c[j]>.25*c.max() or dm<1.5 or n in PLX or ID[n].startswith(('thalamus','hippocampus','corpus-amygd')): continue
        s2=tuple(slice(max(a.start-1,0),a.stop+1) for a in oz[j-1]);q=l[s2]==j;Q=L[sl][s2];im=np.asarray(g5[sl])[s2];h=Q[dil(q,x26)&~q];h=h[h!=n];nc=max(len(h),1);u,z=np.unique(h,return_counts=True);gri=float(np.median(im[q]));z0=float((h==0).mean()) if len(h) else 1
        p=xyz[t];p=p[::max(1,len(p)//200)];C={}
        areAlb=any(ALB(int(a)) and b_>.15*nc for a,b_ in zip(u,z) if a)
        for a,b_ in zip(u,z):
            a=int(a)
            if a==0 or b_<max(3,.04*nc) or arb(a) is None or a in PLX: continue
            if a in VENT and gri>62: continue
            if n in CBL and a not in CBL or lob and not ALB(a) or CX(n) and not(CX(a) or ALB(a) and gri<146) or CX(n) and CX(a) and gri<146 and areAlb: continue
            if ALB(n) and CX(a): continue # miezul alb al unei circumvolutiuni ramane alb
            C[a]=float(np.median(arb(a).query(p)[0]))-1.5*b_/nc
        r=0 if (gri<60 and not any(a in VENT for a in C)) or not C or (z0>.6 and min(C.values())>2) else min(C,key=C.get)
        if r==0 and gri>62 and ALB(n) and z0<.6: continue
        if r==0 and gri>75 and z0<.6: # tesut, dar niciun vecin din aceeasi clasa: vecinul cu forma cea mai apropiata
            C={int(a):float(np.median(arb(int(a)).query(p)[0]))-1.5*b_/nc for a,b_ in zip(u,z) if a and int(a) not in PLX|VENT and b_>=.04*nc and arb(int(a)) is not None}
            if C and min(C.values())<2.5: r=min(C,key=C.get)
        if dm>20 and GR[n]=='bs': r=0
        if r and C[r]>dm-.7: continue # forma proprie este la fel de aproape
        if r==0 and dm<2.5: continue
        if lob and (r==0 and gri>62 or r and dm-C[r]<1.6): continue
        a=np.zeros(L.shape,bool) if False else None;w=tuple(slice(x_.start+y_.start,x_.start+y_.stop) for x_,y_ in zip(sl,s2));z_=dil(q,x26);nw=nou[w];vw=vechi[w];f=z_&(vw==0)|q;nw[f]=r or 65535;vw[f]=n;R.append((c[j]/8,ID[n],p.mean(0).round(0),round(dm,1),ID[r] if r else '0',round(C[r],1) if r else 0,gri))
R.sort(key=lambda r:-r[0]);print(len(R),'bucati',sum(r[0] for r in R),'mm3');[print(f'{r[0]:.1f}',r[1],r[2].astype(int),r[3],'->',r[4],r[5],r[6]) for r in R[:int(sys.argv[1]) if len(sys.argv)>1 else 40]]
np.savez_compressed(os.environ.get('IESIRE',W+'out/corectii.npz'),nou=nou,vechi=vechi)
