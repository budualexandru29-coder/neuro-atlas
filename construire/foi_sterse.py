# Foi de scoarta ramase din suprafata de sablon in interiorul altor structuri (sub spleniu, in cisterna, in amigdala, in accumbens si putamen), acolo unde nici scanarea, nici sectiunile nu au scoarta: trec la peretele
# median (nu mai sunt scoarta): taieturi2.py si taieturi3.py citesc ex/foi_{L,R}.npy la sfarsit, dupa umplerea golurilor. Ramane tot ce sta la mai putin de ~1 mm de scoarta din sectiuni. Se ruleaza dupa fata_mediala si dupa refacerea etichetelor, inainte de taieturi2.py.      python3 foi_sterse.py [volum.npy]
import sys,json,gzip;AR=sys.argv[1:];sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components as cc
from scipy.ndimage import distance_transform_edt as edt,map_coordinates as mc
X=W+'ex/';O=np.array([-72,-107.5,-69]);N=(305,369,289);ID=['']+[s['id'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']]
if AR: B=np.load(AR[0])
else: b=np.frombuffer(gzip.decompress(open(W+'site/data/etichete.bin','rb').read()),np.uint8);k=b.size//2;B=(b[:k].astype(np.uint16)|b[k:].astype(np.uint16)<<8).reshape(N)
CX=np.isin(B,[i for i,n in enumerate(ID) if re.match(r'^(gyr(?!us-dent)|sulc|isthmus|precun|cuneus|lobulus-par|polus|planum|area-subc|substantia-perf)',n)]);ds=edt(~CX,sampling=.5).astype(np.float32)
PN=edt(np.isin(B,[i for i,n in enumerate(ID) if re.match(r'^(nucleus-accumbens|putamen|nucleus-caudatus|globus-pall|thalamus|claustrum)',n)]),sampling=.5).astype(np.float32) # adancimea in nucleii bazali: acolo nu poate fi scoarta
for h in 'LR':
    P=np.load(X+f'pial_{h}.npz');v,f=P['v'].astype(float),P['f'].astype(np.int64);pe=np.load(X+f'perete_{h}.npy');z=np.load(X+f'lab_{h}.npz',allow_pickle=True);nm=[str(a) for a in z['names']];lab=z['lab'];MW=[nm.index(a) for a in('Medial_wall','Unknown') if a in nm]
    E=np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]];A=sp.csr_matrix((np.ones(len(E)),(E[:,0],E[:,1])),(len(v),)*2);A=((A+A.T)>0).astype(np.float32);A=sp.diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A
    ar=np.zeros(len(v));np.add.at(ar,f.ravel(),np.repeat(np.linalg.norm(np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]),axis=1)/6,3))
    d=mc(ds,((v-O)*2)[:,::-1].T,order=1,mode='nearest');per=pe|np.isin(lab,MW);s=d.copy()
    for _ in range(6): s=.4*s+.6*(A@s) # marginea taieturii: neteda
    m=(s>1.)&~per;q=np.flatnonzero(m);_,c=cc(A[q][:,q],directed=False);a=np.bincount(c,ar[q]);mx=np.zeros(len(a));np.maximum.at(mx,c,d[q]);ok=(a>4)&(mx>2);r=np.zeros(len(v),bool);r[q[ok[c]]]=True
    b_=(mc(PN,((v-O)*2)[:,::-1].T,order=1,mode='nearest')>.6)&~per;b_|=(np.asarray(A@b_.astype(np.float32))>0)&(d>.6)&~per;print(h,'in nucleii bazali',round(ar[b_&~r].sum(),1),'mm2',[(k_,round(ar[b_&~r&(lab==nm.index(k_))].sum(),1)) for k_ in {nm[j] for j in np.unique(lab[b_&~r])}]);r|=b_
    # petice mici de scoarta ramase singure intre foaie si perete
    q=np.flatnonzero(~per&~r);_,c=cc(A[q][:,q],directed=False);a=np.bincount(c,ar[q]);mic=np.zeros(len(v),bool);mic[q[(a<25)[c]]]=True;mic&=np.asarray(A@r.astype(np.float32)>0)|mic;w=np.zeros(len(v),bool)
    for k in np.flatnonzero(a<25):
        t=q[c==k]
        if (A[t]@r.astype(np.float32)).max()>0: w[t]=True
    r|=w
    for k in np.unique(lab[r]): t=r&(lab==k);p=v[t];print(h,f'{nm[k]:32s}',round(ar[t].sum()),'mm2',p.min(0).round().tolist(),p.max(0).round().tolist())
    np.save(X+f'foi_{h}.npy',r|(per&(s>1.)))
