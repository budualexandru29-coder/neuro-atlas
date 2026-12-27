# Membrane si gel care purtau numele scoartei de langa ele (a paisprezecea verificare): sub polul temporal drept si in fata lobulului VIIIB drept. Pe scanarea bruta scoarta are aici peste 165, membrana 60-140.
# python3 membrane.py volum.npy -> out/membrane.npz (m la 0,2 mm in fereastra fiecarui loc, o = originea MNI)
import json,sys;import numpy as np;from scipy.ndimage import gaussian_filter as gf,label,distance_transform_edt as edt,binary_opening as bo
W='/home/user/w/';ID=['']+[s['id'] for s in json.load(open(W+'site/data/atlas.json'))['structuri']];OU=np.array([-98.05,-134.05,-72.05]);OA=np.array([-72,-107.5,-69.]);V=np.load(sys.argv[1],mmap_mode='r');U=np.load(W+'ex/u200.npy',mmap_mode='r');R={}
for i,(nume,lo,hi,prag,jos) in enumerate((('polus-temporalis-d',(22.,-18.,-56.),(38.,6.,-44.),140,True),('lobulus-viiib-cerebelli-d',(9.,-45.,-62.),(23.,-37.,-50.),145,False))):
    a=np.round((np.array(lo)-OU)/.2).astype(int);b=np.round((np.array(hi)-OU)/.2).astype(int);o=OU+a*.2;r=np.asarray(U[a[2]:b[2],a[1]:b[1],a[0]:b[0]]).astype(np.float32);ix=[np.clip(np.round((o[e]+.2*np.arange(b[e]-a[e])-OA[e])/.5).astype(int),0,V.shape[2-e]-1) for e in range(3)];l=np.asarray(V[np.ix_(ix[2],ix[1],ix[0])]);n=ID.index(nume);t=l==n;s=gf(r,.8)
    g=t&(s<prag);q,j=label(g|(l==0));k=np.bincount(q.ravel(),(l==0).ravel(),j+1)>200;k[0]=False;g&=k[q];m=bo(g,np.ones((3,3,3)))|(g&(edt(~bo(g,np.ones((3,3,3))))<=2))
    if jos: c=np.maximum.accumulate(m[::-1]&(np.cumsum(m[::-1],0)>=3),0)[::-1];m|=c&t # sub membrana nu mai este scoarta
    q,j=label(t&~m);k=np.bincount(q.ravel());k[0]=0;m|=t&(q!=k.argmax());m=(gf(m.astype(np.float32),.8)>.5)&t;print(nume,'mm3',round(m.sum()*.008,1));R['m%d'%i]=m;R['o%d'%i]=o;R['n%d'%i]=n
np.savez_compressed(W+'out/membrane.npz',**R)
