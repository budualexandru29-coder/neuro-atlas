# Insule de substanta alba purtand numele altei regiuni (alba insulei langa uncus, alba unui lob in celalalt): trec la regiunea din jur. Dupa masa.py, inainte de masa_forme.py -> out/masa.npz
import sys;sys.path.insert(0,'/home/user/w/scripts')
import numpy as np,json
from scipy.ndimage import label,distance_transform_edt as DT
W='/home/user/w/';S=json.load(open(W+'site/data/atlas.json'))['structuri'];ID=['']+[s['id'] for s in S];L=np.load(W+'out/masa.npz')['L'].copy();O=np.array(json.load(open(W+'site/data/irm.json'))['org'],float);X=np.ones((3,3,3));at=set()
for it in range(2):
    mic=np.zeros(L.shape,bool)
    for k in np.unique(L[L>0]):
        i=ID[k];m=L==k;l,c=label(m,X);s=np.bincount(l.ravel());s[0]=0
        lim=.3*s.max() if 'insulae' in i else 60*8 if 'lobi' in i else .12*s.max() if 'basalis' in i else 0
        for j in np.flatnonzero((s>0)&(s<lim)&(s<s.max())):
            q=l==j;mic|=q
            if s[j]>80: print(i,round(s[j]/8),'mm3',(np.argwhere(q).mean(0)[::-1]*.5+O).round(0));at.add(i)
    if not mic.any(): break
    # vecinul prin suprafata cea mai mare de contact; unde nu este contact, cel mai apropiat
    ii=DT((L==0)|mic,return_distances=False,return_indices=True);N=L[tuple(ii)];l,c=label(mic,X)
    for j in range(1,c+1):
        q=l==j;v=np.bincount(N[q]);v[0]=0;N[q]=v.argmax()
    L[mic]=N[mic]
print(sorted(at));np.savez_compressed(W+'out/masa.npz',L=L)
