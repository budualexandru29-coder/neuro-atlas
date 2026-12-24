# Insule false de "scoarta" in centrul oval si coroana radiata: corectia ex_norm2 a ridicat acolo semnalul substantei albe.
# Unde normalizarea veche (ex_norm, rezultatul ei in ex/v2) spune SA, la peste 4,2 mm de orice spatiu cu lichid si pe o grosime de peste 2,4 mm, revine SA.
import numpy as np,edt as E
from scipy.ndimage import label
X='/home/user/w/ex/';V=.4;ed=lambda b:E.edt(np.ascontiguousarray(b),parallel=4)*V
wm=np.load(X+'v3/wm.npy');v2=np.load(X+'v2/wm.npy')>0;T=np.load(X+'v2/T.npy',mmap_mode='r');d=ed(~np.load(X+'gol.npy'))
f=v2&~wm&(d>4.2)&(T!=3)&(T!=4);del v2
m=ed(f)>1.2;m=(ed(~m)<=1.9)&f;l,_=label(m);z=np.bincount(l.ravel());z[0]=0;m=(z>250)[l];del l,f
print('SA recuperata cm3',m.sum()*V**3/1000);np.save('/home/user/w/hd/fals.npy',m);wm|=m
# coaja ramasa intre insula si SA din jur
g=(ed(~wm)<=.9);g=ed(g)>.9;wm|=g&(ed(~m)<2.5)&(d>4.2);l,_=label(~wm);z=np.bincount(l.ravel());wm|=(z<400)[l];del l
D,ix=E.edt(~wm,parallel=4)*V,None
from scipy.ndimage import distance_transform_edt as edt
ix=edt(~wm,return_distances=False,return_indices=True);np.save(X+'ix.npy',ix.astype(np.int16));np.save(X+'wm.npy',wm);np.save(X+'D3.npy',D.astype(np.float32));print('SA cm3',wm.sum()*V**3/1000)
