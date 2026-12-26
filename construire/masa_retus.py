# Retusuri ale hartii substantei albe (out/masa.npz) dupa a patra verificare; harta dinainte ramane in out/masa_v3.npz.
#  - segmentul retrolentiform stang incepe in spatele nucleului lentiform (y -16,5), ca in dreapta; ce este sub putamen tine de lobul temporal
#  - substanta alba din operculul orbital stang tine de lobul frontal, nu de insula
#  - substanta innominata (perforata.py) intra in substanta alba bazala, iar substanta perforata anterioara iese din harta
import sys,os,json,shutil;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','proba']
from common import *
if not os.path.exists(W+'out/masa_v3.npz'): shutil.copy(W+'out/masa.npz',W+'out/masa_v3.npz')
z=dict(np.load(W+'out/masa_v3.npz'));L=z['L'];q=json.load(open(W+'site/data/irm.json'));O=np.array(q['org'],float);Z_,Y_,X_=L.shape;NR={s['id']:i+1 for i,s in enumerate(json.load(open(W+'site/data/atlas.json'))['structuri'])};A=lambda n:NR[n+'-massa-alba-s']
xx=(O[0]+.5*np.arange(X_))[None,None];yy=(O[1]+.5*np.arange(Y_))[None,:,None];zz=(O[2]+.5*np.arange(Z_))[:,None,None]
def pune(m,n,nume): L[m]=n;print(nume,m.sum()/8,'mm3')
pune((L==A('capsula-interna-pars-retrolentiformis'))&(yy>-16.5)&(zz<-4),A('substantia-alba-lobi-temporalis'),'retrolentiform -> temporal')
pune((L==A('substantia-alba-insulae'))&(yy>14)&(zz<-16)&(xx<-27)&(xx>-39),A('substantia-alba-lobi-frontalis'),'operculul orbital -> frontal')
p=np.load(W+'out/perforata.npz');k=[int(round((p['o'][a]-O[a])*2)) for a in(2,1,0)];sl=tuple(slice(a,a+n) for a,n in zip(k,p['aps'].shape));M=np.zeros(L.shape,np.uint8);M[sl]=p['rest'];pune((M==1)&(xx<0),NR['substantia-alba-basalis-massa-alba-s'],'innominata s');pune((M==1)&(xx>0),NR['substantia-alba-basalis-massa-alba-d'],'innominata d');M[:]=0;M[sl]=p['aps'];pune((M>0)&(L>0),0,'substanta perforata')
from scipy.ndimage import label
l,n=label(L==NR['tapetum-massa-alba-d'],np.ones((3,3,3)));c=np.bincount(l.ravel());c[0]=0;pune((l>0)&(l!=c.argmax()),NR['substantia-alba-lobi-temporalis-massa-alba-d'],'firul desprins al tapetumului drept, inaintea cornului temporal -> temporal')
np.savez_compressed(W+'out/masa.npz',**z)
