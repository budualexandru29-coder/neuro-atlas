# Structuri din Allen Human Reference Atlas 3D (Ding 2016 / 2020), 0,5 mm MNI -> out/b_allen.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');sys.argv=['x','nimic']
exec(open('/home/user/w/scripts/b_brain.py').read().split("part=sys.argv[1]")[0])
i=nib.load('/home/user/data-others/atlas/human/Allen_Human.nii.gz');V=np.asarray(i.dataobj);A=i.affine
print({k:int((V==k).sum()/8) for k in(46,47,48,49,50,55,15,26,44,37,36,43,111,126,14,131,13,41,31,42,45,104)})
X_=A[0,0]*np.arange(V.shape[0])+A[0,3]
for k in(47,49,37,126,13): print(k,'stanga',int(((V==k)&(X_<0)[:,None,None]).sum()/8),'dreapta',int(((V==k)&(X_>0)[:,None,None]).sum()/8),np.round(ap(A,np.argwhere(V==k)).min(0)),np.round(ap(A,np.argwhere(V==k)).max(0)))
def put(ks,ro,la,g,sig=1.2,**kw):
    for s,sg in(('l',-1),('r',1)):
        m=np.isin(V,ks)&((X_*sg>0)[:,None,None]);n=int(m.sum())
        if n<12: print('gol',ro,s,n);continue
        v,f,vl=mesh(m,A,mni,.25,up=2,sig=sig,it=8);out.append(dict(src='L',key='L'+'_'.join(map(str,ks)),side=s,ro=ro,la=la,g=g,v=v,f=orient(v,f),n=None,fid='A' if vl<20 else 'S',vol=vl,**kw))
put([47],'Hipotalamus: regiunea preoptică','Hypothalamus, regio preoptica','hy')
put([48],'Hipotalamus: regiunea supraoptică (anterioară)','Hypothalamus, regio supraoptica','hy')
put([49],'Hipotalamus: regiunea tuberală (mijlocie)','Hypothalamus, regio tuberalis','hy')
put([50],'Hipotalamus: regiunea mamilară (posterioară)','Hypothalamus, regio mammillaris','hy')
put([55],'Tract mamilotalamic (Vicq d’Azyr)','Tractus mammillothalamicus','wa',sig=1.)
put([26],'Nucleul patului striei terminale','Nucleus interstitialis striae terminalis','bg')
put([44],'Zona incerta','Zona incerta','di',sig=1.)
put([37],'Nucleu ventral posteromedial (VPM)','Nucleus ventralis posteromedialis thalami','th')
put([111],'Regiunea pretectală','Area pretectalis','bn')
put([126],'Nucleu olivar inferior','Nucleus olivaris inferior','bn',sig=.8)
pickle.dump(out,open(W+'out/b_allen.pkl','wb'));print(len(out),sum(len(r['f']) for r in out),[(r['la'],r['side'],round(r['vol'])) for r in out])
