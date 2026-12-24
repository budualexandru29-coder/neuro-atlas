# Etichete de baza la 0,5 mm (scoarta, SA, cerebel, trunchi) fara nuclei + suprafetele inchise ale nucleilor in MNI, pentru hd_scrie.py. Dupa pack.py
src=open('/home/user/w/scripts/vols2.py').read();a,b=src.split("for r in R:\n    s=solid(r)");exec(a)
exec("from scipy.ndimage import binary_closing\n"+src[src.index("def vot(L"):src.index("yield_=[]")]);yield_=[]
vot(L,1);np.save(W+'hd/Lb.npy',L);pickle.dump([(lab(r),r['g'],r['la'],ap(Ti,r['v']).astype(np.float32),np.asarray(r['f'],np.int32)) for r in R],open(W+'hd/nuc.pkl','wb'))
cat={}
for i,e in enumerate(D): cat[i+1]=e['g']
pickle.dump(dict(g=cat,wm=[lab(r) for r in bs if r['key']=='wm'],wside=[r['side'] for r in bs if r['key']=='wm'],wid=wid),open(W+'hd/cat.pkl','wb'));say('baza',len(R))
