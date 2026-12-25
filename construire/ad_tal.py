# Aduce hartile de etichete ale sectiunilor (planurile fine si volumul de 0,5 mm) la noile contururi ale nucleilor profunzi (ad3.py). Ruleaza dupa pack.py; locul parasit trece la vecinul potrivit, apoi se picteaza intregurile si partile lor
from poz_tal import *
import poz_tal
Q=[]
for sd in 'sd':
    A=pickle.load(open(W+f'out/ad_{sd}.pkl','rb'));A.update(pickle.load(open(W+f'out/hip_{sd}.pkl','rb')))
    for i,r in pickle.load(open(W+f'out/net_{sd}.pkl','rb')).items(): A[i]=dict(v=r['inch'][0],f=r['inch'][1]) if 'inch' in r else r # neted.py; partile au si o forma inchisa
    for i,r in A.items(): Q.append((i,np.asarray(r['v'],np.float32),np.asarray(r['f'],np.int32)))
for i,r in pickle.load(open(W+'out/hip_hipofiza.pkl','rb')).items():
    i=i if isinstance(i,str) else '-'.join(x for x in i if x!='m');Q.append((i,np.asarray(r['v'],np.float32),np.asarray(r['f'],np.int32)))
NI={s['id']:k+1 for k,s in enumerate(S)};G_={s['id']:s['g'] for s in S};INT=re.compile(r'^(thalamus|hippocampus|corpus-amygdaloideum|hypothalamus)-[sd]$');FARA=re.compile(r'^(area-pretectalis|hypothalamus-regio)')
rang=lambda i:4 if re.match('columna-fornicis|tractus-mamm|lamina-med',i) else -1 if i.startswith('pontes') else 0 if INT.match(i) else 1 if G_[i] in('hy',) and re.match('area-hypothalamica-lateralis',i) else 2 if G_[i] in('th','hp','am','hy','di') else 3
Q=[q for q in Q if not FARA.match(q[0])];Q.sort(key=lambda q:(rang(q[0]),-len(q[1])));LST=[(NI[i],P,f,i) for i,P,f in Q];AF=np.array([n for n,_,_,_ in LST]);VEN=g('ve');SC_=g('cxf','cxp','cxt','cxo','cxi','cxl');HPAM=np.array([n for n,_,_,i in LST if G_[i] in('hp','am')]);PQ=np.concatenate([p for _,p,_,_ in LST]);LO,HI=PQ.min(0)-6,PQ.max(0)+6;UM2=np.r_[alb,BS,vez('corpus-callosum'),vez('fornix')]
FIER=np.array([n for n,_,_,i in LST if re.match('globus-pallidus|putamen|nucleus-subthalamicus|zona-incerta|substantia-nigra|nucleus-ruber|area-tegmentalis|habenula',i)]) # tesutul bogat in fier e inchis in T2*: aici luminozitatea nu desparte tesutul de lichid
def pune(l,ax,v,x0,y0,pas,tes):
    h,w=l.shape;i='xyz'.index(ax);a,b=AX[ax];c=0;s=np.isin(l,AF)
    if s.any():
        tes0=tes;tes=tes|np.isin(l,FIER);hp=np.isin(l,HPAM);o=l.copy();nr=lambda C:edt(~np.isin(o,C),return_distances=False,return_indices=True)
        for m,C in((s&~tes,np.r_[GOL,VEN]),(s&tes&~hp,UM2),(s&tes&hp,np.r_[UM2,SC_])):
            if m.any() and np.isin(o,C).any(): ix=nr(C);l[m]=o[tuple(ix)][m]
        tes=tes0
    for n,P,f,_ in LST:
        if not P[:,i].min()<=v<=P[:,i].max(): continue
        m=taietura(P,f,i,a,b,v,w,h,x0,y0,pas)
        if m is None: continue
        m&=tes|(n in FIER);l[m]=n;c+=int(m.sum())
    return c
if __name__=='__main__':
    import time;from multiprocessing import Process;poz_tal.pune=pune;t0=time.time();AR=[a for a in sys.argv[1:]]
    J=[(ax,v) for k,ax in enumerate('xyz') for v in range(int(np.floor(LO[k])),int(np.ceil(HI[k]))+1)];J=[j for j in J if os.path.exists(f'{D}sectiuni/{j[0]}{j[1]}.bin')]
    pr=Process(target=vol);pr.start()
    with Pool(3) as p: r=p.map(una,J,chunksize=3)
    print('sectiuni',len(r),'pixeli',sum(r),round(time.time()-t0));pr.join();print(round(time.time()-t0))
