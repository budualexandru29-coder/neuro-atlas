# Picteaza in sectiuni nucleii trunchiului adaugati de rep_y.py (formatia reticulara, nucleii pontini, parabrahiali, laterodorsal), numai peste tesutul fara alt nume al trunchiului.
# Se ruleaza dupa poz_tal.py; se poate relua, fiindca intai sterge ce a pictat data trecuta.
from poz_tal import *
Y=pickle.load(open(W+'out/rep_y.pkl','rb'))['noi'];TR=[NR[x,''] for x in('Mesencephalon','Pons','Medulla oblongata')]
ORD=['Formatio reticularis','Nuclei pontis','Nuclei parabr','Nucleus tegm'];C2=[]
for o in ORD:
    for r in Y:
        if r['la'].startswith(o): C2.append((NR[r['la'],SD[r['side']]],ap(Ti,np.asarray(r['v'],float)).astype(np.float32),np.asarray(r['f'],np.int32)))
NU=np.array([c[0] for c in C2]);PQ=np.concatenate([c[1] for c in C2]);LO,HI=PQ.min(0)-1,PQ.max(0)+1
def pune(l,ax,v,x0,y0,pas,tes):
    h,w=l.shape;i='xyz'.index(ax);a,b=AX[ax];c=0;s=np.isin(l,NU)
    if s.any(): ix=edt(~np.isin(l,TR),return_distances=False,return_indices=True);l[s]=l[tuple(ix)][s]
    for n,P,f in C2:
        if not P[:,i].min()<=v<=P[:,i].max(): continue
        m=taietura(P,f,i,a,b,v,w,h,x0,y0,pas)
        if m is None: continue
        m=m&np.isin(l,TR);l[m]=n;c+=int(m.sum())
    return c
if __name__=='__main__':
    import poz_tal,time;from multiprocessing import Process;poz_tal.pune=pune;t0=time.time()
    J=[(ax,v) for k,ax in enumerate('xyz') for v in range(int(np.floor(LO[k])),int(np.ceil(HI[k]))+1)];J=[j for j in J if os.path.exists(f'{D}sectiuni/{j[0]}{j[1]}.bin')]
    if 'proba' in sys.argv: J=[('z',-30),('z',-50),('x',5),('y',-28)]
    else: pr=Process(target=vol);pr.start()
    with Pool(4) as p: r=p.map(una,J,chunksize=3)
    print('sectiuni',len(r),'pixeli',sum(r),round(time.time()-t0));'proba' in sys.argv or pr.join()
