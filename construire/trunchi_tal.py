# Aduce hartile de etichete ale sectiunilor la formele netede ale nucleilor trunchiului si ai cerebelului (trunchi.py). Ruleaza dupa ad_tal.py; locul parasit trece la trunchi sau la substanta alba a cerebelului
from poz_tal import *
import poz_tal,re
R=pickle.load(open(W+'out/rep_zt_nuclei.pkl','rb'));R.update(pickle.load(open(W+'out/rep_zu_acc.pkl','rb')));Q=[]
for (la,sd),r in R.items():
    n=NR.get((la,SD[sd]))
    if n and S[n-1]['g'] in('bn','cbn','cn'): Q.append((n,ap(Ti,np.asarray(r['v'],float)).astype(np.float32),np.asarray(r['f'],np.int32)))
Q.sort(key=lambda q:(not re.match('nuclei-pontis|formatio-ret|substantia-grisea',ID[q[0]]),-np.prod(np.ptp(q[1],0))));AF=np.array([q[0] for q in Q]);GAZDA=np.r_[BS,vez('corpus-medullare')];OK=np.r_[GAZDA,AF];FIER=np.flatnonzero([bool(re.match('substantia-nigra|nucleus-ruber|area-tegmentalis',i)) for i in ID]);PQ=np.concatenate([q[1] for q in Q]);LO,HI=PQ.min(0)-4,PQ.max(0)+4
def pune(l,ax,v,x0,y0,pas,tes):
    h,w=l.shape;i='xyz'.index(ax);a,b=AX[ax];c=0;s=np.isin(l,AF)
    if s.any() and (u:=np.isin(l,GAZDA)).any(): ix=edt(~u,return_distances=False,return_indices=True);l[s]=l[tuple(ix)][s]
    for n,P,f in Q:
        if not P[:,i].min()<=v<=P[:,i].max(): continue
        m=taietura(P,f,i,a,b,v,w,h,x0,y0,pas)
        if m is None: continue
        m&=np.isin(l,OK)|((l==0)&(n in FIER));l[m]=n;c+=int(m.sum())
    return c
if __name__=='__main__':
    import time;from multiprocessing import Process;poz_tal.pune=pune;t0=time.time()
    J=[(ax,v) for k,ax in enumerate('xyz') for v in range(int(np.floor(LO[k])),int(np.ceil(HI[k]))+1)];J=[j for j in J if os.path.exists(f'{D}sectiuni/{j[0]}{j[1]}.bin')]
    pr=Process(target=vol);pr.start()
    with Pool(3) as p: r=p.map(una,J,chunksize=3)
    print('sectiuni',len(r),'pixeli',sum(r),round(time.time()-t0));pr.join();print(round(time.time()-t0))
