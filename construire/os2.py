# cate varfuri din nervi, ochi, vase stau in oasele craniului: os2.py A B (seturi de date)
import sys,os,re,json,gzip,numpy as np,importlib.util
from multiprocessing import Pool
sys.path.insert(0,'/home/user/w/scripts')
def citeste(D):
    os.environ['ATLAS']=D;sp=importlib.util.spec_from_file_location('c'+str(abs(hash(D))),'/home/user/w/scripts/citire.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
    if 'atlas5' in D and os.path.exists('/tmp/tr/nou5.pkl') and not os.environ.get('FARA'): # NOU5
        import pickle;N=pickle.load(open('/tmp/tr/nou5.pkl','rb'));f0=m.ia;m.ia=lambda s,extra=False:N[s['id']] if s['id'] in N else f0(s,extra)
    return m
def inside(p,V,f):
    p=p+np.array([1.3e-4,2.1e-4,1.7e-4]);r=np.zeros(len(p),bool);lo_=V.min(0);hi_=V.max(0);J=np.flatnonzero(((p>lo_)&(p<hi_)).all(1))
    if not len(J): return r
    q0=p[J];c0,c1=q0.min(0)-.1,q0.max(0)+.1;t=V[f];lo,hi=t.min(1),t.max(1);k=(lo[:,0]<c1[0])&(hi[:,0]>c0[0])&(lo[:,2]<c1[2])&(hi[:,2]>c0[2])&(hi[:,1]>c0[1]);t,lo,hi=t[k],lo[k],hi[k]
    n=np.zeros(len(q0),int);A=t[:,0];E1=t[:,1]-A;E2=t[:,2]-A;D=E1[:,0]*E2[:,2]-E1[:,2]*E2[:,0];D=np.where(np.abs(D)<1e-12,np.inf,D)
    for a in range(0,len(q0),300):
        q=q0[a:a+300];i,j=np.nonzero((lo[None,:,0]<=q[:,None,0])&(hi[None,:,0]>=q[:,None,0])&(lo[None,:,2]<=q[:,None,2])&(hi[None,:,2]>=q[:,None,2])&(hi[None,:,1]>q[:,None,1]))
        d=q[i]-A[j];u=(d[:,0]*E2[j,2]-d[:,2]*E2[j,0])/D[j];v=(E1[j,0]*d[:,2]-E1[j,2]*d[:,0])/D[j];g=(u>=0)&(v>=0)&(u+v<=1)&(A[j,1]+u*E1[j,1]+v*E2[j,1]>q[i,1]);n[a:a+300]+=np.bincount(i[g],minlength=len(q))
    r[J]=n%2==1;return r
def una(a):
    D,b=a;m=citeste(D);I={s['id']:s for s in m.S};V,f=m.ia(I[b])[:2];V=np.asarray(V,float);o={}
    for s in m.S:
        if s['g'] not in('nc','ey','ar','vn','er','sy','pc','me') or s.get('ln') or s['b'][1]+s['b'][4]<1535: continue
        P=np.asarray(m.ia(s)[0],float);P=P[P[:,1]>1535]
        if len(P): k=inside(P,V,f);o[s['id']]=(int(k.sum()),len(P),P[k].mean(0).round(0).tolist() if k.any() else None)
    return D,b,o
if __name__=='__main__':
    A,B=sys.argv[1:3];O=['os-sphenoidale','os-temporale-s','os-temporale-d','os-frontale','os-occipitale','os-ethmoidale','os-parietale-s','os-parietale-d','os-zygomaticum-s','os-zygomaticum-d','maxilla-s','maxilla-d','os-lacrimale-s','os-palatinum-s','os-palatinum-d']
    ids={s['id'] for s in citeste(B).S};O=[o for o in O if o in ids];R={}
    with Pool(4) as p:
        for D,b,o in p.imap_unordered(una,[(D,b) for b in O for D in(A,B)]): R[D,b]=o
    for b in O:
        for i,(n,t,c) in R[B,b].items():
            v=R[A,b].get(i,(0,0,0))[0]
            if n-v>4 and n>v*1.25: print(f'{i} in {b}: {v} -> {n} din {t}, centru {c}')
