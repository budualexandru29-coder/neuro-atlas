# Tapetumul si stratul sagital: tapetumul captuseste ventriculul lateral (peretele lateral si tavanul cornului temporal, trigonul, cornul occipital), stratul sagital este in afara lui, pana la foaia intunecata citita pe scanare (strat.py).
import numpy as np
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter as gf,label
from strat import foaie
def nou_v(sd,sh,O): # ventriculul refacut in rep_zzzz_forme.py
    import pickle,sys;a=sys.argv;sys.argv=['x']
    from common import ap,Ti
    from rep_n import umple
    sys.argv=a;q=pickle.load(open('/home/user/w/out/rep_zzzz_forme.pkl','rb')).get(('Ventriculus lateralis',{'s':'l','d':'r'}[sd]));return umple(ap(Ti,q['v'].astype(float)),q['f'],O.astype(float),np.array(sh[::-1]),.5) if q else np.zeros(sh,bool)
def aseaza(L,T,sd,NR,ID,G,E,catre,O,gri):
    KA='-massa-alba-';k=lambda a:NR[a+KA+sd];tap,st=k('tapetum'),k('stratum-sagittale');lob=[i for i in range(1,len(ID)) if ID[i].startswith('substantia-alba-lobi') and ID[i].endswith(KA+sd)]+[k('fasciculus-longitudinalis-superior-et-arcuatus')]
    V=np.isin(T,[NR['ventriculus-lateralis-'+sd],*[i for i in range(1,len(ID)) if ID[i].startswith('plexus-choroideus') and ID[i].endswith(sd)]]);V|=nou_v(sd,V.shape,O);dV=E(~V);P,N,mg,_,_=foaie(sd);tr=cKDTree(P)
    sus=[k(a) for a in('corona-radiata-posterior','capsula-interna-pars-retrolentiformis')];ok=np.isin(L,lob+[tap,st]+sus)&~gri&~V;w=np.argwhere(ok);q=w[:,::-1]*.5+O;m=(q>P.min(0)-14).all(1)&(q<P.max(0)+14).all(1);w=w[m];q=q[m];d,j=tr.query(q,workers=4);s=((q-P[j])*N[j]).sum(1);lat=np.sqrt(np.maximum(d*d-s*s,0));bun=(lat<np.maximum(1.2,.5*d))&~(mg[j]&(lat>.8))
    dq=dV[tuple(w.T)];iP=np.clip(np.round((P-O)*2).astype(int),0,np.array(L.shape)[::-1]-1);W0=dV[iP[:,2],iP[:,1],iP[:,0]][j]
    el=np.where(W0<11,dq+np.abs(np.minimum(s,0))<=W0*1.3+1.3,s>-4.2);inn=bun&(s<1.2)&el;gros=np.clip(.45*W0,1.5,3.4);tp=(s<-1)&el&(lat<np.maximum(4.5,.5*d))&(W0<11)&(dq<=gros)&((q[:,2]>-3)|(lat<np.where(q[:,2]>-6.5,4,2.5)))&((q[:,2]>0)|(abs(q[:,0])>np.where(q[:,1]>-24,35.5,32)))&((q[:,2]>-7)|(q[:,1]<-12));l0=L[tuple(w.T)]
    # tapetumul ramane numai langa ventricul; ce statea in afara foii trece la lobul vecin; in fata foii (radacina lobului temporal) stratul ramane cum era
    n=np.zeros(len(w),np.uint8);n[inn]=2;n[tp]=1;n[~inn&(l0==tap)&(dq<=2.6)&(q[:,2]>-6)]=1;af=~inn&~tp&(n==0)&((l0==tap)|(l0==st)&(bun|(d>2.5)&(q[:,1]>-70)));n[af]=3
    cor=np.isin(l0,sus)&(n==2)&(q[:,2]>17-np.clip((q[:,1]+38)*1.2,0,12));n[cor]=0;n[np.isin(l0,sus)&(n==0)&(q[:,1]<-50)&(q[:,2]<18)]=4;n[np.isin(l0,sus)&(n==1)&(q[:,1]>-30)]=0
    A=L.copy()
    for v,c in((1,tap),(2,st)): A[tuple(w[n==v].T)]=c
    F=np.zeros(L.shape,bool);F[tuple(w[n==3].T)]=True;A[F]=catre(F,lob,L);F[:]=False;F[tuple(w[n==4].T)]=True;A[F]=catre(F,lob+[st,k('forceps-major')],A)
    B=A==st;c=np.nonzero(B);b_=tuple(slice(i.min()-8,i.max()+9) for i in c);B=B[b_];inch=E(E(~B)<=1.75)>1.75;F[:]=False;F[b_]=inch&~B;F&=np.isin(A,lob)&~gri;A[F]=st # goluri inguste
    # netezire si bucati razlete
    R=np.isin(A,lob+[tap,st])&~gri&~V;a,b=[np.argwhere(np.isin(A,[tap,st])).min(0)-6,np.argwhere(np.isin(A,[tap,st])).max(0)+7];b_=tuple(slice(max(0,i),j) for i,j in zip(a,b));H=A[b_];C=H.copy();best=np.zeros(H.shape,np.float32)
    for r in lob+[tap,st]+sus:
        f=gf((H==r).astype(np.float32),.8 if r in(tap,st) else 1.);t=(f>best)&R[b_];C[t]=r;best[t]=f[t]
    A[b_]=C
    for r,mn in((tap,900),(st,900),(sus[0],900)):
        m=A==r;l,c=label(m);z=np.bincount(l.ravel());z[0]=0;m&=(z<mn)[l]
        if m.any(): A[m]=catre(m,[i for i in lob+[tap,st,k('forceps-major')] if i!=r],A)
    m=A==tap;pu=m&(gf(m.astype(np.float32),1.2)<.3);A[pu]=catre(pu,lob+[st]+sus,A) # puncte razlete
    print(sd,'tapetum mm3',(L==tap).sum()//8,'->',(A==tap).sum()//8,'suprapus',((L==tap)&(A==tap)).sum()//8,'| strat',(L==st).sum()//8,'->',(A==st).sum()//8,'suprapus',((L==st)&(A==st)).sum()//8);return A
