# O toarta falsa a scoartei (un tunel de 1 mm prin peretele istmului cingular stang, din suprafata mediana pana in santul din spate; pe scanare acolo este scoarta) se taie, iar cele doua capete se inchid si se netezesc. Varfurile isi pastreaza numerele, deci etichetele raman valabile. -> ex/pial_L.npz
import numpy as np,shutil,os,sys
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
X='/home/user/w/ex/';D=[('L',(-1.8,-50.8,15.2),0,1.4)] # emisfera, centru MNI, axa taieturii, raza cautarii
for h,c,ax,rz in D:
    F=X+f'pial_{h}.npz';B=X+f'pial_{h}_cu_toarta.npz'
    if not os.path.exists(B): shutil.copy(F,B)
    P=dict(np.load(B));v=P['v'].astype(float);f=P['f'].astype(np.int64);c=np.array(c);eu=lambda f:len(np.unique(f))-len(np.unique(np.sort(np.r_[f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]],1),axis=0))+len(f)
    t=v[f];s=t[:,:,ax]-c[ax];cr=np.flatnonzero((s.min(1)<0)&(s.max(1)>=0)&(np.linalg.norm(t.mean(1)-c,axis=1)<4));e=f[cr];A=sp.csr_matrix((np.ones(len(cr)*3),(np.repeat(np.arange(len(cr)),3),e.ravel())),(len(cr),len(v)));K=A@A.T;K.data=(K.data>=2)*1.;K.eliminate_zeros();n,l=connected_components(K,directed=False)
    for k in range(n): print('contur',k,(l==k).sum(),t[cr[l==k]].reshape(-1,3).mean(0).round(1),t[cr[l==k]].reshape(-1,3).min(0).round(1),t[cr[l==k]].reshape(-1,3).max(0).round(1))
    k=min(range(n),key=lambda k:np.linalg.norm(t[cr[l==k]].reshape(-1,3).mean(0)-c)+(t[cr[l==k]].reshape(-1,3).ptp(0).max()>2*rz)*99) if hasattr(np.ndarray,'ptp') else min(range(n),key=lambda k:np.linalg.norm(t[cr[l==k]].reshape(-1,3).mean(0)-c)+(np.ptp(t[cr[l==k]].reshape(-1,3),axis=0).max()>2*rz)*99)
    sc=cr[l==k];g=np.delete(f,sc,0);print('euler',eu(f),'-> taiat',eu(g));ed=np.r_[f[sc][:,[0,1]],f[sc][:,[1,2]],f[sc][:,[2,0]]];dr={(a,b) for a,b in ed};bd={a:b for a,b in ed if (b,a) not in dr};noi=[]
    while bd: # fiecare margine se inchide cu evantai in jurul varfului ei cel mai apropiat de centru
        a0=next(iter(bd));L=[a0]
        while True:
            b=bd.pop(L[-1])
            if b==L[0]: break
            L.append(b)
        print('margine',len(L),v[L].mean(0).round(1))
        while len(L)>3: # urechea cu varful cel mai ascutit
            q=[np.linalg.norm(v[L[i-1]]-v[L[(i+1)%len(L)]]) for i in range(len(L))];i=int(np.argmin(q));noi.append((L[i-1],L[i],L[(i+1)%len(L)]));L.pop(i)
        noi.append(tuple(L))
    g=np.r_[g,np.array(noi)];print('euler',eu(g));w=v.copy();near=np.unique(g[np.linalg.norm(v[g].mean(1)-c,axis=1)<2.6]);E_=np.r_[g[:,[0,1]],g[:,[1,2]],g[:,[2,0]]];A=sp.csr_matrix((np.ones(len(E_)),(E_[:,0],E_[:,1])),(len(v),)*2);A=((A+A.T)>0).astype(float);A=sp.diags(1/np.maximum(np.asarray(A.sum(1)).ravel(),1))@A;d=np.linalg.norm(v[near]-c,axis=1);p=np.clip((2.6-d)/1.4,0,1)[:,None]*.6
    for _ in range(40): w[near]+=p*((A[near]@w)-w[near])
    N=np.zeros_like(w);q=np.cross(w[g[:,1]]-w[g[:,0]],w[g[:,2]]-w[g[:,0]])
    for a in range(3): np.add.at(N,g[:,a],q)
    N/=np.maximum(np.linalg.norm(N,axis=1,keepdims=True),1e-12);n0=P['n'].astype(float);sg=np.sign((N*n0).sum());n1=n0.copy();n1[near]=N[near]*sg;print('mutate',len(near),'max',np.linalg.norm(w-v,axis=1).max().round(2));P['v']=w.astype(np.float32);P['f']=g.astype(np.int32);P['n']=n1.astype(np.float32);np.savez(F,**P)
