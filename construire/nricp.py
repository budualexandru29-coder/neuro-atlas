# Aseaza o suprafata pe o margine tinta printr-o deplasare neteda: fiecare varf cauta marginea cu normala asemanatoare, iar deplasarea este tinuta neteda (energie de incovoiere), din ce in ce mai putin rigida.
# Astfel suprafata nu se increteste acolo unde marginea este departe sau lipseste.
import numpy as np,scipy.sparse as sp;from scipy.sparse.linalg import splu,cg,LinearOperator;from scipy.spatial import cKDTree
def cot(u,F): # laplacianul cu cotangente si aria fiecarui varf
    I=[];J=[];V=[];n=len(u);ar=np.zeros(n)
    for a in range(3):
        i,j,k=F[:,a],F[:,(a+1)%3],F[:,(a+2)%3];p,q=u[i]-u[k],u[j]-u[k];cr=np.linalg.norm(np.cross(p,q),axis=1);c=.5*np.clip((p*q).sum(1)/np.maximum(cr,1e-6),.02,3.);I+=[i,j];J+=[j,i];V+=[c,c];ar+=np.bincount(i,cr/6,n)
    A=sp.csr_matrix((np.concatenate(V),(np.concatenate(I),np.concatenate(J))),(n,n));return A-sp.diags(np.asarray(A.sum(1)).ravel()),np.maximum(ar,1e-4)
def nricp(u,F,N,w,t,tn,tw,lam=(16,12,9,7,5.5,4.5,3.6,3),it=4,rmax=5.,nmin=.35,kn=2.,alun=.04):
    '''u,F,N: suprafata si normalele spre exterior; w: greutatea fiecarui varf (0 = ramane pe loc); t,tn,tw: punctele tintei, normalele si increderea'''
    a=np.flatnonzero(w>0);nv=len(a);tr=(w[F]>0).any(1);S,g=np.unique(F[tr],return_inverse=True);F_=g.reshape(-1,3);L,A=cot(u[S],F_);im=np.full(len(u),-1);im[S]=np.arange(len(S));sel=im[a];B=sp.diags(1/np.sqrt(A))@L;B=B[:,sel];K=(B.T@B).tocsr()
    kt=cKDTree(np.c_[t,kn*tn]);d=np.zeros((nv,3));Aa=A[sel];q=u.copy();ist=[]
    for l in lam:
        b=(l/6.2832)**4
        for _ in range(it):
            fn=np.cross(q[F[tr]][:,1]-q[F[tr]][:,0],q[F[tr]][:,2]-q[F[tr]][:,0]);nn=np.stack([np.bincount(F[tr].ravel(),np.repeat(fn[:,c],3),len(u)) for c in range(3)],1)[a];nn/=np.maximum(np.linalg.norm(nn,axis=1,keepdims=True),1e-9);nn*=np.where((nn*N[a]).sum(1)<0,-1,1)[:,None] if _==0 and l==lam[0] else SG[:,None]
            if _==0 and l==lam[0]: SG=np.where((np.stack([np.bincount(F[tr].ravel(),np.repeat(fn[:,c],3),len(u)) for c in range(3)],1)[a]*N[a]).sum(1)<0,-1.,1.)
            ds,j=kt.query(np.c_[q[a],kn*nn],k=1);n_=tn[j];e=((t[j]-q[a])*n_).sum(1);co=(n_*nn).sum(1);di=np.linalg.norm(t[j]-q[a],axis=1);ok=np.clip((co-nmin)/.3,0,1)*(di<rmax)*tw[j]*w[a];W=ok*Aa
            to=((t[j]-u[a])*n_).sum(1);rh=((1-alun)*to[:,None]*n_+alun*(t[j]-u[a]))*W[:,None]
            f=lambda x:(lambda X:(b*(K@X)+W[:,None]*((1-alun)*(X*n_).sum(1)[:,None]*n_+alun*X)+1e-5*Aa[:,None]*X).ravel())(x.reshape(nv,3))
            if _==0: lu=splu((b*K+sp.diags(.4*W+1e-5*Aa)).tocsc(),permc_spec='MMD_AT_PLUS_A',options=dict(SymmetricMode=True))
            x,_i=cg(LinearOperator((3*nv,)*2,matvec=f),rh.ravel(),x0=d.ravel(),rtol=1e-3,maxiter=60,M=LinearOperator((3*nv,)*2,matvec=lambda x:lu.solve(x.reshape(nv,3)).ravel()));d=x.reshape(nv,3);q[a]=u[a]+d
        ist.append((l,float(np.sqrt((W*e*e).sum()/max(W.sum(),1e-9)).round(3))))
    print('   nricp',nv,'varfuri; rms',ist);return q
