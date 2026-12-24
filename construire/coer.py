# netezire in planul foliilor: directia dominanta din tensorul de structura, apoi medie pe un disc perpendicular pe ea
import numpy as np
from numba import njit,prange
from scipy.ndimage import gaussian_filter as gf
@njit(parallel=True,cache=True,fastmath=True)
def disc(A,E,C,m,off,wt,f,tan):
    n0,n1,n2=A.shape;B=A.copy();g0,g1,g2=C.shape
    for i in prange(n0):
        for j in range(n1):
            for k in range(n2):
                if not m[i,j,k]: continue
                a=min(i//f,g0-1);b=min(j//f,g1-1);c=min(k//f,g2-1);co=C[a,b,c]
                if co<.02: continue
                e0,e1,e2=E[a,b,c,0],E[a,b,c,1],E[a,b,c,2]
                if abs(e0)<.7: p0,p1,p2=0.,e2,-e1
                else: p0,p1,p2=-e2,0.,e0
                l=(p0*p0+p1*p1+p2*p2)**.5;p0/=l;p1/=l;p2/=l;q0=e1*p2-e2*p1;q1=e2*p0-e0*p2;q2=e0*p1-e1*p0
                s=0.;w=0.
                for h in range(len(off)):
                    u=off[h,0];v=off[h,1];x=i+u*p0+v*q0;y=j+u*p1+v*q1;z=k+u*p2+v*q2
                    if x<0 or y<0 or z<0 or x>=n0-1 or y>=n1-1 or z>=n2-1: continue
                    x0=int(x);y0=int(y);z0=int(z)
                    if not m[int(x+.5),int(y+.5),int(z+.5)]: continue
                    x-=x0;y-=y0;z-=z0
                    t=(((A[x0,y0,z0]*(1-z)+A[x0,y0,z0+1]*z)*(1-y)+(A[x0,y0+1,z0]*(1-z)+A[x0,y0+1,z0+1]*z)*y)*(1-x)+((A[x0+1,y0,z0]*(1-z)+A[x0+1,y0,z0+1]*z)*(1-y)+(A[x0+1,y0+1,z0]*(1-z)+A[x0+1,y0+1,z0+1]*z)*y)*x)
                    s+=wt[h]*t;w+=wt[h]
                if w>0: B[i,j,k]=(1-co)*A[i,j,k]+co*s/w
    return B
def tensor(A,m,sg,si,f=4):
    "sg, si in voxeli; tensorul ponderat cu masca m (fara marginea ei), pe grila / f"
    g=gf(A,sg);G=[np.gradient(g,axis=a)*m for a in range(3)];w=lambda q:gf(q[f//2::f,f//2::f,f//2::f].astype(np.float32),si/f)
    J=np.zeros(w(G[0]).shape+(3,3),np.float32)
    for a in range(3):
        for b in range(a,3): J[...,a,b]=J[...,b,a]=w(gf(G[a]*G[b],1.) if f>2 else G[a]*G[b])
    l,v=np.linalg.eigh(J);return v[...,2].astype(np.float32),((l[...,2]-l[...,1])/np.maximum(l[...,2]+l[...,1],1e-9)).astype(np.float32)
def coerent(A,m,E,C,r,it=1,f=4):
    o=[(0.,0.,1.)]+[(R_*np.cos(t),R_*np.sin(t),np.exp(-(R_/r)**2)) for R_,n in((.6*r,6),(1.2*r,8)) for t in np.arange(n)*2*np.pi/n];o=np.array(o,np.float32)
    for _ in range(it): A=disc(A.astype(np.float32),E,C,m,o[:,:2],o[:,2],f,0)
    return A
@njit(parallel=True,cache=True,fastmath=True)
def lic(A,T,C,m,f,n,h):
    "medie in lungul liniei de camp T (grila /f), n pasi de h voxeli in fiecare sens, cu ponderi gaussiene"
    s0,s1,s2=A.shape;g0,g1,g2=C.shape;B=A.copy()
    for i in prange(s0):
        for j in range(s1):
            for k in range(s2):
                if not m[i,j,k]: continue
                s=A[i,j,k];w=1.
                for sg in(-1.,1.):
                    x=float(i);y=float(j);z=float(k);a=0.;b=0.;c=0.
                    for q in range(1,n+1):
                        u=min(int(x)//f,g0-1);v=min(int(y)//f,g1-1);r=min(int(z)//f,g2-1);co=C[u,v,r]
                        if co<.03: break
                        t0=T[u,v,r,0];t1=T[u,v,r,1];t2=T[u,v,r,2]
                        if q==1: t0*=sg;t1*=sg;t2*=sg
                        elif t0*a+t1*b+t2*c<0: t0=-t0;t1=-t1;t2=-t2
                        a=.5*a+t0;b=.5*b+t1;c=.5*c+t2;l=(a*a+b*b+c*c)**.5+1e-9;a/=l;b/=l;c/=l
                        x+=h*a;y+=h*b;z+=h*c;xi=int(x+.5);yi=int(y+.5);zi=int(z+.5)
                        if xi<0 or yi<0 or zi<0 or xi>=s0 or yi>=s1 or zi>=s2 or not m[xi,yi,zi]: break
                        e=np.exp(-2.*(q/n)**2)*co;s+=e*A[xi,yi,zi];w+=e
                B[i,j,k]=s/w
    return B
def tangent(A,sd,core,sg,si,f=4):
    "directia foliei pe suprafata: tensorul gradientului lui A proiectat in planul tangent la sd"
    g=gf(A,sg);G=[np.gradient(g,axis=a) for a in range(3)];n=[np.gradient(sd,axis=a) for a in range(3)];l=np.sqrt(sum(q*q for q in n))+1e-6;n=[q/l for q in n];d=sum(a*b for a,b in zip(G,n));G=[(a-d*b)*core for a,b in zip(G,n)]
    dn=lambda q,s:gf(gf(q,1.)[f//2::f,f//2::f,f//2::f],s/f);J=np.zeros(dn(core,si).shape+(3,3),np.float32)
    for a in range(3):
        for b in range(a,3): J[...,a,b]=J[...,b,a]=dn(G[a]*G[b],si)
    N=np.stack([dn(q*core,si*.4) for q in n],-1);N/=np.linalg.norm(N,axis=-1,keepdims=True)+1e-9
    l,v=np.linalg.eigh(J);e=v[...,2];C=((l[...,2]-l[...,1])/np.maximum(l[...,2]+l[...,1],1e-12)).astype(np.float32);t=np.cross(e,N);t/=np.linalg.norm(t,axis=-1,keepdims=True)+1e-9
    return t.astype(np.float32),C
