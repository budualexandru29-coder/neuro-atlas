# Sacul dural, tecile radacinilor si traseul radacinilor prin ele (a optsprezecea verificare). Chemat de grosimi.py dupa umflatura lombara.
#   Peretele sacului ramane cel de dinainte (Z-Anatomy, prelungit pana la S2 in rep_zx_maduva.py), fara cutele din fata si fara ingustarea de la conul medular.
#   Latimea, unde sablonul iesea sub limitele normale: la gat dupa Kato 2012 (Eur Spine J 21:1499, 1211 oameni: arie 150-205 mm2, diametru sagital 9,6-11,8 mm), la L4-L5 dupa Iwahashi 2016 (PLoS ONE 11:e0160002; studiul masoara de la L1-L2 la L4-L5), continuata treptat la L5-S1.
#   Sus, sacul se largeste si se prinde pe marginea gaurii occipitale. Primul ganglion spinal din atlas este C2 (sirul: C2-C8, T1-T12, L1-L5, S1-S5); C1 are doar radicele anterioare.
#   Radicelele pleaca de pe maduva din acelasi loc, coboara prin spatiul subarahnoidian si ies toate prin teaca de la nivelul lor, pana la ganglion.
import numpy as np
from scipy.ndimage import gaussian_filter1d as gf,median_filter,grey_closing
from scipy.sparse.csgraph import connected_components as cc
from raze_nervi import sudat,normale,vecini
from scipy.spatial import cKDTree as KD
from scipy.interpolate import PchipInterpolator as pc_
from umflatura import polar,TH
NT=len(TH)-1
def curata(v,f): P,j=sudat(np.asarray(v,float));F=j[np.asarray(f,np.int64)];F=F[(F[:,0]!=F[:,1])&(F[:,1]!=F[:,2])&(F[:,0]!=F[:,2])];return P,F
def sectiune(P,F,h): # segmentele [n,2,(x,z)] in care planul orizontal y=h taie forma
    d=P[F][:,:,1]-h;S=[]
    for i,j in((0,1),(1,2),(2,0)): m=d[:,i]*d[:,j]<0;w=np.where(m,d[:,i]/(d[:,i]-d[:,j]+1e-12),np.nan)[:,None];a,b=P[F[:,i]][:,[0,2]],P[F[:,j]][:,[0,2]];S.append(a+w*(b-a))
    S=np.stack(S,1);m=np.isfinite(S[:,:,0]).sum(1)==2;S=S[m];return S[np.isfinite(S[:,:,0])].reshape(-1,2,2)
class Cil: # coordonate cilindrice in jurul axei sacului: inaltime y, unghi (0 = lateral stanga, pi/2 = in fata), raza
    def __init__(s,Y,zm): s.Y,s.z=Y,zm
    def zc(s,y): return np.interp(y,s.Y,s.z)+np.clip(np.asarray(y)-s.Y[0],-3,0)*(s.z[1]-s.z[0])/(s.Y[1]-s.Y[0])
    def spre(s,p): d=p[:,2]-s.zc(p[:,1]);return p[:,1],np.arctan2(d,p[:,0]),np.hypot(p[:,0],d)
    def din(s,y,t,r): return np.c_[r*np.cos(t),y,s.zc(y)+r*np.sin(t)]
    def cit(s,T,y,t):
        i=np.clip(np.interp(y,s.Y,np.arange(len(s.Y))),0,len(s.Y)-1.001);t=(t+np.pi)%(2*np.pi)-np.pi;j=np.interp(t,TH,np.arange(NT+1)).clip(0,NT-.001);a,b=i.astype(int),j.astype(int);u,w=i-a,j-b
        h=np.asarray(y,float);return ((T[a,b]*(1-w)+T[a,b+1]*w)*(1-u)+(T[a+1,b]*(1-w)+T[a+1,b+1]*w)*u)*np.where(h<s.Y[0],capat(h)/capat(s.Y[0]),1.) # sub ultimul rand sacul se inchide (y 938)
SUS=1559. # ultimul rand al sacului, la gaura occipitala
def gaura(z): return 1554.4+.139*(z+48.5) # planul gaurii occipitale (basion y 1560, z -6; opisthion y 1554, z -48)
def tabele(dura,cord,sus=None):
    P,F=curata(*dura);l=cc(vecini(P,F),False)[1];q=np.bincount(l).argmax();F=F[l[F[:,0]]==q];Y=np.arange(941.,min(P[l==q][:,1].max()-.3,1553),3.);S=[sectiune(P,F,h) for h in Y];z=[]
    for s in S: m=np.abs(s[:,:,0]).min(1)<3;a=s[m][:,:,1];z.append((a.min()+a.max())/2)
    z=gf(median_filter(np.array(z),7,mode='nearest'),1.5,mode='nearest');K=Cil(Y,z);R=np.array([polar(s[:,:,0],s[:,:,1]-c,False) for s,c in zip(S,z)])
    if sus: z=z+gf(np.interp(Y,[941,945,950,955,969],[-5.,-4.5,-3.2,-2.2,0]),1.,mode='nearest');e=np.arange(Y[-1]+3,sus+.1,3.);Y=np.r_[Y,e];z=np.r_[z,np.full(len(e),z[-1])];R=np.r_[R,np.tile(R[-1],(len(e),1))];K=Cil(Y,z)
    P,F=curata(*cord);C=np.zeros_like(R)
    for i,h in enumerate(Y):
        s=sectiune(P,F,h)
        if len(s)>5: C[i]=polar(s[:,:,0],s[:,:,1]-z[i],True)
    return K,R,C
def intinde(r,sx,sf,sb): # un rand al peretelui, largit pe lateral de sx, in fata de sf, in spate de sb
    t,q=TH[:-1],r[:-1];x=q*np.cos(t)*sx;z=q*np.sin(t);z=z*np.where(z>0,sf,sb);a=np.arctan2(z,x);o=np.argsort(a);w=np.interp(t,a[o],np.hypot(x,z)[o],period=2*np.pi);return np.r_[w,w[0]]
def capat(h): return np.sqrt(np.maximum(1-(np.maximum(956-h,0)/18.)**1.7,1e-4)) # capatul rotunjit al sacului, la S2 (y 938)
def latimi(Y,R): # largeste sacul la gat si la L4-S1, il duce pana la gaura occipitala si ii rotunjeste capatul de jos
    from scipy.interpolate import PchipInterpolator as pc
    i0,i1,i2=[np.abs(TH-a).argmin() for a in(0,np.pi/2,-np.pi/2)];dT=TH[1]-TH[0];R=R.copy();k=Y<=1541
    lat=pc([1392,1412,1434,1448,1458,1473,1490,1504,1518,1530,1541,1552.7,1556,1560],[0,7.4,8.5,8.8,9.,9.2,8.6,8.7,9.2,8.1,9.5,12.3,14.3,15.2])
    fata=pc([1530,1541,1547,1550,1553,1556,1560],[R[np.abs(Y-1530).argmin(),i1],6.8,8.6,10.2,12.4,14.8,18.3]);spate=pc([1530,1541,1546,1550,1552,1554.5,1560],[R[np.abs(Y-1530).argmin(),i2],7.4,8.8,11.2,14,17.4,18.4])
    arie=pc([935,955,965,975,985,1000,1016,1040],[84,88,97,103,109,117,0,0])
    for i,h in enumerate(Y):
        A=.5*(R[i,:-1]**2).sum()*dT;l=R[i,i0]
        if h>=1392: a=l+(max(float(lat(h)),l)-l)*float(S3((h-1392)/20));f=float(fata(h)) if h>1530 else R[i,i1];b=float(spate(h)) if h>1530 else R[i,i2];R[i]=intinde(R[i],a/l,f/R[i,i1],b/R[i,i2])
        elif h<1016 and h>=955: q=np.sqrt(max(float(arie(h)) if h<=1000 else A+(117-A)*float(S3((1016-h)/16)),A)/A);R[i]=intinde(R[i],q,q,q)
    j=np.abs(Y-956).argmin() # capatul: se strange lin pana la S2 (y 938)
    for i in range(j): R[i]=R[j]*capat(Y[i])/capat(Y[j])
    return R
def linii(P,F,pas=1.6): # linia centrala si raza fiecarui fir
    M=vecini(P,F);l=cc(M,False)[1];W=M.tocoo();import scipy.sparse as sp;from scipy.sparse.csgraph import dijkstra
    D=sp.coo_matrix((np.linalg.norm(P[W.row]-P[W.col],axis=1),(W.row,W.col)),M.shape).tocsr();o=[]
    for q in np.unique(l):
        J=np.flatnonzero(l==q);a=J[P[J][:,1].argmax()];d=dijkstra(D,indices=a)[J];X=[];s=[]
        for x in np.arange(0,d.max()+pas,pas):
            k=np.abs(d-x)<.75*pas
            if k.sum()>=3: X.append(P[J][k].mean(0));s.append(x)
        X,s=np.array(X),np.array(s);e=np.linalg.norm(np.diff(X,axis=0),axis=1);r=np.median(np.linalg.norm(P[J]-X[np.abs(d[:,None]-s).argmin(1)],axis=1));sf=np.arange(0,s[-1]+.1,pas);X=np.array([np.interp(sf,s,X[:,a]) for a in range(3)]).T;o.append((J,d,X,sf,r))
    return o
S3=lambda t:np.clip(t,0,1)**2*(3-2*np.clip(t,0,1))
def cadru(X): # cadre fara rasucire de-a lungul unei linii: tangenta, u (spre in sus), w
    s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))];T=np.gradient(X,s,axis=0);T/=np.linalg.norm(T,axis=1)[:,None];u=np.array([0,1.,0]);U=[]
    for t in T: u=u-t*(u@t);u=u/np.linalg.norm(u);U.append(u)
    return s,T,np.array(U),np.cross(T,np.array(U))
def lin_(X,n): # n puncte la distante egale pe o curba neteda prin punctele date
    from scipy.interpolate import PchipInterpolator
    s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))];k=np.r_[True,np.diff(s)>1e-3];X,s=X[k],s[k];Y=PchipInterpolator(s,X)(np.linspace(0,s[-1],n));Y[1:-1]=(Y[:-2]+2*Y[1:-1]+Y[2:])/4;return Y
def tub(X,ru,rw,n,inchis=True): # tub cu sectiune eliptica; inchis simplu la capete
    s,T,U,W=cadru(X);a=np.arange(n)*2*np.pi/n;ru,rw=np.broadcast_to(ru,len(X)),np.broadcast_to(rw,len(X));v=(X[:,None]+U[:,None]*np.cos(a)[None,:,None]*ru[:,None,None]+W[:,None]*np.sin(a)[None,:,None]*rw[:,None,None]).reshape(-1,3);m=len(X);i=np.arange(m-1)[:,None]*n;j=np.arange(n)[None];q=(j+1)%n
    f=np.r_[np.stack([i+j,i+q,i+n+q],-1).reshape(-1,3),np.stack([i+j,i+n+q,i+n+j],-1).reshape(-1,3)]
    if inchis: v=np.r_[v,[X[0],X[-1]]];j,q=j[0],q[0];f=np.r_[f,np.c_[np.full(n,m*n),q,j],np.c_[np.full(n,m*n+1),(m-1)*n+j,(m-1)*n+q]]
    return v,f
def adancime(B): # B: lista de (KDTree, normale); intoarce functia care spune cat intra fiecare punct in os
    def f(v):
        A=np.zeros(len(v))
        for t,n in B: d,j=t.query(v,k=4,distance_upper_bound=4.);ok=np.isfinite(d).all(1);jj=np.where(np.isfinite(d),j,0);w=((v[:,None]-t.data[jj])*n[jj]).sum(2);A=np.maximum(A,np.where(ok&(w<0).all(1),-w.max(1),0))
        return A
    return f
def aplica(ia_,ids,os_=None): # ia_(id) -> varfuri, fete; os_(puncte) -> cat intra fiecare in os; intoarce {id: (varfuri, fete)}
    V=[];F=[];N=0
    for i in ids:
        if i.startswith('segmentum-medullae'): v,f=ia_(i);V.append(np.asarray(v,float));F.append(np.asarray(f,np.int64)+N);N+=len(v)
    K,R0,C=tabele(ia_('dura-mater-spinalis'),(np.concatenate(V),np.concatenate(F)),SUS);Y=K.Y
    # peretele: fara urmele tecilor vechi, fara cute, fara ingustarea de la con
    per=lambda T,fn:(lambda q:np.c_[q[:,20:20+NT],q[:,20]])(fn(np.c_[T[:,NT-20:NT],T[:,:NT],T[:,:21]]))
    R=median_filter(R0,(9,1),mode='nearest');R=.5*(R+R[:,(NT//2-np.arange(NT+1))%NT]);R=per(R,lambda q:grey_closing(q,(1,13)));jos=Y<1165;Q=grey_closing(R,(15,1),mode='nearest');R=np.where(jos[:,None],np.maximum(R,Q),R);R=per(gf(R,1.3,axis=0,mode='nearest'),lambda q:gf(q,1.6,axis=1))
    b=S3((Y-958)/24)[:,None];R=latimi(Y,R0*(1-b)+R*b);C=per(C,lambda q:gf(grey_closing(q,(1,21)),1.2,axis=1));R=np.maximum(R,np.where(C>0,C+1.,0))
    va=np.concatenate([np.asarray(ia_(i)[0],float) for i in ('arteria-spinalis-anterior-truncus-longitudinalis','arteria-spinalis-posterior-s','arteria-spinalis-posterior-d')]);va=va[(va[:,1]>Y[0])&(va[:,1]<1548)] # arterele spinale raman in sac: peretele se ridica lin peste ele
    y,t,r=K.spre(va);e=r+.3-K.cit(R,y,t);m=e>0;U=np.zeros_like(R)
    for h,a,x in zip(y[m],t[m],e[m]): dt=np.abs((TH-a+np.pi)%(2*np.pi)-np.pi);U=np.maximum(U,x*S3(1.6-np.abs(Y-h)/12)[:,None]*S3(1.5-dt/.5)[None])
    R=R+U
    out={};teci=[]
    def raza_teaca(n,s): p=np.exp(-np.maximum(s,0)/1.5);return n['b']+(n['ay']-n['b'])*p,n['b']*.95+(n['az']-n['b'])*p
    def teaca_oblica(n): # L3-S4: teaca iese pe lungul sacului; tubul porneste dinauntru si se pastreaza numai ce este in afara peretelui
        X=n['X'];s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))];d=X[0]-X[min(3,len(X)-1)];d/=np.linalg.norm(d);y0=K.spre(X[:1])[0];er=X[0]-np.array([0,X[0][1],K.zc(X[0][1])]);er/=np.linalg.norm(er);h=np.arange(7.,0,-.5);A=X[0]+d*h[:,None]-er*(2.4*n['b']*S3(h/6.))[:,None]
        s2=np.r_[np.arange(0,min(8.,s[-1]-4),.5),np.linspace(min(8.,s[-1]-4),s[-1],max(3,int((s[-1]-min(8.,s[-1]-4))/1.4)+2))];Xs=np.r_[A,np.c_[[np.interp(s2,s,X[:,q]) for q in range(3)]].T];st=np.r_[-h,s2];cap=S3((st-s[-1]+3)/3);ru,rw=raza_teaca(n,st);b=n['b'];ru=ru+(min(1.5,b+.2)-b)*cap;rw=rw+(min(1.48,b+.2)-b*.95)*cap;v,f=tub(Xs,ru,rw,20,False)
        y,t,r=K.spre(v);w=K.cit(R,y,t);e=(r-w-.01).reshape(-1,20);V=v.reshape(-1,20,3);i=np.zeros(e.shape,bool)
        for j in range(20): # fiecare linie a tubului incepe exact unde iese din perete
            q=np.flatnonzero((e[:,j]<0)&(st<14))
            if len(q) and q[-1]+1<len(st): q=q[-1];z=e[q,j]/(e[q,j]-e[q+1,j]);V[:q+1,j]=V[q,j]+(V[q+1,j]-V[q,j])*z;i[:q+1,j]=True
        v=V.reshape(-1,3);f=f[~i.ravel()[f].all(1)];return v*[n['sg'],1,1],f if n['sg']>0 else f[:,::-1]
    def aseaza(w,r,ns): # firul ramane in sac sau in teaca lui; w: puncte in oglinda pe partea stanga
        w=lin_(w,2*len(w)-1);AX=[(lambda X,s:(X,s,raza_teaca(n,s)))(np.c_[[np.interp(np.linspace(0,1,80),np.linspace(0,1,len(n['X'])),n['X'][:,q]) for q in range(3)]].T,np.linspace(0,np.linalg.norm(np.diff(n['X'],axis=0),axis=1).sum(),80)) for n in ns]
        for it in range(15):
            if it<13: w[1:-1]+=.35*((w[:-2]+w[2:])/2-w[1:-1])
            y,t,ra=K.spre(w);e=ra+r+.12-K.cit(R,y,t);bun=e<=0;dep_=np.full(len(w),9.);tr=np.zeros_like(w)
            for X,s,(ru,rw) in AX:
                D=np.linalg.norm(w[:,None]-X,axis=2);j=D.argmin(1);d=D[np.arange(len(w)),j];lim=np.maximum(np.minimum(ru,rw)[j]*np.interp(s[j],[0,1,4],[.62,.75,1])-r-.12,.05);bun|=(d<=lim)&(j>0)|(j>=77);c=d-lim;k=(c<dep_)&(j>0);dep_[k]=c[k];tr[k]=((X[j]-w)*(c/np.maximum(d,1e-6))[:,None])[k]
            o_=K.din(y,t,ra-np.maximum(e,0))-w;m=np.where((np.maximum(e,0)<dep_)[:,None],o_,tr);m[bun]=0;m[0]=m[-1]=0;w=w+m
        k=np.arange(len(w))%2==0;k[-1]=True # punctele dese raman numai la gura tecii
        for n in ns: k|=np.linalg.norm(w-n['M'],axis=1)<7
        return w[k]
    def iese(w,r,n): # cu cat iese un fir si din sac, si din teaca lui
        w=lin_(w,4*len(w));X=n['X'];s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))];y,t,ra=K.spre(w);e=ra+r-K.cit(R,y,t);D=np.linalg.norm(w[:,None]-X,axis=2);j=D.argmin(1);ru,rw=raza_teaca(n,s);d=D.min(1)+r-np.minimum(ru,rw)[j]*np.interp(s[j],[0,1,4],[.66,.8,1]);d=np.where(j==0,9,np.where(j>=len(X)-2,-1,d));return np.minimum(e,d).max()
    def raze_fir(X,r): # subtiat lin la capatul de pe maduva
        s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))];o=np.full(len(X),float(r));y,t,ra=K.spre(X[[0,-1]]);c=K.cit(C,y,t)
        for q,z in ((0,s),(1,s[-1]-s)):
            if c[q]>0 and abs(ra[q]-c[q])<1.: o*=np.interp(z,[0,2,7],[.3,.58,1])
        return o
    def teaca(n): # de pe perete pana pe ganglion, larga la gura si apoi stransa pe radacina
        if n['k']>20: return teaca_oblica(n)
        X=n['X'];s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))];s2=np.array([0,.35,.8,1.4,2.2]);s2=s2[s2<s[-1]-.5];s2=np.r_[s2[:-1],np.linspace(s2[-1],s[-1],max(2,int((s[-1]-s2[-1])/1.6)+2))]
        X=np.c_[[np.interp(s2,s,X[:,q]) for q in range(3)]].T;b=n['b'];p=np.exp(-s2/1.5);cap=S3((s2-s2[-1]+3)/3);ru=b+(n['ay']-b)*p+(min(1.5,b+.2)-b)*cap;rw=b*.95+(n['az']-b)*p+(min(1.48,b+.2)-b*.95)*cap;m=16;v,f=tub(X,ru,rw,m,False)
        q=v[:m];y,t,r=K.spre(q);v[:m]=K.din(y,t,K.cit(R,y,t)+.01)
        for w,o in((1,.62),(2,.3)): # primele inele nu intra sub perete
            q=v[w*m:(w+1)*m];y,t,r=K.spre(q);v[w*m:(w+1)*m]=K.din(y,t,np.maximum(r,K.cit(R,y,t)+.12*w))
        return v*[n['sg'],1,1],f if n['sg']>0 else f[:,::-1]
    # nivelurile
    GA={}
    for sd in 'sd':
        P,F_=curata(*ia_('ganglia-spinalia-'+sd));l=cc(vecini(P,F_),False)[1]
        if os_: # un ganglion care intra in os se muta cat sa iasa din el, cel mult 1,8 mm
            g_=np.arange(-1.8,1.81,.6);D=np.stack(np.meshgrid(g_,g_,g_),-1).reshape(-1,3);D=D[np.linalg.norm(D,axis=1)<1.85];D=D[np.argsort(np.linalg.norm(D,axis=1))]
            for t in range(l.max()+1):
                a0=os_(P[l==t]).max()
                if a0>.25: c=[max(os_(P[l==t]+d).max()-.05,0)+.12*np.linalg.norm(d) for d in D];d=D[int(np.argmin(c))];P[l==t]+=d;print('ganglion',sd,P[l==t].mean(0).round(0),'in os %.1f -> %.1f, mutat %.1f'%(a0,os_(P[l==t]).max(),np.linalg.norm(d)))
            out['ganglia-spinalia-'+sd]=(P,F_)
        G=np.array([P[l==t].mean(0) for t in range(l.max()+1)]);GA[sd]=G[np.argsort(-G[:,1])]
    P,F_=curata(*ia_('cauda-equina'));LC=linii(P,F_);par=[];fas={} # firele cozii de cal: fiecare de la maduva pana la ganglionul lui
    for i,(J,d,X,sf,r) in enumerate(LC): # L5 din dreapta: in sablon cele patru fire sunt lipite intr-o singura bucata, din care linia centrala scotea doua; se iau cele din stanga, in oglinda
        if len(J)>1400: LC=LC[:i]+[(J_.copy(),d_,X_*[-1,1,1],s_,r_) for J_,d_,X_,s_,r_ in LC if len(J_)>700 and X_[0][0]*X[0][0]<0 and np.abs(X_[:,0]).max()>40 and abs(X_[np.abs(X_[:,0]).argmax()][1]-X[np.abs(X[:,0]).argmax()][1])<4]+LC[i+1:];print('L5 dreapta: fire in oglinda',len(LC));break
    for J,d,X,s,r in LC:
        sg=1 if np.median(X[:,0])>0 else -1
        if X[:,1].max()<1000: continue
        GG=GA['s' if sg>0 else 'd'][21:28]*[sg,1,1];Z=X*[sg,1,1];far=np.linalg.norm(Z-Z[0],axis=1).argmax();dbl=Z[-1][1]>1080
        for a,b,inv in ((0,far+1,False),(far,len(Z),True)) if dbl else ((0,len(Z),False),):
            q=np.arange(a,b);D=np.linalg.norm(Z[q][:,None]-GG,axis=2);iG,k=np.unravel_index(D.argmin(),D.shape)
            if D.min()>3.5: continue # filum terminale
            q=q[iG:][::-1] if inv else q[:iG+1];par.append([J,d,s,q,Z,r,sg,k+21])
            y,t,ra=K.spre(Z[q]);i0=np.flatnonzero(ra<K.cit(R,y,t));w=Z[q[int(i0[-1]) if len(i0) else 0:]];c=np.r_[0,np.cumsum(np.linalg.norm(np.diff(w,axis=0),axis=1))];fas.setdefault((sg,k+21),[]).append(np.array([np.interp(np.linspace(0,c[-1],24),c,w[:,e]) for e in range(3)]).T)
    def axa(X,g_): # axa unei teci care urmeaza un manunchi de fire: de la perete pana pe ganglion
        X=np.c_[[gf(X[:,e],1.5,mode='nearest') for e in range(3)]].T;y,t,ra=K.spre(X[:1]);X=X+(K.din(y,t,K.cit(R,y,t))-X[:1])*np.linspace(1,0,24)[:,None]**2;d=X[-6]-g_;d/=np.linalg.norm(d);E=g_+d*elg(d)*.62;m=np.linalg.norm(X-g_,axis=1)>np.linalg.norm(E-g_)+.8;X=np.r_[X[:np.flatnonzero(~m)[0]] if (~m).any() else X,[E]];X=lin_(X,max(8,int(np.linalg.norm(np.diff(X,axis=0),axis=1).sum()/.9)));y,a,_=[float(q[0]) for q in K.spre(X[:1])];return X,E,y,a
    NV={};elg=lambda d:1/np.sqrt((d[0]/2.75)**2+(d[1]/1.95)**2+(d[2]/1.8)**2)
    def nivel(k,g,sg,grade,b):
        g_=g*[sg,1,1];dim=dict(b=b,ay=2.7 if k<8 else 2.1 if k<19 else 1.8 if k<25 else 1.5,az=2. if k<8 else 1.8 if k<19 else 1.6 if k<25 else 1.4)
        if k<21: # C2-L2: gura tecii putin deasupra ganglionului
            med=abs(g[0])-2.7;y=g[1]
            for _ in range(8): a=float(np.clip(np.arctan2(g[2]-K.zc(y),abs(g[0])),-.6,.6));rw=K.cit(R,np.array([y]),np.array([a]))[0];y=g[1]+max(med-rw*np.cos(a),.8)*np.tan(np.radians(grade))
            M=np.array([rw*np.cos(a),y,K.zc(y)+rw*np.sin(a)]);d=M-g_;d/=np.linalg.norm(d);E=g_+d*elg(d)*.62;af=np.array([np.cos(a),-.35,np.sin(a)]);h=np.linalg.norm(E-M);t=np.linspace(0,1,max(8,int(h/.9)))[:,None];X=(1-t)**3*M+3*(1-t)**2*t*(M+af*h*.38)+3*(1-t)*t*t*(E+d*h*.25)+t**3*E
        else: # L3-S4: teaca urmeaza manunchiul de fire, asa cum trece prin canal si prin gaura intervertebrala
            X=np.mean(fas[(sg,k)],0);X,E,y,a=axa(X,g_);M=X[0]
        return dict(k=k,G=g_,M=M,a=a,y=float(y),X=X,sg=sg,E=E,**dim)
    for sd,sg in(('s',1),('d',-1)):
        NV[sd]=[]
        for k,g in enumerate(GA[sd][:28]): # C2-C8 0-6, T1-T12 7-18, L1-L5 19-23, S1-S4 24-27
            for gr,b in ([(q,1.42) for q in range(35 if k<8 else 48 if k<19 else 55,4,-6)] if k<21 else [(0,1.3),(0,1.15),(0,1.),(0,.88)]): # unde teaca ar atinge pediculul de deasupra, iese mai jos
                n=nivel(k,g,sg,gr,b);ad=os_(teaca(n)[0]).max() if os_ else 0
                if ad<.3: break
            if ad>=.3 and k>20: # canalul sacrat e ingust: teaca se muta putin, cat sa nu atinga osul
                X0=n['X'].copy();f=np.sin(np.linspace(0,np.pi,len(X0)))**.6;be=(ad,X0)
                for dx in np.arange(0,2.1,.4):
                    for dz in np.arange(-2,2.1,.4): n['X']=X0+f[:,None]*[dx,0,dz];q=os_(teaca(n)[0]).max();be=min(be,(q+.02*np.hypot(dx,dz),n['X']),key=lambda x:x[0])
                ad,n['X']=be
            NV[sd].append(n)
            if ad>=.3: print('teaca',sd,k,'in os %.1f'%ad)
    # radicelele C1-L2
    def loc(n,u,w,s): # pozitia unui fir in teaca: u in sus, w in fata, s de la 0 (gura) la 1 (ganglion)
        X=n['X'];sx,T,U,W=cadru(X);W=W*np.sign(W[0][2] or 1);q=np.interp(s*sx[-1],sx,np.arange(len(X)));i=np.clip(q.astype(int),0,len(X)-2);h=(q-i)[:,None];mx=lambda A:A[i]*(1-h)+A[i+1]*h;p=np.exp(-s*sx[-1]/1.5);b_=n['b']-.7;ku=(b_+(n['ay']-1.42)*.35*p)[:,None];kw=(b_+(n['az']-1.42)*.5*p)[:,None];return mx(X)+mx(U)*u*ku+mx(W)*w*kw
    for sd,sg in(('s',1),('d',-1)):
        for fel in('anteriores','posteriores'):
            i=f'radices-{fel}-nervorum-spinalium-{sd}';P,F_=curata(*ia_(i));P=P*[sg,1,1];LI=linii(P,F_,1.2);GG=np.array([n['G'] for n in NV[sd]]);B={}
            for J,d,X,s,r in LI:
                D=np.linalg.norm(P[J][:,None]-GG[:21],axis=2);k=np.unravel_index(D.argmin(),D.shape)[1];A=P[J][np.argsort(-D[:,k])[:6]].mean(0);B.setdefault(k,[]).append((A,r))
            V=[];FF=[];N=0;rm=1.25*np.median([x[4] for x in LI])
            for k,fi in B.items():
                n=NV[sd][k];fi.sort(key=lambda q:-q[0][1]);m=len(fi)
                for j,(A,r) in enumerate(fi):
                    r=min(r,rm)
                    w=(.42 if j%2 else .8)*(1 if fel=='anteriores' else -1);u=(1-2*(j+.5)/m)*.95*np.sqrt(1-w*w);st=np.linspace(0,1,7);T_=loc(n,u,w,st);T_=np.r_[T_,[n['G']+(T_[-1]-n['X'][-1])*.55]]
                    yA,tA,rA=[float(q[0]) for q in K.spre(A[None])];rA=max(rA,float(K.cit(C,np.array([yA]),np.array([tA]))[0])-.4);A=K.din(np.array([yA]),np.array([tA]),np.array([rA]))[0];yB,tB,rB=[float(q[0]) for q in K.spre(T_[:1])];t=np.linspace(0,1,max(6,int(np.linalg.norm(T_[0]-A)/3)+4));y=yA+(yB-yA)*t;th=tA+(tB-tA)*S3(t)*.6+(tB-tA)*t*.4;rc=K.cit(C,y,th)+r+.05;rw=K.cit(R,y,th)-r-.2;rc=np.minimum(rc,rw);ro=t**1.4;q=rc+(rw-rc)*ro;b=S3(t/.18);q=(rA)*(1-b)+q*b;I_=K.din(y,th,q);I_[0]=A
                    X=lin_(np.r_[I_[:-1],T_[1:]],max(9,int((np.linalg.norm(T_[0]-A)+np.linalg.norm(n['G']-n['M']))/2.6)+7));y,t,ra=K.spre(X);o_=K.din(y,t,np.minimum(ra,K.cit(R,y,t)-r-.2));m_=(y>n['y']+.1*n['ay'])&(np.arange(len(X))>1);X[m_]=o_[m_]
                    if iese(X,r,n)>.1: X=aseaza(X,r,[n])
                    v,f=tub(X,r,r,6);V.append(v);FF.append(f+N);N+=len(v)
            if fel=='anteriores': # C1: de pe fata anterioara a maduvei, prin dura, pana la ramura ventrala C1 a plexului cervical
                P_=np.asarray(ia_('plexus-cervicalis-rami-ventrales-'+sd)[0],float)*[sg,1,1];P_=P_[P_[:,1]>1540];E_=P_[P_[:,0]<P_[:,0].min()+1.1].mean(0);d_=P_[(P_[:,0]>E_[0]+1.2)&(P_[:,0]<E_[0]+2.8)].mean(0)-E_;d_/=np.linalg.norm(d_);E_=E_+d_*1.2;tA=np.median([K.spre(q[0][None])[1][0] for q in B[0]]);yy=np.linspace(1555.6,1550.6,5)
                for j,h in enumerate(yy):
                    o_=np.array([0,.32*np.cos(j*2.5),.32*np.sin(j*2.5)]);A=K.din(np.array([h]),np.array([tA+.05*(-1)**j]),K.cit(C,np.array([h]),np.array([tA]))-.35)[0];t=np.linspace(0,1,12);y1,t1,r1=[float(q[0]) for q in K.spre((E_+o_)[None])];th=tA+(t1-tA)*(.5*t+.5*S3(t));y=h+(y1-h)*S3(t)*.6+(y1-h)*t*.4;rc=K.cit(C,y,th)+.4;q=rc+(r1-rc)*t**1.5;b=S3(t/.2);q=float(K.cit(C,np.array([h]),np.array([tA]))[0]-.35)*(1-b)+q*b
                    X=lin_(K.din(y,th,q),12);v,f=tub(X,np.interp(np.linspace(0,1,len(X)),[0,.3,1],[.16,.24,.3]),np.interp(np.linspace(0,1,len(X)),[0,.3,1],[.16,.24,.3]),7);V.append(v);FF.append(f+N);N+=len(v)
            V=np.concatenate(V)*[sg,1,1];FF=np.concatenate(FF);out[i]=(V,FF if sg>0 else FF[:,::-1])
    # coada de cal: firele raman inauntrul sacului pana la gura tecii lor
    dep={}
    ry=[];rt=[];rr=[]
    for J,d,s,q,Z,r,sg,k in par: # cat ies firele din perete, pe unghi si inaltime (inainte de iesirea lor)
        n=NV['s' if sg>0 else 'd'][k];y,t,ra=K.spre(Z[q]);m=y>n['y']+4;ry+=list(y[m]);rt+=list(t[m]);rr+=list((ra[m]+r+.3)/K.cit(R,y[m],t[m]))
    ry,rt,rr=map(np.array,(ry,rt,rr));FX=np.ones_like(R)
    for i,h in enumerate(Y):
        m=np.abs(ry-h)<5
        if m.any(): dt=np.abs((rt[m][:,None]-TH+np.pi)%(2*np.pi)-np.pi);FX[i]=np.where(dt<.35,rr[m][:,None],0).max(0).clip(1)
    FX=per(gf(FX,2.5,axis=0,mode='nearest'),lambda q:gf(q,4,axis=1))
    for kk in range(21,28):
        for sg in(1,-1):
            L=[p for p in par if p[7]==kk and p[6]==sg];n=NV['s' if sg>0 else 'd'][kk];L.sort(key=lambda p:-p[4][p[3][0]][2]) # din fata spre spate
            for j,(J,d,s,q,Z,r,_,k) in enumerate(L):
                m=len(L);an=np.pi*(j+.5)/m+np.pi*(j%2);w=np.cos(np.pi*(j+.5)/m)*.62 if m>1 else 0;u=(.45 if j%2 else -.45) if m>1 else 0;y,t,ra=K.spre(Z[q]);e=ra-K.cit(R,y,t);i0=np.flatnonzero(e<0);ic=int(i0[-1]) if len(i0) else 0;yc=y[ic];T0=loc(n,u,w,np.zeros(1));yB,tB,rB=[float(x[0]) for x in K.spre(T0)]
                ca=y[:ic+1];tau=np.clip((ca[0]-ca)/(ca[0]-yc),0,1);yn=ca+(yB-yc)*S3(tau)*tau;wt=S3((n['y']+28-yn)/28);rn=ra[:ic+1]/K.cit(FX,ca,t[:ic+1]);rn=np.minimum(rn,K.cit(R,yn,t[:ic+1])-r-.12);tn=t[:ic+1]+((tB-t[:ic+1]+np.pi)%(2*np.pi)-np.pi)*wt;z_=S3((n['y']+9-yn)/9);rn=rn+(rB-rn)*z_;rn=np.where(yn>yB+1.2,np.minimum(rn,K.cit(R,yn,tn)-r-.12),rn);H=np.zeros((len(q),3));H[:ic+1]=K.din(yn,tn,rn)
                rest=len(q)-ic-1
                if rest>0:
                    sl=np.r_[0,np.cumsum(np.linalg.norm(np.diff(Z[q[ic:]],axis=0),axis=1))];sl/=sl[-1];LE=np.linalg.norm(np.diff(n['X'],axis=0),axis=1).sum();fr=LE/(LE+2.);X_=loc(n,u,w,np.clip(sl[1:]/fr,0,1));g=np.clip((sl[1:]-fr)/(1-fr),0,1)[:,None];H[ic+1:]=X_*(1-g)+Z[q[-1]]*g
                D=(H-Z[q])*[sg,1,1];dep.setdefault(id(J),(J,d,s,np.zeros((len(s),3)))) [3][q]=D
    cai=[];noi={};V=[];FF=[];N=0;fol={id(J) for J,*_ in par} # firele se refac ca tuburi netede pe traseul nou
    for J,d,X,st,r in LC:
        Z=X.copy();sg=1 if np.median(X[:,0])>0 else -1
        if id(J) in dep:
            D=dep[id(J)][3];Z=X+np.c_[[gf(D[:,a],.8,mode='nearest') for a in range(3)]].T
            for J_,d_,s_,q,Z0,r_,_,k in par:
                if J_ is not J: continue
                n=NV['s' if sg>0 else 'd'][k];w=Z[q]*[sg,1,1];y,t,ra=K.spre(w);ie=np.flatnonzero(y<n['y']+.1*n['ay']);ie=int(ie[0]) if len(ie) else len(q);m=np.arange(len(q))<ie;o_=K.din(y,t,np.minimum(ra,K.cit(R,y,t)-r-.2));w[m]=o_[m];Z[q]=w*[sg,1,1]
        X_=lin_(Z,max(4,int(np.linalg.norm(np.diff(Z,axis=0),axis=1).sum()/2.4)))
        if id(J) in dep:
            k=next(p[7] for p in par if p[0] is J);n=NV['s' if sg>0 else 'd'][k];w=X_*[sg,1,1];y,t,ra=K.spre(w);rw=K.cit(R,y,t);m=(y>n['y']+.1*n['ay'])&(ra<rw+1.5);cm=K.cit(C,y,t);cap=np.minimum(np.arange(len(w)),np.arange(len(w))[::-1]) if max(w[0][1],w[-1][1])-min(w[0][1],w[-1][1])<30 else np.arange(len(w));jos_=np.where(cm>0,cm+np.where(cap<1,-.4,r+.05),0);o_=K.din(y,t,np.minimum(np.maximum(ra,jos_),rw-r-.15));w[m]=o_[m];X_=w*[sg,1,1]
        elif Z[:,1].max()>1000: # filum terminale: ramane in sac si iese prin varful lui
            y=X_[:,1];X_[:,2]+=(K.zc(y)-X_[:,2])*np.where(y>938,S3((968-y)/22),S3((y-918)/20))*(y>918)*(y<968);y,t,ra=K.spre(X_);X_=np.where((y>942)[:,None],K.din(y,t,np.minimum(ra,np.maximum(K.cit(R,y,t)-r-.15,0))),X_)
        if id(J) in dep and k>23: # S1-S4: iesirea prin perete, fara cot
            g=S3(1.8-np.linalg.norm(X_*[sg,1,1]-n['M'],axis=1)/12)[:,None]
            for _ in range(14): X_[1:-1]+=(.5*g[1:-1])*((X_[:-2]+X_[2:])/2-X_[1:-1])
            for a_ in (X_,X_[::-1]): # firul trece prin sac si iese la ganglionul lui; cel care se intoarce are doua capete
                w=a_*[sg,1,1];e=np.linalg.norm(w-n['G'],axis=1).argmin();w=w[:e+1];y,t,ra=K.spre(w);i0=np.flatnonzero(ra<K.cit(R,y,t))
                if len(i0) and len(w)-i0[-1]>3 and w[0][1]>n['y']+15: w=w[i0[-1]:];c=np.r_[0,np.cumsum(np.linalg.norm(np.diff(w,axis=0),axis=1))];noi.setdefault((sg,k),[]).append(np.array([np.interp(np.linspace(0,c[-1],24),c,w[:,q_]) for q_ in range(3)]).T);break
        cai.append((J,X_,r,sg))
    # la S4, teaca sta putin mai in spate in canalul sacrat (y 900-920), ca radacina S5 sa incapa intre ea si corpul vertebrei
    for (sg,k),q in noi.items(): n=NV['s' if sg>0 else 'd'][k];Xv=n['X'];X=np.mean(q,0);c=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))];w=S3((c-7)/9)[:,None];X=X*(1-w)+w*Xv[np.linalg.norm(X[:,None]-Xv,axis=2).argmin(1)];n['X'],n['E'],n['y'],n['a']=axa(X,n['G']);n['X'][:,2]-=1.9*np.exp(-.5*((n['X'][:,1]-909.5)/5.5)**2)*S3((n['X'][:,1]-897)/6)*(k==27);n['M']=n['X'][0];ad=os_(teaca(n)[0]).max() if os_ else 0;print('teaca refacuta pe fire','s' if sg>0 else 'd',k,len(q),'fire; in os %.1f'%ad)
    i_=next(i for i,(J,X_,r,sg) in enumerate(cai) if id(J) not in dep and X_[:,1].max()>1000);J,fi,r_f,_=cai[i_];fi=fi[np.argsort(-fi[:,1])];k=(fi[:,1]>943)|(fi[:,1]<906);fi[:,2]=pc_(fi[k,1][::-1],fi[k,2][::-1])(fi[:,1]);fi=np.r_[[[0,1106.6,K.zc(1106.6)]],fi[fi[:,1]<1099]];cai[i_]=(J,lin_(fi,int(np.ptp(fi[:,1])/2.)),r_f,1);nou=[] # filum terminale pleaca din varful conului
    for J,X_,r,sg in cai:
        if X_[:,1].max()<1000:
            X_=X_[np.argsort(-X_[:,1])]
            if abs(X_[0][0])>5: continue # bucata de la S1, dincolo de ganglion: este ramura anterioara, adica radacina sciaticului
            q=fi[(fi[:,1]>X_[0][1]+9)&(fi[:,1]<1088)]+[sg*(r+.55),0,.25];h=np.array([1108.6,1104.,1098.]);z0=K.zc(h);X_=lin_(np.r_[np.c_[sg*np.array([.3,.75,1.05]),h,z0+[0,.05,.15]],q[::6],X_],int((1108.6-X_[-1][1])/2.4)) # radacina S5 incepea in sablon sub sac: urca pe langa filum pana la conul medular
            w=X_*[sg,1,1];y,t,ra=K.spre(w);m=(y>942)&(y<1098);w[m]=K.din(y,t,np.minimum(ra,np.maximum(K.cit(R,y,t)-r-.15,0)))[m]
            n=NV['s' if sg>0 else 'd'][27];o=np.argsort(n['X'][:,1]);u_=S3((w[:,1]-901)/6)*S3((943-w[:,1])/5) # sub sac trece prin fata tecii S4, nu prin ea
            for it in range(12):
                zf=np.interp(w[:,1],n['X'][o,1],n['X'][o,2])+n['b']*1.25+r+.2;w[:,2]+=np.maximum(zf-w[:,2],0)*u_;w[1:-1]+=.3*((w[:-2]+w[2:])/2-w[1:-1])
            X_=w*[sg,1,1]
        nou.append((J,X_,r,sg))
    cai=nou
    for J,X_,r,sg in cai:
        ns=[NV['s' if sg>0 else 'd'][p[7]] for p in par if p[0] is J]
        if ns:
            w=X_*[sg,1,1];y,t,ra=K.spre(w);c=K.cit(C,y,t)
            for a_ in (0,-1): # capatul de pe maduva intra lin in ea
                if c[a_]>0 and abs(ra[a_]-c[a_])<1.2: w[a_]=K.din(y[[a_]],t[[a_]],np.maximum(c[[a_]]-.32,.5*c[[a_]]))[0]
            w=aseaza(w,r,ns);w[:,0]=np.where(w[:,1]>1080,np.maximum(w[:,0],np.interp(w[:,1],[1100,1112],[r+.35,.22])),w[:,0]);X_=w*[sg,1,1];rr=raze_fir(w,r) # firele stangi raman in stanga
        else: rr=r*np.clip(.3+(X_[0][1]-X_[:,1])/8,0,1) # S5 si filum pornesc subtiri de pe varful conului
        T_=np.diff(X_,axis=0);T_/=np.linalg.norm(T_,axis=1)[:,None];u=np.degrees(np.arccos(np.clip((T_[1:]*T_[:-1]).sum(1),-1,1)));q=u.argmax()
        if u[q]>32: print('cot in coada de cal %.0f grade'%u[q],X_[q+1].round(0),'nivel',[n['k'] for n in ns])
        bu=[slice(0,len(X_))] # firul se opreste in ganglion; ce trecea de el (in sablon, pana la 25 mm lateral) este deja ramura anterioara a nervului spinal
        if ns:
            dg=np.linalg.norm(X_*[sg,1,1]-ns[0]['G'],axis=1);h=np.linalg.norm(X_-X_[0],axis=1).argmax() if X_[-1][1]>1080 else len(X_)-1;e=dg[:h+1].argmin();bu=[slice(0,e+1)] if dg[e]<3 else bu
            if h<len(X_)-1 and dg[e]<3: bu.append(slice(h+dg[h:].argmin(),len(X_)))
        for q in bu:
            if len(X_[q])>2: v,f=tub(X_[q],rr[q] if np.ndim(rr) else rr,rr[q] if np.ndim(rr) else rr,7);V.append(v);FF.append(f+N);N+=len(v)
    out['cauda-equina']=(np.concatenate(V),np.concatenate(FF))
    # ligamentul dintat: foita dintre radacinile anterioare si cele posterioare, cu 21 de dinti prinsi de dura intre doua teci vecine (primul la marginea gaurii occipitale, in spatele arterei vertebrale; al doilea intre C1 si C2; ultimul intre T12 si L1); foita se opreste la conul medular
    for sd,sg in(('s',1),('d',-1)):
        L=NV[sd][:20];gu=np.r_[1552.7,[n['y'] for n in L]];ga=np.r_[0,[n['a'] for n in L]];dy=np.r_[1554.5,(gu[:-1]+gu[1:])/2];da=np.r_[-.24,(ga[:-1]+ga[1:])/2];h=np.r_[4.5,np.minimum(.46*-np.diff(gu),9.)]
        y=np.unique(np.r_[np.arange(max(dy[-1]-11,1107.),1558.5,1.),dy]);k=np.abs(y[:,None]-dy).argmin(1);w=np.clip(1-np.abs(y-dy[k])/h[k],0,1)**2.;te=[];o=np.argsort(dy)
        for q in y: x=K.cit(C,np.full(41,q),np.linspace(-.7,.7,41))*np.cos(np.linspace(-.7,.7,41));te.append(np.linspace(-.7,.7,41)[x.argmax()])
        te=gf(np.array(te),6.);tw=np.interp(y,dy[o],da[o]);co=np.clip(np.minimum((y-y[0])/9,(y[-1]-y)/3),.05,1);ro=np.linspace(0,1,6);V=[]
        for q in ro: rc=K.cit(C,y,te)-.15;lib=K.cit(R,y,tw)-.14-rc;bz=np.minimum(.95,.5*lib)*co;p=q*(bz+(lib-bz)*w);t=te+(tw-te)*S3(p/(K.cit(R,y,tw)-rc));V.append(K.din(y,t,rc+p))
        M=np.array(V);no=np.cross(np.gradient(M,axis=0),np.gradient(M,axis=1));no/=np.linalg.norm(no,axis=2,keepdims=True).clip(1e-9);no=gf(no,2.,axis=1,mode='nearest');no/=np.linalg.norm(no,axis=2,keepdims=True).clip(1e-9);no*=np.sign(np.median(no[:,:,2]));V=[M[a]+fa*.13*(1-.5*q)*no[a] for fa in(1,-1) for a,q in enumerate(ro)] # grosimea se da perpendicular pe foita
        n=len(y);m=len(ro);V=np.concatenate(V);i=np.arange(n-1);G=[]
        for q in range(m-1): a_=i+q*n;G+=[np.c_[a_,a_+1,a_+n+1],np.c_[a_,a_+n+1,a_+n]];b_=a_+m*n;G+=[np.c_[b_,b_+n+1,b_+1],np.c_[b_,b_+n,b_+n+1]]
        a_=i+(m-1)*n;b_=a_+m*n;G+=[np.c_[a_,a_+1,b_+1],np.c_[a_,b_+1,b_]];a_=i;b_=a_+m*n;G+=[np.c_[a_,b_+1,a_+1],np.c_[a_,b_,b_+1]]
        for e in(0,n-1): a_=np.arange(m-1)*n+e;b_=a_+m*n;x=[np.c_[a_,a_+n,b_+n],np.c_[a_,b_+n,b_]];G+=x if e==0 else [q[:,::-1] for q in x]
        G=np.concatenate(G);out['ligamentum-denticulatum-'+sd]=(V*[sg,1,1],G if sg<0 else G[:,::-1])
    # radacina spinala a accesorului (XI): urca de la C5 pe langa maduva, intre ligamentul dintat si radicelele posterioare, trece prin gaura occipitala prin spatele arterei vertebrale (in sablon incepea la C2 si trecea in fata ligamentului)
    for sd,sg in(('s',1),('d',-1)):
        i='nervus-accessorius-xi-'+sd;P,F_=curata(*ia_(i));P=P*[sg,1,1];pl=[];Vm=[]
        for J,d,X,s,r in linii(P,F_):
            if not(X[:,1].min()<1561 and X[:,1].min()>1535 and X[:,1].max()<1573.5 and np.abs(X[:,0]).max()<18): pl.append(J)
        J=np.sort(np.concatenate(pl));nou=np.full(len(P),-1);nou[J]=np.arange(len(J));F1=nou[F_[(nou[F_]>=0).all(1)]][:,::sg];V=[P[J]];FF=[F1];N=len(J)
        oc=lambda X:X+np.minimum(1.15*np.exp(-.5*(((X-[13.3,1572.8,-25.])/[3.6,4.5,5.])**2).sum(1)),1)[:,None]*[0,0,-3.75] # ca radacina craniana (ocol_xi in grosimi.py)
        h=np.arange(1489.,1547,3.);an_=np.full(len(h),-.34);X=K.din(h,an_,K.cit(C,h,an_)+.62*S3((h-1486)/9)+.1);X=np.r_[X,[[8.6,1551.5,-31.7],[9.9,1557.,-31.7],[11.4,1563.,-31.],[13.4,1567.2,-29.7],[15.4,1569.7,-27.8],[16.4,1570.9,-25.3],[17.3,1571.,-23.55],[18.7,1570.6,-22.85]]]
        X=oc(lin_(X,60));r=np.interp(X[:,1],[1489,1500,1530,1550],[.16,.27,.38,.43])*np.clip(.55+np.arange(len(X))[::-1]*.09,0,1);v,f=tub(X,r,r,9);V.append(v);FF.append(f+N);N+=len(v)
        for h in (1496,1503,1510,1517,1524.5,1532,1539,1545,1550.5,1555): # radicelele C5-C1, de pe fata laterala a maduvei
            k=np.abs(X[:,1]-(h+3.4)).argmin();E=X[k];a=np.array([-.52]);A=K.din(np.array([h]),a,K.cit(C,np.array([h]),a)-.3)[0];Z=np.array([A,A*.45+E*.55+[.12,-.5,0],E]);Z=lin_(Z,7);v,f=tub(Z,np.linspace(.14,.2,7),np.linspace(.14,.2,7),6);V.append(v);FF.append(f+N);N+=len(v)
        V=np.concatenate(V)*[sg,1,1];FF=np.concatenate(FF);out[i]=(V,FF if sg>0 else FF[:,::-1])
    # artera spinala anterioara: ramane pe fata maduvei (in umflatura lombara, trunchiul din sablon intra in ea)
    i='arteria-spinalis-anterior-truncus-longitudinalis';v,f=ia_(i);v=np.asarray(v,float);h=np.arange(v[:,1].min(),1180.,1.);z=np.array([v[np.abs(v[:,1]-q)<2.5][:,2].mean() if (np.abs(v[:,1]-q)<2.5).any() else np.nan for q in h]);o=np.isfinite(z);z=np.interp(h,h[o],z[o]);c=K.cit(C,h,np.full(len(h),np.pi/2));dz=np.where(c>0,np.maximum(K.zc(h)+c+.05-z,0),0);dz=gf(np.maximum(dz,gf(dz,2.,mode='nearest')),1.2,mode='nearest')*S3((1178-h)/10);v=v.copy();v[:,2]+=np.interp(v[:,1],h,dz,right=0);out[i]=(v,np.asarray(f,np.int64));print('spinala anterioara, mutata in fata cel mult %.1f'%dz.max())
    # sacul: perete + teci
    yy=np.r_[np.array([938.03,938.15,938.4,938.8,939.4,940.1]),np.arange(Y[0],978,1.3),np.arange(978,1531,3.5),np.linspace(1532,Y[-1],19)];n=44;an=np.arange(n)*2*np.pi/n-np.pi;V=[]
    for h in yy:
        r=K.cit(R,np.full(n,max(h,Y[0])),an)*(1 if h>=Y[0] else capat(h)/capat(Y[0]))
        if h>1541: # sus, inelele se inclina treptat dupa planul gaurii occipitale
            y_=np.full(n,h)
            for _ in range(6): y_=h+(gaura(K.din(y_,an,K.cit(R,y_,an))[:,2])-Y[-1])*S3((h-1541)/(Y[-1]-1541))
            V.append(K.din(y_,an,K.cit(R,y_,an)));continue
        V.append(K.din(np.full(n,h),an,r))
    V=np.concatenate(V);m=len(yy);i=np.arange(m-1)[:,None]*n;j=np.arange(n)[None];q=(j+1)%n;F_=np.r_[np.stack([i+j,i+n+q,i+q],-1).reshape(-1,3),np.stack([i+j,i+n+j,i+n+q],-1).reshape(-1,3)];V=np.r_[V,[[0,yy[0]-.03,K.zc(yy[0])]]];F_=np.r_[F_,np.c_[np.full(n,len(V)-1),j[0],q[0]]];A=[V];B=[F_];N=len(V);nr=[normale(V,F_)]
    for sd in 'sd':
        Pg,Fg=out.get('ganglia-spinalia-'+sd) or ia_('ganglia-spinalia-'+sd);tg=KD(Pg);ng=normale(Pg,Fg)
        for x in NV[sd]:
            v,f=teaca(x);m_=20 if x['k']>20 else 16
            for _ in range(3): # gura tecii se inchide pe ganglion
                q=v[-m_:];j=tg.query(q)[1];e=-ng[j]*np.maximum(((q-Pg[j])*ng[j]).sum(1)+.05,0)[:,None];v[-m_:]+=e;v[-2*m_:-m_]+=.45*e
            A.append(v);B.append(f+N);N+=len(v)
    out['dura-mater-spinalis']=(np.concatenate(A),np.concatenate(B));return out,dict(K=K,R=R,R0=R0,C=C,NV=NV)
