# Sacul dural, tecile radacinilor si traseul radacinilor prin ele (a optsprezecea verificare). Chemat de grosimi.py dupa umflatura lombara.
#   Peretele sacului ramane cel de dinainte (Z-Anatomy, prelungit pana la S2 in rep_zx_maduva.py), fara cutele din fata si fara ingustarea de la conul medular.
#   Radicelele pleaca de pe maduva din acelasi loc, coboara prin spatiul subarahnoidian si ies toate prin teaca de la nivelul lor, pana la ganglion.
import numpy as np
from scipy.ndimage import gaussian_filter1d as gf,median_filter,grey_closing
from scipy.sparse.csgraph import connected_components as cc
from raze_nervi import sudat,normale,vecini
from umflatura import polar,TH
NT=len(TH)-1
def curata(v,f): P,j=sudat(np.asarray(v,float));F=j[np.asarray(f,np.int64)];F=F[(F[:,0]!=F[:,1])&(F[:,1]!=F[:,2])&(F[:,0]!=F[:,2])];return P,F
def sectiune(P,F,h): # segmentele [n,2,(x,z)] in care planul orizontal y=h taie forma
    d=P[F][:,:,1]-h;S=[]
    for i,j in((0,1),(1,2),(2,0)): m=d[:,i]*d[:,j]<0;w=np.where(m,d[:,i]/(d[:,i]-d[:,j]+1e-12),np.nan)[:,None];a,b=P[F[:,i]][:,[0,2]],P[F[:,j]][:,[0,2]];S.append(a+w*(b-a))
    S=np.stack(S,1);m=np.isfinite(S[:,:,0]).sum(1)==2;S=S[m];return S[np.isfinite(S[:,:,0])].reshape(-1,2,2)
class Cil: # coordonate cilindrice in jurul axei sacului: inaltime y, unghi (0 = lateral stanga, pi/2 = in fata), raza
    def __init__(s,Y,zm): s.Y,s.z=Y,zm
    def zc(s,y): return np.interp(y,s.Y,s.z)
    def spre(s,p): d=p[:,2]-s.zc(p[:,1]);return p[:,1],np.arctan2(d,p[:,0]),np.hypot(p[:,0],d)
    def din(s,y,t,r): return np.c_[r*np.cos(t),y,s.zc(y)+r*np.sin(t)]
    def cit(s,T,y,t):
        i=np.clip(np.interp(y,s.Y,np.arange(len(s.Y))),0,len(s.Y)-1.001);t=(t+np.pi)%(2*np.pi)-np.pi;j=np.interp(t,TH,np.arange(NT+1)).clip(0,NT-.001);a,b=i.astype(int),j.astype(int);u,w=i-a,j-b
        return (T[a,b]*(1-w)+T[a,b+1]*w)*(1-u)+(T[a+1,b]*(1-w)+T[a+1,b+1]*w)*u
def tabele(dura,cord):
    P,F=curata(*dura);l=cc(vecini(P,F),False)[1];q=np.bincount(l).argmax();F=F[l[F[:,0]]==q];Y=np.arange(941.,P[l==q][:,1].max()-.3,3.);S=[sectiune(P,F,h) for h in Y];z=[]
    for s in S: m=np.abs(s[:,:,0]).min(1)<3;a=s[m][:,:,1];z.append((a.min()+a.max())/2)
    z=gf(median_filter(np.array(z),7,mode='nearest'),1.5,mode='nearest');K=Cil(Y,z);R=np.array([polar(s[:,:,0],s[:,:,1]-c,False) for s,c in zip(S,z)])
    P,F=curata(*cord);C=np.zeros_like(R)
    for i,h in enumerate(Y):
        s=sectiune(P,F,h)
        if len(s)>5: C[i]=polar(s[:,:,0],s[:,:,1]-z[i],True)
    return K,R,C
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
    K,R0,C=tabele(ia_('dura-mater-spinalis'),(np.concatenate(V),np.concatenate(F)));Y=K.Y
    # peretele: fara urmele tecilor vechi, fara cute, fara ingustarea de la con
    per=lambda T,fn:(lambda q:np.c_[q[:,20:20+NT],q[:,20]])(fn(np.c_[T[:,NT-20:NT],T[:,:NT],T[:,:21]]))
    R=median_filter(R0,(9,1),mode='nearest');R=.5*(R+R[:,(NT//2-np.arange(NT+1))%NT]);R=per(R,lambda q:grey_closing(q,(1,13)));jos=Y<1165;Q=grey_closing(R,(15,1),mode='nearest');R=np.where(jos[:,None],np.maximum(R,Q),R);R=per(gf(R,1.3,axis=0,mode='nearest'),lambda q:gf(q,1.6,axis=1))
    b=S3((Y-958)/24)[:,None];R=R0*(1-b)+R*b;C=per(C,lambda q:gf(grey_closing(q,(1,21)),1.2,axis=1));R=np.maximum(R,np.where(C>0,C+1.,0))
    va=np.concatenate([np.asarray(ia_(i)[0],float) for i in ('arteria-spinalis-anterior-truncus-longitudinalis','arteria-spinalis-posterior-s','arteria-spinalis-posterior-d')]);va=va[(va[:,1]>Y[0])&(va[:,1]<Y[-1]-8)] # arterele spinale raman in sac: peretele se ridica lin peste ele
    y,t,r=K.spre(va);e=r+.3-K.cit(R,y,t);m=e>0;U=np.zeros_like(R)
    for h,a,x in zip(y[m],t[m],e[m]): dt=np.abs((TH-a+np.pi)%(2*np.pi)-np.pi);U=np.maximum(U,x*S3(1.6-np.abs(Y-h)/12)[:,None]*S3(1.5-dt/.5)[None])
    R=R+U
    out={};teci=[]
    def teaca(n): # de pe perete pana pe ganglion, larga la gura si apoi stransa pe radacina
        X=n['X'];s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))];s2=np.array([0,.35,.8,1.4,2.2]);s2=s2[s2<s[-1]-.5];s2=np.r_[s2[:-1],np.linspace(s2[-1],s[-1],max(2,int((s[-1]-s2[-1])/1.6)+2))]
        X=np.c_[[np.interp(s2,s,X[:,q]) for q in range(3)]].T;b=n['b'];p=np.exp(-s2/1.5);cap=S3((s2-s2[-1]+3)/3);ru=b+(n['ay']-b)*p+(min(1.5,b+.2)-b)*cap;rw=b*.95+(n['az']-b)*p+(min(1.48,b+.2)-b*.95)*cap;m=16;v,f=tub(X,ru,rw,m,False)
        q=v[:m];y,t,r=K.spre(q);v[:m]=K.din(y,t,K.cit(R,y,t)+.01)
        for w,o in((1,.62),(2,.3)): # primele inele nu intra sub perete
            q=v[w*m:(w+1)*m];y,t,r=K.spre(q);v[w*m:(w+1)*m]=K.din(y,t,np.maximum(r,K.cit(R,y,t)+.12*w))
        return v*[n['sg'],1,1],f if n['sg']>0 else f[:,::-1]
    # nivelurile
    GA={}
    for sd in 'sd': P,F_=curata(*ia_('ganglia-spinalia-'+sd));l=cc(vecini(P,F_),False)[1];G=np.array([P[l==t].mean(0) for t in range(l.max()+1)]);GA[sd]=G[np.argsort(-G[:,1])]
    P,F_=curata(*ia_('cauda-equina'));LC=linii(P,F_);par=[];fas={} # firele cozii de cal: fiecare de la maduva pana la ganglionul lui
    for J,d,X,s,r in LC:
        sg=1 if np.median(X[:,0])>0 else -1
        if X[:,1].max()<1000: continue
        GG=GA['s' if sg>0 else 'd'][21:28]*[sg,1,1];Z=X*[sg,1,1];far=np.linalg.norm(Z-Z[0],axis=1).argmax();dbl=Z[-1][1]>1080
        for a,b,inv in ((0,far+1,False),(far,len(Z),True)) if dbl else ((0,len(Z),False),):
            q=np.arange(a,b);D=np.linalg.norm(Z[q][:,None]-GG,axis=2);iG,k=np.unravel_index(D.argmin(),D.shape)
            if D.min()>3.5: continue # filum terminale
            q=q[iG:][::-1] if inv else q[:iG+1];par.append([J,d,s,q,Z,r,sg,k+21])
            y,t,ra=K.spre(Z[q]);i0=np.flatnonzero(ra<K.cit(R,y,t));w=Z[q[int(i0[-1]) if len(i0) else 0:]];c=np.r_[0,np.cumsum(np.linalg.norm(np.diff(w,axis=0),axis=1))];fas.setdefault((sg,k+21),[]).append(np.array([np.interp(np.linspace(0,c[-1],24),c,w[:,e]) for e in range(3)]).T)
    NV={};elg=lambda d:1/np.sqrt((d[0]/2.75)**2+(d[1]/1.95)**2+(d[2]/1.8)**2)
    def nivel(k,g,sg,grade,b):
        g_=g*[sg,1,1];dim=dict(b=b,ay=2.7 if k<8 else 2.1 if k<19 else 1.8 if k<25 else 1.5,az=2. if k<8 else 1.8 if k<19 else 1.6 if k<25 else 1.4)
        if k<21: # C1-L1: gura tecii putin deasupra ganglionului
            med=abs(g[0])-2.7;y=g[1]
            for _ in range(8): a=float(np.clip(np.arctan2(g[2]-K.zc(y),abs(g[0])),-.6,.6));rw=K.cit(R,np.array([y]),np.array([a]))[0];y=g[1]+max(med-rw*np.cos(a),.8)*np.tan(np.radians(grade))
            M=np.array([rw*np.cos(a),y,K.zc(y)+rw*np.sin(a)]);d=M-g_;d/=np.linalg.norm(d);E=g_+d*elg(d)*.62;af=np.array([np.cos(a),-.35,np.sin(a)]);h=np.linalg.norm(E-M);t=np.linspace(0,1,max(8,int(h/.9)))[:,None];X=(1-t)**3*M+3*(1-t)**2*t*(M+af*h*.38)+3*(1-t)*t*t*(E+d*h*.25)+t**3*E
        else: # L2-S3: teaca urmeaza manunchiul de fire, asa cum trece prin canal si prin gaura intervertebrala
            X=np.mean(fas[(sg,k)],0);X=np.c_[[gf(X[:,e],1.5,mode='nearest') for e in range(3)]].T;y,t,ra=K.spre(X[:1]);X=X+(K.din(y,t,K.cit(R,y,t))-X[:1])*np.linspace(1,0,24)[:,None]**2;d=X[-6]-g_;d/=np.linalg.norm(d);E=g_+d*elg(d)*.62;m=np.linalg.norm(X-g_,axis=1)>np.linalg.norm(E-g_)+.8;X=np.r_[X[:np.flatnonzero(~m)[0]] if (~m).any() else X,[E]];X=lin_(X,max(8,int(np.linalg.norm(np.diff(X,axis=0),axis=1).sum()/.9)));M=X[0];y,a,_=[float(q[0]) for q in K.spre(X[:1])]
        return dict(k=k,G=g_,M=M,a=a,y=float(y),X=X,sg=sg,E=E,**dim)
    for sd,sg in(('s',1),('d',-1)):
        NV[sd]=[]
        for k,g in enumerate(GA[sd][:28]): # C1-C8 0-7, T1-T12 8-19, L1-L5 20-24, S1-S3 25-27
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
    # radicelele C1-L1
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
                    X=lin_(np.r_[I_[:-1],T_[1:]],max(9,int((np.linalg.norm(T_[0]-A)+np.linalg.norm(n['G']-n['M']))/2.6)+7));y,t,ra=K.spre(X);o_=K.din(y,t,np.minimum(ra,K.cit(R,y,t)-r-.2));m_=(y>n['y']+.1*n['ay'])&(np.arange(len(X))>1);X[m_]=o_[m_];v,f=tub(X,r,r,6);V.append(v);FF.append(f+N);N+=len(v)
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
    V=[];FF=[];N=0;fol={id(J) for J,*_ in par} # firele se refac ca tuburi netede pe traseul nou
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
        elif Z[:,1].max()>1000: y,t,ra=K.spre(X_);X_=np.where((y>942)[:,None],K.din(y,t,np.minimum(ra,np.maximum(K.cit(R,y,t)-r-.15,0))),X_)
        v,f=tub(X_,r,r,7);V.append(v);FF.append(f+N);N+=len(v)
    out['cauda-equina']=(np.concatenate(V),np.concatenate(FF))
    # ligamentul dintat: foita dintre radacinile anterioare si cele posterioare, cu 21 de dinti prinsi de dura intre doua teci vecine (primul deasupra lui C1, ultimul intre T12 si L1)
    for sd,sg in(('s',1),('d',-1)):
        L=NV[sd][:21];gu=np.array([n['y'] for n in L]);ga=np.array([n['a'] for n in L]);dy=np.r_[min(gu[0]+8.,Y[-1]-3),(gu[:-1]+gu[1:])/2];da=np.r_[ga[0],(ga[:-1]+ga[1:])/2];h=np.r_[6.,np.minimum(.46*-np.diff(gu),9.)]
        y=np.unique(np.r_[np.arange(dy[-1]-11,Y[-1],1.),dy]);k=np.abs(y[:,None]-dy).argmin(1);w=np.clip(1-np.abs(y-dy[k])/h[k],0,1)**2.;te=[];o=np.argsort(dy)
        for q in y: x=K.cit(C,np.full(41,q),np.linspace(-.7,.7,41))*np.cos(np.linspace(-.7,.7,41));te.append(np.linspace(-.7,.7,41)[x.argmax()])
        te=gf(np.array(te),6.);tw=np.interp(y,dy[o],da[o]);co=np.clip((y-y[0])/9,.05,1);ro=np.linspace(0,1,6);V=[]
        for q in ro: rc=K.cit(C,y,te)-.15;lib=K.cit(R,y,tw)-rc;bz=np.minimum(.95,.5*lib)*co;p=q*(bz+(lib-bz)*w);t=te+(tw-te)*S3(p/(K.cit(R,y,tw)-rc));V.append(K.din(y,t,rc+p))
        M=np.array(V);no=np.cross(np.gradient(M,axis=0),np.gradient(M,axis=1));no/=np.linalg.norm(no,axis=2,keepdims=True).clip(1e-9);no=gf(no,2.,axis=1,mode='nearest');no/=np.linalg.norm(no,axis=2,keepdims=True).clip(1e-9);no*=np.sign(np.median(no[:,:,2]));V=[M[a]+fa*.13*(1-.5*q)*no[a] for fa in(1,-1) for a,q in enumerate(ro)] # grosimea se da perpendicular pe foita
        n=len(y);m=len(ro);V=np.concatenate(V);i=np.arange(n-1);G=[]
        for q in range(m-1): a_=i+q*n;G+=[np.c_[a_,a_+1,a_+n+1],np.c_[a_,a_+n+1,a_+n]];b_=a_+m*n;G+=[np.c_[b_,b_+n+1,b_+1],np.c_[b_,b_+n,b_+n+1]]
        a_=i+(m-1)*n;b_=a_+m*n;G+=[np.c_[a_,a_+1,b_+1],np.c_[a_,b_+1,b_]];a_=i;b_=a_+m*n;G+=[np.c_[a_,b_+1,a_+1],np.c_[a_,b_,b_+1]]
        for e in(0,n-1): a_=np.arange(m-1)*n+e;b_=a_+m*n;x=[np.c_[a_,a_+n,b_+n],np.c_[a_,b_+n,b_]];G+=x if e==0 else [q[:,::-1] for q in x]
        G=np.concatenate(G);out['ligamentum-denticulatum-'+sd]=(V*[sg,1,1],G if sg<0 else G[:,::-1])
    # artera spinala anterioara: ramane pe fata maduvei (in umflatura lombara, trunchiul din sablon intra in ea)
    i='arteria-spinalis-anterior-truncus-longitudinalis';v,f=ia_(i);v=np.asarray(v,float);h=np.arange(v[:,1].min(),1180.,1.);z=np.array([v[np.abs(v[:,1]-q)<2.5][:,2].mean() if (np.abs(v[:,1]-q)<2.5).any() else np.nan for q in h]);o=np.isfinite(z);z=np.interp(h,h[o],z[o]);c=K.cit(C,h,np.full(len(h),np.pi/2));dz=np.where(c>0,np.maximum(K.zc(h)+c+.05-z,0),0);dz=gf(np.maximum(dz,gf(dz,2.,mode='nearest')),1.2,mode='nearest')*S3((1178-h)/10);v=v.copy();v[:,2]+=np.interp(v[:,1],h,dz,right=0);out[i]=(v,np.asarray(f,np.int64));print('spinala anterioara, mutata in fata cel mult %.1f'%dz.max())
    # sacul: perete + teci
    yy=np.r_[np.arange(Y[0]-2.2,Y[0],1.1),np.arange(Y[0],978,1.3),np.arange(978,Y[-1]-1,3.5),Y[-1]];n=44;an=np.arange(n)*2*np.pi/n-np.pi;V=[]
    for h in yy: r=K.cit(R,np.full(n,max(h,Y[0])),an)*(1 if h>=Y[0] else np.sqrt(max(1-((Y[0]-h)/2.5)**2,0)));V.append(K.din(np.full(n,h),an,r))
    V=np.concatenate(V);m=len(yy);i=np.arange(m-1)[:,None]*n;j=np.arange(n)[None];q=(j+1)%n;F_=np.r_[np.stack([i+j,i+n+q,i+q],-1).reshape(-1,3),np.stack([i+j,i+n+j,i+n+q],-1).reshape(-1,3)];V=np.r_[V,[[0,yy[0]-.4,K.zc(yy[0])]]];F_=np.r_[F_,np.c_[np.full(n,len(V)-1),j[0],q[0]]];A=[V];B=[F_];N=len(V);nr=[normale(V,F_)]
    for sd in 'sd':
        for x in NV[sd]: v,f=teaca(x);A.append(v);B.append(f+N);N+=len(v)
    out['dura-mater-spinalis']=(np.concatenate(A),np.concatenate(B));return out,dict(K=K,R=R,R0=R0,C=C,NV=NV)
