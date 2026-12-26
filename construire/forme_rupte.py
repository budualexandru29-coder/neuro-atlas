# Forme cu aschii, gauri sau resturi, refacute pe volum: claustrul, plexul coroid drept, discul C6-C7, muschii ridicator si drept superior, sclera, ramurile striate -> out/rep_zzz_forme.pkl
import sys;sys.path.insert(0,'/home/user/w/scripts');_a=sys.argv[1:]
import os;os.environ['ATLAS']='/home/user/w/ex/atlas4/'
from common import *
from citire import S,ia
from rep_n import umple,taubin,simp,marching_cubes
from scipy.ndimage import gaussian_filter as gf,label,map_coordinates,binary_fill_holes
import scipy.sparse as sp
import edt as edt_
un=lambda v:v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9);R={}
if os.path.exists(W+'out/rep_zzz_forme.pkl'): R=pickle.load(open(W+'out/rep_zzz_forme.pkl','rb'))
DOAR=_a;da=lambda n:not DOAR or n in DOAR
def st(i): return next(s for s in S if s['id']==i)
def vol(i,h,pad=3.,mm=True):
    P,f=ia(st(i))[:2];p=np.asarray(P,float);p=ap(Ti,p) if mm else p;o=p.min(0)-pad;n=np.ceil((p.max(0)+pad-o)/h).astype(int)+1;return umple(p,f,o,n,h),o,p,f
def plasa(m,o,h,sg,tri,tau=5,th=None,mm=True,prag=.05):
    m=np.pad(m,3);g=gf(m.astype(np.float32),sg);n_=int(m.sum());th=th or float(np.clip(np.partition(g.ravel(),-n_)[-n_],.3,.5));v,t,_,_=marching_cubes(g,th);c=sp.csgraph.connected_components(sp.coo_matrix((np.ones(len(t)*2),(np.r_[t[:,0],t[:,1]],np.r_[t[:,1],t[:,2]])),(len(v),)*2),directed=False)[1];q=np.bincount(c);t=t[q[c[t[:,0]]]>prag*q.max()]
    v=taubin(v,t,tau);q,t=simp(v,t,tri);t=np.asarray(t,np.int64);gg=gf(g,1.);nn=un(-np.stack([map_coordinates(d,q.T,order=1) for d in np.gradient(gg)],1))[:,::-1];p=(q[:,::-1]-3)*h+o
    if (np.cross(p[t[:,1]]-p[t[:,0]],p[t[:,2]]-p[t[:,0]])*nn[t[:,0]]).sum()<0: t=t[:,::-1]
    if mm:
        v=ap(T,p);nn=un(ap(T,p+nn*.1)-v)
        if np.linalg.det(T[:3,:3])<0: t=t[:,::-1]
    else: v=p
    u,i=np.unique(t,return_inverse=True);return dict(v=v[u].astype(np.float32),f=i.reshape(-1,3),n=nn[u].astype(np.float32),vol=float(m.sum()*h**3))
SI={'s':'l','d':'r'}
if da('claustru'):
    h=.2
    for sd in 'sd':
        V,o,p,f=vol('claustrum-'+sd,h);pr=V.any(2);E2=lambda m:edt_.edt(np.ascontiguousarray(m))*h
        cl=binary_fill_holes(E2(E2(~pr)<=1.2)>1.2);q=E2(~(E2(cl)>2.4))<=2.4;l,c=label(q);z=np.bincount(l.ravel());z[0]=0;q=l==z.argmax();q=gf(q.astype(np.float32),1./h)>.5
        # foaia se descrie prin pozitia si grosimea ei in fiecare punct al planului sagital, netezite; asa nu are gauri si nici margini zdrentuite
        t=V.sum(2);X=np.arange(V.shape[2]);xm=np.where(pr,(V*X).sum(2)/np.maximum(t,1),0);k=(pr&q).astype(np.float32);net=lambda u,s:gf((u*k).astype(np.float32),s/h)/np.maximum(gf(k,s/h),1e-6)
        s1,s3=gf(k,.6/h),gf(k,3./h);xs=np.where(s1>.15,net(xm,.6),net(xm,3.));ts=np.where(s1>.15,net(t,.6),net(t,3.));gol=q&~pr;de=E2(q);gr=np.maximum(ts/2,.42/h)*np.sqrt(np.clip(de/.9,0,1)) # marginea se subtiaza rotunjit
        U_=gr[...,None]-np.abs(X[None,None]-xs[...,None]);M=(U_>0)&q[...,None]
        r=plasa(M,o,h,.4/h,12000,th=.36);print('claustrum',sd,'inainte',V.sum()*h**3,'dupa',r['vol'],'gol acoperit mm2',gol.sum()*h*h,len(r['v']));r['src']='E';R[('Claustrum',SI[sd])]=r
if da('plex'):
    h=.25;sd='d';V,o,p,f=vol('plexus-choroideus-ventriculi-lateralis-'+sd,h);P,F=ia(st('ventriculus-lateralis-'+sd))[:2];U=umple(ap(Ti,np.asarray(P,float)),F,o,np.array(V.shape[::-1]),h);E=lambda m:edt_.edt(np.ascontiguousarray(m),parallel=4)*h
    dw=E(U);k,j,i=np.indices(V.shape,sparse=True);y=o[1]+j*h;z=o[2]+k*h;x=o[0]+i*h;M=V&(dw>np.where(z<2,-.1,.15))&((dw>0)|((z<2)&(edt_.edt(np.ascontiguousarray(~U),parallel=4)*h<.35)));lm=M&(dw<1.3)&(y<-46.5);print('placa',lm.sum()*h**3);M&=~lm
    # fasia lipita de peretele lateral, deasupra talamusului, tine de nucleul caudat
    xm=np.array([np.argwhere(U[:,a]&(z[:,0]>12)).mean(0)[1] if (U[:,a]&(z[:,0]>12)).any() else 1e9 for a in range(U.shape[1])])[None,:,None]*h+o[0];ls=M&(dw<1.)&(y>-27)&(y<-8)&(z>17)&(x>xm+.5);print('fasie laterala',ls.sum()*h**3);l,c=label(M&~ls,np.ones((3,3,3)));s=np.bincount(l.ravel())*h**3;s[0]=0;print('bucati',np.sort(s)[::-1][:8].round(1));M=s[l]>12
    # firul din cornul temporal ramane legat de restul plexului; aschiile desprinse se scot
    g_=gf(M.astype(np.float32),.8)>.40;l,c=label(g_,np.ones((3,3,3)));s=np.bincount(l.ravel())*h**3;s[0]=0;a0=np.argwhere(l==s.argmax())
    from scipy.spatial import cKDTree
    Tm=cKDTree(a0)
    for a in np.argsort(-s)[1:]:
        if s[a]<2: break
        q=np.argwhere(l==a);ce=q.mean(0)[::-1]*h+o
        if s[a]>25 and ce[2]<2 and ce[1]>-40:
            d,j=Tm.query(q);b=d.argmin();p0,p1=q[b],a0[j[b]];k=int(d[b]*3)+2;ln=p0+(p1-p0)*np.linspace(0,1,k)[:,None];g3=np.stack(np.meshgrid(*[np.arange(-3,4)]*3,indexing='ij'),-1).reshape(-1,3);g3=g3[(g3**2).sum(1)*h*h<=.6**2];pt=np.round(ln[:,None]+g3[None]).astype(int).reshape(-1,3);M[tuple(pt.T)]=True;print('legat',ce.round(0),'la',round(d[b]*h,1),'mm')
        else: M&=~((edt_.edt(np.ascontiguousarray(l!=a))*h<.6));print('scos',ce.round(0),round(s[a]))
    r=plasa(M,o,h,.8,40000,prag=.02);print('plex',V.sum()*h**3,r['vol'],len(r['v']));r['src']='E';R[('Plexus choroideus ventriculi lateralis','r')]=r
from scipy.sparse.csgraph import connected_components as cc
def netezit(i,la,sd,h,inch_,desch,sg,tri):
    V,o,p,f=vol(i,h,3.,False);E=lambda m:edt_.edt(np.ascontiguousarray(m),parallel=2)*h;M=V
    if inch_: M=E(E(~M)<=inch_)>inch_;M=binary_fill_holes(M)
    if desch: M=E(~(E(M)>desch))<=desch
    r=plasa(M,o,h,sg,tri,mm=False,prag=.2);print(i,round(V.sum()*h**3),'->',round(r['vol']),len(r['v']));R[(la,sd)]=r
if da('disc'): netezit('discus-intervertebralis-c6-c7','Discus intervertebralis C6-C7','m',.3,1.6,.6,1.1,6000)
def normale(P,f,it=2): # normale netede, cu varfurile de pe aceeasi pozitie puse impreuna
    u,iv=np.unique(np.round(P,2),axis=0,return_inverse=True);iv=iv.ravel();g=iv[f];c=np.cross(P[f[:,1]]-P[f[:,0]],P[f[:,2]]-P[f[:,0]]);n=np.stack([np.bincount(g.ravel(),np.repeat(c[:,a],3),len(u)) for a in range(3)],1);n=un(n);e=np.r_[g[:,[0,1]],g[:,[1,2]],g[:,[2,0]]];A=sp.csr_matrix((np.ones(len(e)*2),(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),(len(u),)*2);A.data[:]=1
    for _ in range(it): n=un(n+un(A@n))
    return n[iv].astype(np.float32)
if da('muschi'): # capatul din fata, zdrentuit, se opreste pe o linie neteda; restul suprafetei ramane neatins
    for sd in 'sd':
        for i in('levator-palpebrae-superioris','rectus-superior'):
            s=st('musculus-'+i+'-'+sd);P,f=ia(s)[:2];P=np.asarray(P,float).copy();f=np.asarray(f,np.int64);fr=P[:,2]>P[:,2].max()-(7 if i[0]=='l' else 3.);x0,x1=P[fr,0].min(),P[fr,0].max();bx=np.linspace(x0,x1,40);k=np.clip(np.digitize(P[:,0],bx)-1,0,38);zm=np.full(39,np.nan)
            for a in range(39):
                q=fr&(k==a)
                if q.any(): zm[a]=P[q,2].max()
            g=np.isfinite(zm)&(zm>np.nanmax(zm)-(9 if i[0]=='l' else 1.8));xc=(bx[:-1]+bx[1:])/2;c=np.polyfit(xc[g][1:-1],zm[g][1:-1],2 if i[0]=='l' else 1);z_=np.polyval(c,xc);ab=np.percentile((z_-zm)[g][1:-1],94);lim=np.polyval(c,np.clip(P[:,0],x0,x1))-max(ab,0)-.1;m=fr&(P[:,2]>lim);P[m,2]=lim[m];print(s['id'],'mutate',m.sum(),'abatere',round(float(ab),2),'max',round(float((zm-z_)[g].max()),2))
            R[(s['la'].replace(')',''),SI[sd])]=dict(v=P.astype(np.float32),f=f,n=normale(P,f))
if da('bazilar'): # plexul venos bazilar: retea de vene subtiri pe fata craniana a clivusului, intre sinusurile cavernoase si pietroase inferioare si gaura occipitala
    from scipy.spatial import cKDTree
    h=.3;lo=np.array([-16.,-34.,-64.]);n=np.array([108,120,130]);B=np.zeros(n[::-1],bool)
    for i in('os-occipitale','os-sphenoidale'): P,f=ia(st(i))[:2];B|=umple(ap(Ti,np.asarray(P,float)),f,lo,n,h)
    x=lo[0]+h*np.arange(n[0]);z=lo[2]+h*np.arange(n[2]);are=B.any(1);y=lo[1]+h*B.argmax(1).astype(float);k=are&(np.abs(x)[None]<13);Y=np.where(k,y,0);med=gf(Y,1./h)/np.maximum(gf(k.astype(float),1./h),1e-6) # y(z,x): fata clivusului
    fy=lambda a,b:map_coordinates(med,[(np.asarray(b)-lo[2])/h,(np.asarray(a)-lo[0])/h],order=1,mode='nearest')
    print('clivus, linia mediana',[(q,round(float(fy([0],[q])[0]),1)) for q in range(-60,-28,4)])
    rg=np.random.RandomState(5);L=[];top,jos=-31.5,-57.;col=[-7.6,-3.9,-.3,3.6,7.4];nz=8;N=np.zeros((nz,5,2))
    for a in range(nz):
        for b in range(5): N[a,b]=[col[b]*(1-.18*(a/(nz-1)))+rg.uniform(-.7,.7),top+(jos-top)*(a+(.5 if b%2 else 0)*.8)/(nz-.6)+rg.uniform(-.6,.6)]
    def leg(p,q,r0,r1,ar): # tub usor arcuit intre doua noduri ale retelei
        t=np.linspace(0,1,14)[:,None];d=q-p;u=p+d*t+np.array([-d[1],d[0]])/max(np.linalg.norm(d),1e-6)*ar*np.sin(np.pi*t);r=(r0+(r1-r0)*t[:,0]);yy=fy(u[:,0],u[:,1])-(r+.25);L.append(np.c_[u[:,0],yy,u[:,1],r])
    for a in range(nz):
        for b in range(5):
            if a<nz-1 and rg.rand()<.93: leg(N[a,b],N[a+1,b],rg.uniform(.42,.62),rg.uniform(.42,.62),rg.uniform(-.7,.7))
            if b<4 and rg.rand()<.8: leg(N[a,b],N[a,b+1],.36,.42,rg.uniform(-.6,.6))
            if b<4 and a<nz-1 and rg.rand()<.35: leg(N[a,b],N[a+1,b+1] if b%2 else N[a,b+1],.32,.36,rg.uniform(-.5,.5))
    # legaturile cu sinusurile pietroase inferioare si cu cel intercavernos posterior
    def spre(p2,id_,r0):
        q=ap(Ti,np.asarray(ia(st(id_))[0],float));p=np.r_[p2[0],fy([p2[0]],[p2[1]])[0]-.7,p2[1]];j=np.linalg.norm(q-p,axis=1).argmin();c=q[np.linalg.norm(q-q[j],axis=1)<1.6].mean(0);t=np.linspace(0,1,12)[:,None];u=p+(c-p)*t;u[:,1]-=.5*np.sin(np.pi*t[:,0]);print('legatura',id_,round(float(np.linalg.norm(c-p)),1),'mm');L.append(np.c_[u,np.full(12,r0)])
    for a in(2,4): spre(N[a,0],'sinus-petrosus-inferior-s',.4);spre(N[a,4],'sinus-petrosus-inferior-d',.4)
    for b in(1,3): spre(N[0,b],'sinus-intercavernosus-posterior',.4)
    Q=np.concatenate(L);o=Q[:,:3].min(0)-2;H=.18;m=np.ceil((Q[:,:3].max(0)+2-o)/H).astype(int);kk,jj,ii=np.meshgrid(*[np.arange(c) for c in m[::-1]],indexing='ij');G=np.stack([ii.ravel(),jj.ravel(),kk.ravel()],1)*H+o
    # ramuri de legatura cu sinusurile pietroase inferioare
    d=np.full(len(G),9.)
    D_=[];
    for g in L: # esantionare deasa
        t=np.linspace(0,len(g)-1,60);D_.append(np.stack([np.interp(t,np.arange(len(g)),g[:,c]) for c in range(4)],1))
    D_=np.concatenate(D_);dd,jx=cKDTree(D_[:,:3]).query(G,k=6);d=(dd-D_[jx,3]).min(1);phi=np.clip(-d,-2,2).reshape(kk.shape).astype(np.float32);phi=gf(phi,.8)
    v,t,_,_=marching_cubes(phi,0.);c=sp.csgraph.connected_components(sp.coo_matrix((np.ones(len(t)*2),(np.r_[t[:,0],t[:,1]],np.r_[t[:,1],t[:,2]])),(len(v),)*2),directed=False)[1];q=np.bincount(c);t=t[q[c[t[:,0]]]>.05*q.max()];v,t=simp(v,t,14000);t=np.asarray(t,np.int64);nn=un(-np.stack([map_coordinates(g_,v.T,order=1) for g_ in np.gradient(phi)],1))[:,::-1];p=v[:,::-1]*H+o
    if (np.cross(p[t[:,1]]-p[t[:,0]],p[t[:,2]]-p[t[:,0]])*nn[t[:,0]]).sum()<0: t=t[:,::-1]
    v=ap(T,p);nn=un(ap(T,p+nn*.1)-v);t=t[:,::-1] if np.linalg.det(T[:3,:3])<0 else t;u,i=np.unique(t,return_inverse=True);R[('Plexus venosus basilaris','m')]=dict(v=v[u].astype(np.float32),f=i.reshape(-1,3),n=nn[u].astype(np.float32));print('bazilar',len(u),p.min(0).round(1),p.max(0).round(1),'bucati mari',(q>.05*q.max()).sum())
if da('striat'): # cilindrii grosi ramasi peste ramuri
    for sd in 'sd':
        q=pickle.load(open(W+'out/rep_zz_vase.pkl','rb'))[('Rami striati laterales distales',SI[sd])];P,f,nq=q['v'],q['f'],q['n'];P=np.asarray(P,float);f=np.asarray(f,np.int64);n,l=cc(sp.coo_matrix((np.ones(len(f)*2),(np.r_[f[:,0],f[:,1]],np.r_[f[:,1],f[:,2]])),(len(P),)*2),directed=False);rau=[]
        for c in range(n):
            q=P[l==c]
            if len(q)<4: rau.append(c);continue
            w=np.linalg.svd(q-q.mean(0),full_matrices=False)[2];g=[np.ptp((q-q.mean(0))@a) for a in w]
            if g[0]<3.5 and min(g[1],g[2])>.42: rau.append(c)
        k=~np.isin(l[f[:,0]],rau);u,i=np.unique(f[k],return_inverse=True);print('striat',sd,n,'scoase',len([c for c in rau if (l==c).sum()>3]));R[('Rami striati laterales distales',SI[sd])]=dict(v=P[u].astype(np.float32),f=i.reshape(-1,3),n=None if nq is None else nq[u])
pickle.dump(R,open(W+'out/rep_zzz_forme.pkl','wb'));print(list(R))
